"""Continuous FITS with a nanobind C++ search kernel.

The implemented objective and GLS update follow Umetani, Yagiura, Imahori,
Imamichi, Nonobe and Ibaraki (2009), sections 2--7.  GEOS constructs no-fit
polygons from a hole-preserving convex decomposition; all placement searches
and overlap-minimization iterations execute in :mod:`strip_packing._polygon`.
"""

from __future__ import annotations

from functools import lru_cache
from math import frexp, isfinite, ldexp
from time import perf_counter
from typing import Any

import shapely
from shapely.affinity import rotate, scale, translate
from shapely.geometry import MultiPoint, Polygon
from shapely.geometry.base import BaseGeometry

from . import _polygon

DEFAULT_CONFIG: dict[str, int | float] = {
    "max_outer": 40,
    "max_gls": 40,
    "max_sweeps": 12,
    "max_axis_passes": 40,
    "max_stagnation": 200,
    "r_dec": 0.02,
    "r_inc": 0.005,
}

# The fixed-precision overlay grid is approximately 2**-42 of the NFP extent.
# Its power-of-two spacing makes the roundoff scale explicit and reproducible.
# Eight grid cells of outward cover prevent grid snapping from deleting any
# part of a convex Minkowski cell.  Original packing-piece vertices are intact.
NFP_GRID_SIGNIFICANT_BITS = 42
NFP_COVER_GRID_CELLS = 8


def _nfp_grid_size(extent: float) -> float:
    return ldexp(1.0, frexp(max(1.0, extent))[1] - NFP_GRID_SIGNIFICANT_BITS)


def _verified_minkowski_union(cells: list[Polygon]) -> BaseGeometry:
    """Cover every convex cell and verify central-reflection consistency.

    GEOS floating-precision unary union can return a valid polygon that omits
    a substantial region when many almost-coincident cell edges meet.  Even
    ``cell.difference(union).area`` can incorrectly be zero in that case, so
    validity and area subtraction are insufficient checks.  Use fixed-grid
    overlay, a small conservative cover, and whole-cell ``covers`` predicates.
    Independently union the reflected cells as a second geometric check.
    """
    xmin, ymin, xmax, ymax = shapely.total_bounds(cells)
    grid = _nfp_grid_size(max(xmax - xmin, ymax - ymin))
    cover = NFP_COVER_GRID_CELLS * grid

    def covered_union(parts: list[Polygon]) -> BaseGeometry:
        merged = shapely.union_all(parts, grid_size=grid)
        if (
            merged.is_empty
            or not merged.is_valid
            or merged.geom_type not in {"Polygon", "MultiPolygon"}
        ):
            raise RuntimeError("Fixed-precision Minkowski union is not a valid polygon")
        # A positive mitre buffer covers the rounding band without an inscribed
        # circular approximation.  This is an explicit numerical enclosure,
        # not a zero-buffer repair of invalid input geometry.
        result = merged.buffer(cover, join_style="mitre", mitre_limit=5.0)
        if (
            result.is_empty
            or not result.is_valid
            or result.geom_type not in {"Polygon", "MultiPolygon"}
        ):
            raise RuntimeError("The numerical Minkowski enclosure is invalid")
        shapely.prepare(result)
        covered = shapely.covers(result, parts)
        if not bool(covered.all()):
            missing = [index for index, value in enumerate(covered) if not value]
            raise RuntimeError(
                "Minkowski union does not contain every convex cell: "
                f"indices={missing[:8]}, grid={grid:.17g}"
            )
        return result

    result = covered_union(cells)
    reverse_cells = [scale(cell, xfact=-1.0, yfact=-1.0, origin=(0, 0)) for cell in cells]
    reversed_result = covered_union(reverse_cells)
    reflected_result = scale(reversed_result, xfact=-1.0, yfact=-1.0, origin=(0, 0))
    tolerance = 64 * grid
    boundary_distance = result.boundary.hausdorff_distance(reflected_result.boundary)
    area_difference = abs(result.area - reflected_result.area)
    if (
        boundary_distance > tolerance
        or area_difference > tolerance * (result.length + reflected_result.length + 1.0)
    ):
        raise RuntimeError(
            "Minkowski union fails independent reverse-direction consistency: "
            f"boundary_distance={boundary_distance:.17g}, grid={grid:.17g}"
        )
    return result


def _polygon_from_piece(piece: dict[str, Any]) -> Polygon:
    """Validate the supplied topology without silently repairing or filling it."""
    if "vertices" not in piece:
        raise ValueError("Each piece requires an exterior 'vertices' ring")
    rings = [piece["vertices"], *piece.get("holes", [])]
    for ring in rings:
        if len(ring) < 3:
            raise ValueError("Every polygon ring requires at least three vertices")
        for point in ring:
            if len(point) != 2 or not all(isfinite(float(v)) for v in point):
                raise ValueError("Polygon coordinates must be finite pairs")
    geometry = Polygon(piece["vertices"], piece.get("holes", []))
    if geometry.is_empty or geometry.area <= 0 or not geometry.is_valid:
        raise ValueError(
            f"Invalid polygon {piece.get('id', '<unnamed>')}: "
            f"{shapely.is_valid_reason(geometry)}"
        )
    xmin, ymin, _, _ = geometry.bounds
    return translate(geometry, xoff=-xmin, yoff=-ymin)


def _canonical_key(geometry: BaseGeometry) -> bytes:
    """Canonical ring ordering allows repeated templates to share geometry."""
    return shapely.normalize(geometry).wkb


@lru_cache(maxsize=512)
def _convex_parts(key: bytes) -> tuple[tuple[tuple[float, float], ...], ...]:
    geometry = shapely.from_wkb(key)
    if not isinstance(geometry, Polygon):
        raise ValueError("A packing piece must be one connected polygon")
    if not geometry.interiors and geometry.equals(geometry.convex_hull):
        return (tuple(geometry.convex_hull.exterior.coords[:-1]),)
    if not hasattr(shapely, "constrained_delaunay_triangles"):
        raise RuntimeError("Hole-preserving NFP construction requires Shapely >= 2.1")
    triangles = tuple(shapely.constrained_delaunay_triangles(geometry).geoms)
    if not triangles:
        raise ValueError("The constrained triangulation produced no polygon cells")
    reconstructed = shapely.union_all(triangles)
    tolerance = 1e-10 * max(1.0, geometry.area)
    if (
        abs(sum(t.area for t in triangles) - geometry.area) > tolerance
        or reconstructed.symmetric_difference(geometry).area > tolerance
        or any(not isinstance(t, Polygon) or len(t.exterior.coords) != 4 for t in triangles)
    ):
        raise RuntimeError("The convex decomposition does not preserve the polygon and its holes")
    return tuple(tuple(triangle.exterior.coords[:-1]) for triangle in triangles)


@lru_cache(maxsize=16384)
def _no_fit_polygon(fixed_key: bytes, moving_key: bytes) -> BaseGeometry:
    """Return a checked numerical enclosure of P_fixed + (-P_moving).

    Minkowski sum distributes over the convex-cell unions.  Ordered reverse
    pairs share one construction through central reflection.  Ordinary holes
    are retained; features at the numerical-cover scale, zero-width passages,
    and isolated exact-fit cavity placements are documented limitations of
    this closed polygon representation.  Input geometry is never filled.
    """
    if fixed_key > moving_key:
        return scale(_no_fit_polygon(moving_key, fixed_key), xfact=-1.0, yfact=-1.0, origin=(0, 0))
    pieces = []
    for fixed in _convex_parts(fixed_key):
        for moving in _convex_parts(moving_key):
            hull = MultiPoint([(a[0] - b[0], a[1] - b[1]) for a in fixed for b in moving]).convex_hull
            if not isinstance(hull, Polygon) or hull.area <= 0:
                raise RuntimeError("A Minkowski cell is degenerate")
            pieces.append(hull)
    return _verified_minkowski_union(pieces)


def _rings(geometry: BaseGeometry) -> list[list[tuple[float, float]]]:
    polygons = [geometry] if isinstance(geometry, Polygon) else list(geometry.geoms)
    rings: list[list[tuple[float, float]]] = []
    for polygon in polygons:
        rings.append(list(polygon.exterior.coords[:-1]))
        rings.extend(list(ring.coords[:-1]) for ring in polygon.interiors)
    return rings


def no_fit_polygon(fixed: dict[str, Any], moving: dict[str, Any]) -> BaseGeometry:
    """Inspect the zero-degree NFP used by the solver (coordinates normalized)."""
    a = _canonical_key(_polygon_from_piece(fixed))
    b = _canonical_key(_polygon_from_piece(moving))
    return _no_fit_polygon(a, b)


def directional_depth(
    fixed: dict[str, Any], moving: dict[str, Any], x: float, y: float
) -> dict[str, float]:
    """Measure the two axis depths for a translated zero-degree moving piece.

    Both pieces are normalized to their bounding-box lower left before the
    relative translation ``(x, y)`` is applied.  Contact has zero penalty.
    """
    geometry = no_fit_polygon(fixed, moving)
    dx, dy, penalty = _polygon.directional_depth(_rings(geometry), float(x), float(y))
    return {"horizontal": dx, "vertical": dy, "penalty": penalty}


def _prepare(instance: dict[str, Any]) -> dict[str, Any]:
    width = float(instance["width"])
    if not isfinite(width) or width <= 0:
        raise ValueError("The strip width must be finite and strictly positive")
    pieces = instance.get("pieces", [])
    if not pieces:
        raise ValueError("At least one polygon piece is required")
    keys: list[bytes] = []
    key_to_shape: dict[bytes, int] = {}
    dimensions: list[tuple[float, float]] = []
    choices: list[list[int]] = []
    offsets: list[list[tuple[float, float]]] = []
    angles: list[list[float]] = []
    areas: list[float] = []
    for piece in pieces:
        original = _polygon_from_piece(piece)
        areas.append(original.area)
        piece_choices: list[int] = []
        piece_offsets: list[tuple[float, float]] = []
        piece_angles: list[float] = []
        given_angles = piece.get("angles", [0.0])
        if not given_angles:
            raise ValueError(f"Piece {piece.get('id', '<unnamed>')} has no allowed orientation")
        seen_angles: set[float] = set()
        for value in given_angles:
            angle = float(value)
            if not isfinite(angle):
                raise ValueError("Allowed angles must be finite")
            canonical_angle = angle % 360.0
            if canonical_angle in seen_angles:
                continue
            seen_angles.add(canonical_angle)
            rotated = rotate(original, canonical_angle, origin=(0, 0))
            xmin, ymin, xmax, ymax = rotated.bounds
            if ymax - ymin > width + 1e-9:
                continue
            normalized = translate(rotated, xoff=-xmin, yoff=-ymin)
            key = _canonical_key(normalized)
            if key not in key_to_shape:
                key_to_shape[key] = len(keys)
                keys.append(key)
                dimensions.append((xmax - xmin, ymax - ymin))
            piece_choices.append(key_to_shape[key])
            piece_offsets.append((xmin, ymin))
            # Retain the supplied angle value; this remains directly auditable
            # against the instance even if it was e.g. -90 rather than 270.
            piece_angles.append(angle)
        if not piece_choices:
            raise ValueError(f"No allowed orientation of piece {piece.get('id', '<unnamed>')} fits the width")
        choices.append(piece_choices)
        offsets.append(piece_offsets)
        angles.append(piece_angles)
    nfps = [_rings(_no_fit_polygon(a, b)) for a in keys for b in keys]
    maximum_grid = max(
        _nfp_grid_size(max(a[0] + b[0], a[1] + b[1]))
        for a in dimensions for b in dimensions
    )
    return {
        "width": width,
        "dimensions": dimensions,
        "choices": choices,
        "offsets": offsets,
        "angles": angles,
        "areas": areas,
        "nfps": nfps,
        "shape_count": len(keys),
        "nfp_boundary_edges": sum(len(ring) for nfp in nfps for ring in nfp),
        "nfp_maximum_grid_size": maximum_grid,
    }


def solve(instance: dict, seed: int = 0, config: dict | None = None) -> dict:
    """Pack polygons into a fixed-width strip and retain a feasible incumbent.

    Parameters
    ----------
    instance:
        ``name``, ``width`` and ``pieces``; each piece has ``vertices``, optional
        ``holes`` and a finite ``angles`` list in degrees.  Rotations are applied
        about the normalized input origin, then placement x/y denote the
        rotated bounding-box lower left.
    seed:
        Unsigned 64-bit seed for the native Mersenne Twister engine.
    config:
        See :data:`DEFAULT_CONFIG`.  Budgets count operations, ensuring that the
        placement result is reproducible independently of processor speed.
        ``max_outer=0`` returns the paper's construction algorithm alone.
    """
    started = perf_counter()
    settings = dict(DEFAULT_CONFIG)
    if config:
        unknown = set(config) - set(settings)
        if unknown:
            raise ValueError(f"Unknown FITS configuration keys: {sorted(unknown)}")
        settings.update(config)
    if isinstance(seed, bool) or not isinstance(seed, int) or not 0 <= seed < 2**64:
        raise ValueError("seed must be an unsigned 64-bit integer")
    before = _no_fit_polygon.cache_info()
    model = _prepare(instance)
    preparation_seconds = perf_counter() - started
    native = _polygon.solve(
        model["width"],
        model["dimensions"],
        model["choices"],
        model["offsets"],
        model["nfps"],
        model["areas"],
        seed,
        settings,
    )

    def decode(placements: list[tuple[float, float, int]]) -> list[dict[str, float]]:
        return [
            {"x": x, "y": y, "angle": model["angles"][i][orientation]}
            for i, (x, y, orientation) in enumerate(placements)
        ]

    after = _no_fit_polygon.cache_info()
    diagnostics = dict(native["diagnostics"])
    diagnostics.update(
        {
            "lower_bound": native["lower_bound"],
            "shape_variants": model["shape_count"],
            "nfp_count": model["shape_count"] ** 2,
            "nfp_boundary_edges": model["nfp_boundary_edges"],
            "nfp_union_precision": "dyadic fixed grid, whole-cell cover and reverse-union verification",
            "nfp_grid_significant_bits": NFP_GRID_SIGNIFICANT_BITS,
            "nfp_maximum_grid_size": model["nfp_maximum_grid_size"],
            "nfp_maximum_cover_distance": NFP_COVER_GRID_CELLS * model["nfp_maximum_grid_size"],
            "nfp_all_convex_cells_covered": True,
            "nfp_reverse_direction_verified": True,
            "nfp_cache_hits": after.hits - before.hits,
            "nfp_cache_misses": after.misses - before.misses,
            "preparation_seconds": preparation_seconds,
            "native_seconds": native["native_seconds"],
            "area": sum(model["areas"]),
            "penetration_tolerance": 1e-8,
            "line_search": "continuous affine lower-envelope boundary-event sweep",
        }
    )
    trace = list(native["trace"])
    for row in trace:
        row["outer"] = row["iteration"]
    return {
        "method": "polygon_fits",
        "instance": str(instance.get("name", "unnamed")),
        "seed": seed,
        "length": native["length"],
        "width": model["width"],
        "initial_length": native["initial_length"],
        "initial_positions": decode(native["initial_positions"]),
        "positions": decode(native["positions"]),
        "density": sum(model["areas"]) / (model["width"] * native["length"]),
        "elapsed_seconds": perf_counter() - started,
        "trace": trace,
        "config": settings,
        "diagnostics": diagnostics,
    }
