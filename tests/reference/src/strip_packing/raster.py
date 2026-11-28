"""Raster GCDH with an actual nanobind C++ optimization backend.

The vector input is converted to a conservative union of occupied square cells.
Coordinates returned to callers are the lower-left corner of the rotated
bounding box, in the same physical units as the input. See the implementation
note for discretization and the differences from arXiv:2104.04525v2.
"""

from __future__ import annotations

import math
import time
from typing import Any

import numpy as np
import shapely
from shapely.geometry import Polygon

from . import _raster

DEFAULT_CONFIG: dict[str, Any] = {
    "resolution": 2,
    "max_outer": 20,
    "max_gls": 20,
    "max_sweeps": 12,
    "max_neighbor_steps": 64,
    "k_max": 200,
    "r_dec": 0.02,
    "r_inc": 0.005,
    "corner_mode": "exact",
    "fast_local_search": True,
}


def _validated_ring(value: Any, description: str) -> np.ndarray:
    """Read a finite, two-dimensional ring without silently repairing input."""
    ring = np.asarray(value, dtype=np.float64)
    if ring.ndim != 2 or ring.shape[1] != 2 or len(ring) < 3:
        raise ValueError(f"{description} must contain at least three [x, y] vertices.")
    if not np.isfinite(ring).all():
        raise ValueError(f"{description} contains a nonfinite coordinate.")
    return ring


def _rotated_polygon(piece: dict[str, Any], angle: float, resolution: int) -> Polygon:
    """Rotate about the original origin, then normalize the outer bounding box."""
    exterior = _validated_ring(piece["vertices"], "vertices")
    holes = [_validated_ring(ring, "hole") for ring in piece.get("holes", [])]
    radians = math.radians(angle)
    cosine, sine = math.cos(radians), math.sin(radians)
    # Quadrantal rotations should not create spurious cells from cos(pi/2).
    cosine = float(round(cosine)) if abs(cosine - round(cosine)) < 1e-14 else cosine
    sine = float(round(sine)) if abs(sine - round(sine)) < 1e-14 else sine
    rotation = np.array([[cosine, sine], [-sine, cosine]])
    rotated = exterior @ rotation
    origin = rotated.min(axis=0)
    scaled_exterior = (rotated - origin) * resolution
    scaled_holes = [(ring @ rotation - origin) * resolution for ring in holes]
    polygon = Polygon(scaled_exterior, scaled_holes)
    if polygon.is_empty or polygon.area <= 0 or not polygon.is_valid:
        raise ValueError(
            f"Piece {piece.get('id', '?')!r} does not define a valid positive-area polygon: "
            f"{shapely.is_valid_reason(polygon)}"
        )
    return polygon


def _rasterize_cells(polygon: Polygon, width: int, height: int) -> np.ndarray:
    """Independent cell-intersection reference retained for geometry tests."""
    mask = np.zeros((height, width), dtype=np.bool_)
    shapely.prepare(polygon)
    # Bounded batches avoid holding millions of GEOS objects simultaneously.
    rows_per_batch = max(1, 65536 // width)
    x = np.arange(width, dtype=np.float64)
    for first_y in range(0, height, rows_per_batch):
        y = np.arange(first_y, min(height, first_y + rows_per_batch), dtype=np.float64)
        xs, ys = np.meshgrid(x, y)
        cells = shapely.box(xs, ys, xs + 1.0, ys + 1.0)
        occupied = shapely.covers(polygon, cells)
        boundary = shapely.intersects(polygon, cells) & ~occupied
        if boundary.any():
            occupied[boundary] = shapely.area(shapely.intersection(cells[boundary], polygon)) > 0.0
        mask[first_y : first_y + len(y)] = occupied
    return mask


def _rasterize_scanbands(polygon: Polygon, width: int, height: int) -> np.ndarray:
    """Exactly rasterize positive-area intersections using one clip per row.

    A connected polygon component inside a one-cell-high horizontal band has
    an interval as its x projection. A cell overlaps it with positive area iff
    the INTERIOR of the cell's x interval overlaps the projection with positive
    length. Holes crossing the band split the clipped polygon into components;
    holes contained inside the band cannot empty a whole cell in that row.
    Zero-area LineString/Point components produced by boundary contact are
    deliberately ignored.
    """
    mask = np.zeros((height, width), dtype=np.bool_)
    y = np.arange(height, dtype=np.float64)
    bands = shapely.box(np.zeros(height), y, np.full(height, width), y + 1.0)
    clipped_bands = shapely.intersection(polygon, bands)
    for row, clipped in enumerate(clipped_bands):
        components = [clipped]
        while components:
            component = components.pop()
            if component.is_empty:
                continue
            if component.geom_type == "Polygon":
                if component.area <= 0.0:
                    continue
                left, _, right, _ = component.bounds
                first = max(0, int(math.floor(left)))
                stop = min(width, int(math.ceil(right)))
                mask[row, first:stop] = True
            elif component.geom_type in ("MultiPolygon", "GeometryCollection"):
                components.extend(component.geoms)
    return mask


def rasterize_piece(piece: dict[str, Any], angle: float, resolution: int) -> np.ndarray:
    """Return a y-major boolean mask of cells with positive intersection area.

    Unlike center sampling, this rule covers narrow arms and rounds hole edges
    toward occupied material. Intersections with zero area are edge contact and
    do not occupy an additional cell. Horizontal-band clipping reduces costly
    geometric intersections from the number of cells to the number of rows.
    """
    if isinstance(resolution, bool) or not isinstance(resolution, (int, np.integer)) or resolution < 1:
        raise ValueError("resolution must be a positive integer (pixels per input unit).")
    if not math.isfinite(float(angle)):
        raise ValueError("An orientation must be finite.")
    polygon = _rotated_polygon(piece, float(angle), int(resolution))
    _, _, xmax, ymax = polygon.bounds
    width = max(1, int(math.ceil(xmax)))
    height = max(1, int(math.ceil(ymax)))
    if width * height > 50_000_000:
        raise ValueError("A raster mask would exceed 50 million cells; reduce resolution.")
    mask = _rasterize_scanbands(polygon, width, height)
    if not mask.any():
        raise ValueError("Rasterization produced an empty piece.")
    # Empty trailing rows/columns can arise when an exact boundary rounds up.
    # Preserve the lower-left reference, and trim only the positive directions.
    last_y, last_x = np.argwhere(mask).max(axis=0)
    return np.ascontiguousarray(mask[: last_y + 1, : last_x + 1])


def _mask_rows(mask: np.ndarray) -> list[list[list[int]]]:
    """Export compact inclusive [first_x, last_x] intervals for each y row."""
    rows: list[list[list[int]]] = []
    for row in mask:
        changes = np.diff(np.concatenate(([False], row, [False])).astype(np.int8))
        starts = np.flatnonzero(changes == 1)
        stops = np.flatnonzero(changes == -1) - 1
        rows.append([[int(start), int(stop)] for start, stop in zip(starts, stops, strict=True)])
    return rows


def prepare_instance(instance: dict[str, Any], resolution: int) -> dict[str, Any]:
    """Rasterize and deduplicate orientations before transferring them to C++."""
    if isinstance(resolution, bool) or not isinstance(resolution, (int, np.integer)) or resolution < 1:
        raise ValueError("resolution must be a positive integer.")
    width = float(instance["width"])
    if not math.isfinite(width) or width <= 0:
        raise ValueError("instance['width'] must be positive and finite.")
    width_px = int(math.floor(width * resolution + 1e-10))
    if width_px < 1:
        raise ValueError("The strip is narrower than one raster cell.")
    pieces = instance.get("pieces", [])
    if not pieces:
        raise ValueError("At least one piece is required.")
    unique_masks: list[np.ndarray] = []
    mask_lookup: dict[tuple[int, int, bytes], int] = {}
    geometry_lookup: dict[tuple[Any, ...], list[tuple[int, float]]] = {}
    piece_shapes: list[list[int]] = []
    piece_angles: list[list[float]] = []
    vector_area = 0.0
    for piece in pieces:
        exterior = _validated_ring(piece["vertices"], "vertices")
        holes = [_validated_ring(ring, "hole") for ring in piece.get("holes", [])]
        polygon = Polygon(exterior, holes)
        if not polygon.is_valid or polygon.area <= 0:
            raise ValueError(f"Invalid polygon for piece {piece.get('id', '?')!r}.")
        vector_area += float(polygon.area)
        angles = [float(angle) for angle in piece.get("angles", [0.0])]
        if not angles or not all(math.isfinite(angle) for angle in angles):
            raise ValueError("Every piece requires at least one finite orientation.")
        geometry_key = (exterior.tobytes(), tuple(hole.tobytes() for hole in holes), tuple(angles))
        variants = geometry_lookup.get(geometry_key)
        if variants is None:
            variants = []
            for angle in angles:
                mask = rasterize_piece(piece, angle, resolution)
                key = (mask.shape[0], mask.shape[1], mask.tobytes())
                shape_id = mask_lookup.get(key)
                if shape_id is None:
                    shape_id = len(unique_masks)
                    mask_lookup[key] = shape_id
                    unique_masks.append(mask)
                variants.append((shape_id, angle))
            geometry_lookup[geometry_key] = variants
        if not any(unique_masks[shape_id].shape[0] <= width_px for shape_id, _ in variants):
            raise ValueError(f"Piece {piece.get('id', '?')!r} cannot fit across the raster strip.")
        piece_shapes.append([shape_id for shape_id, _ in variants])
        piece_angles.append([angle for _, angle in variants])
    return {
        "masks": unique_masks,
        "piece_shapes": piece_shapes,
        "piece_angles": piece_angles,
        "width_px": width_px,
        "vector_area": vector_area,
    }


def solve(instance: dict, seed: int = 0, config: dict | None = None) -> dict:
    """Minimize strip length under the conservative raster model.

    ``corner_mode`` is ``paper`` (FAST-9 contour corners), ``exact`` (FAST
    candidates plus exact discrete slope changes), or ``full`` (all grid
    points when the line has no feasible gap). Budgets count work and thus do
    not depend on wall-clock speed; elapsed times themselves are not deterministic.
    """
    started = time.perf_counter()
    configuration = DEFAULT_CONFIG | (config or {})
    resolution = configuration["resolution"]
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or not 0 <= seed < 2**32:
        raise ValueError("seed must be an integer in [0, 2**32).")
    prepared = prepare_instance(instance, resolution)
    rasterization_seconds = time.perf_counter() - started
    native = _raster.solve(
        [mask.astype(np.uint8).tolist() for mask in prepared["masks"]],
        prepared["piece_shapes"],
        prepared["width_px"],
        int(seed),
        configuration,
    )

    def physical_positions(positions: list[list[int]]) -> list[dict[str, Any]]:
        return [
            {
                "x": x / resolution,
                "y": y / resolution,
                "angle": prepared["piece_angles"][piece][orientation],
            }
            for piece, (x, y, orientation) in enumerate(positions)
        ]

    final_positions = physical_positions(native["positions"])
    initial_positions = physical_positions(native["initial_positions"])
    raster_positions = [
        {
            "x": x,
            "y": y,
            "orientation": orientation,
            "shape_id": prepared["piece_shapes"][piece][orientation],
        }
        for piece, (x, y, orientation) in enumerate(native["positions"])
    ]
    raster_area_px = sum(
        int(prepared["masks"][position["shape_id"]].sum()) for position in raster_positions
    )
    length = native["length"] / resolution
    width = float(instance["width"])
    effective_width = prepared["width_px"] / resolution
    trace = []
    for row in native["trace"]:
        trace.append(
            row
            | {
                "trial_length": row["length"] / resolution,
                "length": row["length"] / resolution,
                "best_length": row["best_length"] / resolution,
                "overlap": row["overlap"] / resolution,
                "trial_length_px": row["length"],
                "best_length_px": row["best_length"],
                "overlap_px": row["overlap"],
                "elapsed_seconds": row["elapsed_seconds"] + rasterization_seconds,
            }
        )
    diagnostics = native["diagnostics"] | {
        "resolution": int(resolution),
        "strip_width_px": prepared["width_px"],
        "effective_width": effective_width,
        "length_px": native["length"],
        "raster_area_px": raster_area_px,
        "vector_area": prepared["vector_area"],
        "raster_area": raster_area_px / resolution**2,
        "raster_area_inflation": raster_area_px / (resolution**2 * prepared["vector_area"]) - 1.0,
        "raster_density": raster_area_px / (prepared["width_px"] * native["length"]),
        "rasterization_seconds": rasterization_seconds,
        "native_elapsed_seconds": native["elapsed_seconds"],
        "rasterization_rule": "positive-area cell intersection (conservative coverage)",
        "rasterization_algorithm": "horizontal band clipping with polygon-component x projections",
        "reference_point": "lower-left of the rotated bounding box",
        "candidate_mode": configuration["corner_mode"],
        "fast_variant": "FAST-9, radius 3, binary four-neighbor contour, no nonmaximum suppression",
        "iteration_budget": True,
    }
    return {
        "method": "GCDH",
        "instance": instance.get("name", "unnamed"),
        "seed": int(seed),
        "length": length,
        "width": width,
        "initial_length": native["initial_length"] / resolution,
        "initial_positions": initial_positions,
        "positions": final_positions,
        "density": prepared["vector_area"] / (width * length),
        "elapsed_seconds": time.perf_counter() - started,
        "trace": trace,
        "config": configuration,
        "diagnostics": diagnostics,
        "raster_positions": raster_positions,
        "initial_raster_positions": [
            {
                "x": x,
                "y": y,
                "orientation": orientation,
                "shape_id": prepared["piece_shapes"][piece][orientation],
            }
            for piece, (x, y, orientation) in enumerate(native["initial_positions"])
        ],
        "raster_shapes": [
            {
                "id": shape_id,
                "width": int(mask.shape[1]),
                "height": int(mask.shape[0]),
                "area_px": int(mask.sum()),
                "rows": _mask_rows(mask),
            }
            for shape_id, mask in enumerate(prepared["masks"])
        ],
    }
