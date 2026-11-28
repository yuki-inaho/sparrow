# /// script
# requires-python = ">=3.12"
# dependencies = ["shapely==2.1.2", "numpy>=2,<3"]
# ///
"""Independently validate exported layouts with GEOS and occupied cell sets.

The validator never calls Sparrow's collision engine or either paper objective.
All pairs and all demanded pieces are checked, including unsuccessful layouts.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import struct

import numpy as np
import shapely
from shapely import affinity
from shapely.geometry import Polygon, box


def finite_number(value, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{label} must be a finite number")
    return float(value)


def f32(value, label: str = "external number") -> float:
    """Reproduce the public Rust JSON reader's f32 conversion, without NumPy casts."""
    value = finite_number(value, label)
    try:
        result = struct.unpack("<f", struct.pack("<f", value))[0]
    except (OverflowError, struct.error) as error:
        raise ValueError(f"{label} exceeds the external f32 range") from error
    if not math.isfinite(result):
        raise ValueError(f"{label} exceeds the external f32 range")
    return 0.0 if result == 0.0 else result


def f32_bits(value, label: str = "external number") -> int:
    return struct.unpack("<I", struct.pack("<f", f32(value, label)))[0]


def positive_integer(value, label: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
        raise ValueError(f"{label} must be a positive integer")
    return value


def external_rings(shape: dict) -> list[list[list[float]]]:
    """Promote imported f32 coordinates to the paper model's f64 coordinates."""
    kind, data = shape["type"], shape["data"]
    if kind == "rectangle":
        x, y, width, height = [f32(data[key], f"rectangle {key}")
                               for key in ("x_min", "y_min", "width", "height")]
        if width <= 0 or height <= 0:
            raise ValueError("Rectangle dimensions must be positive")
        # The Rust adapter adds the individually imported f32 values in f64.
        return [[[x, y], [x + width, y], [x + width, y + height], [x, y + height]]]
    if kind == "simple_polygon":
        rings = [data]
    elif kind == "polygon":
        rings = [data["outer"], *data.get("inner", [])]
    else:
        raise ValueError(f"Unsupported shape type: {kind}")
    result = []
    for ring in rings:
        if len(ring) < 3 or any(len(point) != 2 for point in ring):
            raise ValueError("Every polygon ring needs at least three coordinate pairs")
        result.append([[f32(x, "polygon x"), f32(y, "polygon y")] for x, y in ring])
    return result


def physical_signature(instance: dict) -> dict:
    """Identity of physical constraints after the common external f32 import.

    Labels, DXF references and formatting are immaterial. IDs, demands, topology,
    orientation permissions, quality conditions and separation remain explicit.
    Ring order is retained; a repeated closing point is immaterial.
    """
    height = f32(instance["strip_height"], "strip height")
    separation = f32(instance.get("min_item_separation", 0.0), "minimum separation")
    if height <= 0 or separation < 0:
        raise ValueError("Invalid strip height or minimum separation")
    items = []
    ids = set()
    for item in instance["items"]:
        identity = item["id"]
        if isinstance(identity, bool) or not isinstance(identity, int) or identity < 0 or identity in ids:
            raise ValueError("Input item IDs must be unique nonnegative integers")
        ids.add(identity)
        demand = positive_integer(item["demand"], "item demand")
        rings = external_rings(item["shape"])
        ring_values = []
        for ring in rings:
            if ring[0] == ring[-1]:
                ring = ring[:-1]
            # Rectangle sums are f64 sums of f32 parameters; preserve those
            # values instead of rounding a generated corner for a second time.
            ring_values.append(ring)
        rotation = item["orientation"]["rotation"]
        mode = rotation["mode"]
        if mode == "discrete":
            angles = rotation["angles"]
            if not angles:
                raise ValueError("Discrete orientations must not be empty")
            rotation_signature = {"mode": mode, "angles": [f32_bits(a, "allowed angle") for a in angles]}
        elif mode == "stepped":
            step = f32(rotation["step"], "rotation step")
            if not 0 < step <= 360:
                raise ValueError("Rotation step must lie in (0, 360]")
            rotation_signature = {"mode": mode, "step": f32_bits(step)}
        elif mode == "continuous":
            rotation_signature = {"mode": mode}
        else:
            raise ValueError(f"Unsupported rotation mode: {mode}")
        quality = item.get("min_quality")
        if quality is not None and (isinstance(quality, bool) or not isinstance(quality, int) or quality < 0):
            raise ValueError("Minimum quality must be a nonnegative integer or null")
        items.append({"id": identity, "demand": demand, "rings": ring_values,
                      "rotation": rotation_signature,
                      "reflection_axes": [f32_bits(axis, "reflection axis")
                                          for axis in item["orientation"].get("reflection_axes", [])],
                      "min_quality": quality})
    if not items:
        raise ValueError("At least one demanded item is required")
    return {"strip_height": f32_bits(height), "min_item_separation": f32_bits(separation),
            "items": sorted(items, key=lambda item: item["id"])}


def paper_angles(item: dict) -> list[float]:
    rotation = item["orientation"]["rotation"]
    if rotation["mode"] == "discrete":
        return [f32(angle, "allowed angle") for angle in rotation["angles"]]
    if rotation["mode"] == "stepped":
        step = f32(rotation["step"], "rotation step")
        count = round(360.0 / step)
        if not 1 <= count <= 4096 or abs(count * step - 360.0) > 360.0 * 2.0 ** -23:
            raise ValueError("Paper rotation step must divide a turn into at most 4096 angles")
        return [f32(index * 360.0 / count, "stepped angle") for index in range(count)]
    raise ValueError("Paper companions cannot replace continuous rotations by a discrete subset")


def normalized_ring(ring: list, label: str) -> list[list[float]]:
    if len(ring) < 3 or any(len(point) != 2 for point in ring):
        raise ValueError(f"{label} needs at least three coordinate pairs")
    result = [[finite_number(x, label), finite_number(y, label)] for x, y in ring]
    return result[:-1] if result[0] == result[-1] else result


def ordered_f32_bits(value) -> int:
    bits = f32_bits(value)
    return (~bits & 0xFFFFFFFF) if bits & 0x80000000 else bits | 0x80000000


def verify_companion(data: dict, companion: dict) -> None:
    """Bind a paper record to the same problem and the serialized f32 poses."""
    external = data.get("instance", data)
    instance, solution = companion["instance"], companion["solution"]
    method = solution["method"]
    if method not in ("fits", "gcdh"):
        raise ValueError("Unknown paper companion method")
    if finite_number(instance["width"], "paper width") != f32(external["strip_height"]):
        raise ValueError("Paper companion width differs from the external input")
    if f32(external.get("min_item_separation", 0.0)) != 0:
        raise ValueError("Paper companion cannot discard minimum separation")
    expanded = []
    for item in external["items"]:
        if item["orientation"].get("reflection_axes", []) or item.get("min_quality") is not None:
            raise ValueError("Paper companion cannot discard reflection or quality permissions")
        rings = external_rings(item["shape"])
        angles = paper_angles(item)
        expected = {"id": str(item["id"]), "vertices": normalized_ring(rings[0], "source ring"),
                    "holes": [normalized_ring(ring, "source hole") for ring in rings[1:]], "angles": angles}
        expanded.extend([expected] * item["demand"])
    pieces, positions = instance["pieces"], solution["positions"]
    exported = data["solution"]["layout"]["placed_items"]
    if len(pieces) != len(expanded) or len(positions) != len(expanded) or len(exported) != len(expanded):
        raise ValueError("Paper companion piece/position count differs from the input demand")
    length = finite_number(solution["length"], "paper length")
    if length <= 0 or f32_bits(length) != f32_bits(data["solution"]["strip_width"]):
        raise ValueError("Paper companion length does not round to the exported length")
    for index, (piece, expected, pose, placed) in enumerate(zip(pieces, expanded, positions, exported, strict=True)):
        actual = {"id": piece["id"], "vertices": normalized_ring(piece["vertices"], "paper ring"),
                  "holes": [normalized_ring(ring, "paper hole") for ring in piece.get("holes", [])],
                  "angles": [finite_number(angle, "paper angle") for angle in piece["angles"]]}
        if actual != expected:
            raise ValueError(f"Paper companion geometry, ID or orientations differ at piece {index}")
        angle = finite_number(pose["angle"], "paper pose angle")
        x, y = finite_number(pose["x"], "paper x"), finite_number(pose["y"], "paper y")
        if not any(abs((angle - allowed + 180.0) % 360.0 - 180.0) <= 1e-8 for allowed in expected["angles"]):
            raise ValueError(f"Unauthorized paper angle at piece {index}")
        transform = placed["transformation"]
        if placed["item_id"] != int(expected["id"]) or transform.get("reflected", False):
            raise ValueError(f"Paper and exported item IDs/reflections differ at piece {index}")
        if f32_bits(angle) != f32_bits(transform["rotation"]):
            raise ValueError(f"Paper and exported rotations differ at piece {index}")
        radians = math.radians(angle % 360.0)
        sine, cosine = math.sin(radians), math.cos(radians)
        sine = float(round(sine)) if abs(sine - round(sine)) < 1e-14 else sine
        cosine = float(round(cosine)) if abs(cosine - round(cosine)) < 1e-14 else cosine
        vertices = expected["vertices"]
        origin_x, origin_y = min(p[0] for p in vertices), min(p[1] for p in vertices)
        rotated = [((px - origin_x) * cosine - (py - origin_y) * sine,
                    (px - origin_x) * sine + (py - origin_y) * cosine) for px, py in vertices]
        offset_x, offset_y = min(p[0] for p in rotated), min(p[1] for p in rotated)
        translation = [x - offset_x - (origin_x * cosine - origin_y * sine),
                       y - offset_y - (origin_x * sine + origin_y * cosine)]
        if len(transform["translation"]) != 2:
            raise ValueError("Exported translation must contain two coordinates")
        # Quadrantal rotation is exact here. For other angles independent libm
        # sin/cos may straddle a rounding boundary; permit one f32 ULP only.
        ulps = 0 if angle % 90.0 == 0.0 else 1
        if any(abs(ordered_f32_bits(want) - ordered_f32_bits(got)) > ulps
               for want, got in zip(translation, transform["translation"], strict=True)):
            raise ValueError(f"Paper and exported translations differ at piece {index}")
    if method == "gcdh":
        resolution = positive_integer(solution["diagnostics"]["resolution"], "raster resolution")
        grid_coordinate(length, resolution, "raster length")
        for pose in positions:
            grid_coordinate(pose["x"], resolution, "raster x")
            grid_coordinate(pose["y"], resolution, "raster y")


def grid_coordinate(value, resolution: int, label: str) -> int:
    value = finite_number(value, label)
    product = value * resolution
    if not math.isfinite(product):
        raise ValueError(f"{label} exceeds its declared integer grid")
    integer = round(product)
    # Compare with the canonical f64 decoding, avoiding an arbitrary absolute
    # tolerance that rejects legitimate n/res coordinates at large magnitudes.
    if value != integer / resolution:
        raise ValueError(f"{label} is not on its declared integer grid")
    return integer


def shape_geometry(shape: dict):
    rings = external_rings(shape)
    return Polygon(rings[0], rings[1:])


def allowed_pose(item: dict, transform: dict) -> bool:
    permission = item["orientation"]
    reflected = bool(transform.get("reflected", False))
    axes = [f32(axis, "reflection axis") for axis in permission.get("reflection_axes", [])] if reflected else [0.0]
    if not axes:
        return False
    rotation = permission["rotation"]
    if rotation["mode"] == "continuous":
        return True
    if rotation["mode"] == "discrete":
        angles = [f32(angle, "allowed angle") for angle in rotation["angles"]]
    elif rotation["mode"] == "stepped":
        count = round(360.0 / f32(rotation["step"], "rotation step"))
        angles = [f32(360.0 * index / count, "stepped angle") for index in range(count)]
    else:
        return False
    return any(abs((f32(transform["rotation"], "output rotation") - angle - 2 * axis + 180) % 360 - 180) <= 1e-4
               for angle in angles for axis in axes)


def raster_cells(piece: dict, angle: float, resolution: int):
    """Cell-by-cell positive area intersections, independent of Rust scanlines."""
    polygon = Polygon(piece["vertices"], piece.get("holes", []))
    polygon = affinity.rotate(polygon, angle, origin=(0.0, 0.0))
    xmin, ymin, xmax, ymax = polygon.bounds
    polygon = affinity.scale(affinity.translate(polygon, -xmin, -ymin),
                             xfact=resolution, yfact=resolution, origin=(0.0, 0.0))
    width, height = max(1, math.ceil((xmax - xmin) * resolution)), max(1, math.ceil((ymax - ymin) * resolution))
    if width * height > 50_000_000:
        raise ValueError("Independent raster check exceeds 50 million cells per piece")
    cells = set()
    rows_per_batch = max(1, 65536 // width)
    for first in range(0, height, rows_per_batch):
        xs, ys = np.meshgrid(np.arange(width), np.arange(first, min(height, first + rows_per_batch)))
        squares = shapely.box(xs, ys, xs + 1, ys + 1)
        occupied = shapely.area(shapely.intersection(squares, polygon)) > 0.0
        cells.update(zip(xs[occupied].tolist(), ys[occupied].tolist()))
    return cells


def validate_raster(path: Path, companion: dict | None = None) -> dict | None:
    paper_path = path.with_suffix(".paper.json")
    if not paper_path.exists():
        return None
    data = companion if companion is not None else json.loads(paper_path.read_text())
    solution = data["solution"]
    if solution["method"] != "gcdh":
        return None
    resolution = positive_integer(solution["diagnostics"]["resolution"], "raster resolution")
    width = math.floor(data["instance"]["width"] * resolution + 1e-10)
    length = grid_coordinate(solution["length"], resolution, "raster length")
    occupied = set()
    overlaps = outside = 0
    cache = {}
    for piece, pose in zip(data["instance"]["pieces"], solution["positions"], strict=True):
        x = grid_coordinate(pose["x"], resolution, "raster x")
        y = grid_coordinate(pose["y"], resolution, "raster y")
        key = json.dumps([piece["vertices"], piece.get("holes", []), pose["angle"]], sort_keys=True)
        if key not in cache:
            cache[key] = raster_cells(piece, pose["angle"], resolution)
        shifted = {(cx + x, cy + y) for cx, cy in cache[key]}
        overlaps += len(occupied & shifted)
        outside += sum(cx < 0 or cy < 0 or cx >= length or cy >= width for cx, cy in shifted)
        occupied.update(shifted)
    return {"valid": overlaps == 0 and outside == 0, "overlapping_cells": overlaps,
            "outside_cells": outside, "resolution": resolution, "occupied_cells": len(occupied),
            "validator": "GEOS positive-area intersections per cell plus Python integer sets"}


def validate_output(path: Path, relative_tolerance: float = 2e-6, check_raster: bool = True,
                    *, expected_input: Path | None = None) -> dict:
    if not math.isfinite(relative_tolerance) or relative_tolerance < 0:
        raise ValueError("Relative tolerance must be finite and nonnegative")
    output_bytes = path.read_bytes()
    data = json.loads(output_bytes)
    instance = data.get("instance", data)
    solution = data["solution"]
    signature = physical_signature(instance)
    expected_bytes = None
    if expected_input is not None:
        expected_bytes = Path(expected_input).read_bytes()
        expected = json.loads(expected_bytes)
        if physical_signature(expected.get("instance", expected)) != signature:
            raise ValueError("Exported physical input differs from the expected input")
    paper_path = path.with_suffix(".paper.json")
    paper_bytes = paper_path.read_bytes() if paper_path.exists() else None
    companion = json.loads(paper_bytes) if paper_bytes is not None else None
    if companion is not None:
        verify_companion(data, companion)
    items = {item["id"]: item for item in instance["items"]}
    if len(items) != len(instance["items"]):
        raise ValueError("Duplicate input item IDs")
    expected = Counter({item["id"]: item["demand"] for item in instance["items"]})
    actual = Counter(p["item_id"] for p in solution["layout"]["placed_items"])
    errors = []
    if actual != expected:
        errors.append("Demand or item IDs do not match")
    length = f32(solution["strip_width"], "output strip length")
    height = f32(instance["strip_height"], "strip height")
    if not all(math.isfinite(v) and v > 0 for v in (length, height)):
        raise ValueError("Invalid container dimensions")
    container = box(0.0, 0.0, length, height)
    coordinate_tolerance = relative_tolerance * max(length, height)
    polygons = []
    max_outside = max_overlap = 0.0
    for index, placed in enumerate(solution["layout"]["placed_items"]):
        item = items[placed["item_id"]]
        transform = dict(placed["transformation"])
        if len(transform["translation"]) != 2:
            raise ValueError("Output translation must contain two coordinates")
        transform["rotation"] = f32(transform["rotation"], "output rotation")
        transform["translation"] = [f32(value, "output translation") for value in transform["translation"]]
        if not allowed_pose(item, transform):
            errors.append(f"Unauthorized pose at placement {index}")
        polygon = shape_geometry(item["shape"])
        if not polygon.is_valid or polygon.area <= 0:
            raise ValueError(f"Invalid source polygon for item {item['id']}")
        if transform.get("reflected", False):
            polygon = affinity.scale(polygon, xfact=1, yfact=-1, origin=(0.0, 0.0))
        polygon = affinity.rotate(polygon, transform["rotation"], origin=(0.0, 0.0))
        polygon = affinity.translate(polygon, *transform["translation"])
        outside = polygon.difference(container).area
        max_outside = max(max_outside, outside)
        xmin, ymin, xmax, ymax = polygon.bounds
        if (outside > relative_tolerance * polygon.area or
            xmin < -coordinate_tolerance or ymin < -coordinate_tolerance or
            xmax > length + coordinate_tolerance or ymax > height + coordinate_tolerance):
            errors.append(f"Placement {index} protrudes outside the strip")
        polygons.append(polygon)
    gap = f32(instance.get("min_item_separation", 0.0), "minimum separation")
    for i, first in enumerate(polygons):
        for j in range(i + 1, len(polygons)):
            second = polygons[j]
            overlap = first.intersection(second).area
            max_overlap = max(max_overlap, overlap)
            if overlap > relative_tolerance * min(first.area, second.area):
                errors.append(f"Positive overlap at pair {i},{j}: {overlap}")
            if gap > 0 and first.distance(second) + coordinate_tolerance < gap:
                errors.append(f"Minimum separation violated at pair {i},{j}")
    area = sum(shape_geometry(item["shape"]).area * item["demand"] for item in instance["items"])
    density = area / (length * height)
    raster = validate_raster(path, companion) if check_raster else None
    if raster is not None and not raster["valid"]:
        errors.append("Independent raster cell validation failed")
    return {"valid": not errors, "errors": errors, "items": sum(expected.values()), "length": length,
            "width": height, "vector_area": area, "density": density,
            "maximum_overlap_area": max_overlap, "maximum_outside_area": max_outside,
            "relative_tolerance": relative_tolerance, "absolute_area_tolerance": 0.0,
            "coordinate_tolerance": coordinate_tolerance, "raster": raster,
            "input_matches_expected": expected_input is not None,
            "physical_input_sha256": hashlib.sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest(),
            "paper_matches_external": companion is not None,
            "expected_input_sha256": hashlib.sha256(expected_bytes).hexdigest() if expected_bytes is not None else None,
            "output_sha256": hashlib.sha256(output_bytes).hexdigest(),
            "paper_sha256": hashlib.sha256(paper_bytes).hexdigest() if paper_bytes is not None else None,
            "validator": f"Shapely {shapely.__version__} / GEOS {shapely.geos_version_string}"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--expected-input", type=Path,
                        help="Frozen source instance; compare all physical constraints after f32 import")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--relative-tolerance", type=float, default=2e-6)
    parser.add_argument("--skip-raster", action="store_true")
    args = parser.parse_args()
    if not math.isfinite(args.relative_tolerance) or args.relative_tolerance < 0:
        parser.error("relative tolerance must be finite and nonnegative")
    report = validate_output(args.input, args.relative_tolerance, not args.skip_raster,
                             expected_input=args.expected_input)
    text = json.dumps(report, ensure_ascii=False, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text)
    print(text, end="")
    raise SystemExit(0 if report["valid"] else 1)


if __name__ == "__main__":
    main()
