# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Uniformly scale complete benchmark instances to a declared strip height.

This changes units for every solver alike. It never repairs polygons, changes
demands, or changes orientation permissions. The manifest records both inputs.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def scale_shape(shape: dict, factor: float):
    kind, data = shape["type"], shape["data"]
    def ring(points):
        return [[x * factor, y * factor] for x, y in points]
    if kind == "simple_polygon":
        shape["data"] = ring(data)
    elif kind == "polygon":
        data["outer"] = ring(data["outer"])
        data["inner"] = [ring(points) for points in data.get("inner", [])]
    elif kind == "rectangle":
        for key in ("x_min", "y_min", "width", "height"):
            data[key] *= factor
    else:
        raise ValueError(f"Unsupported benchmark shape: {kind}")


def prepare(paths: list[Path], output: Path, height: float):
    if not math.isfinite(height) or height <= 0:
        raise ValueError("Target height must be finite and positive")
    output.mkdir(parents=True, exist_ok=True)
    manifest = {"target_strip_height": height, "generator": "scripts/prepare_comparison_inputs.py",
                "generator_sha256": digest(Path(__file__)), "inputs": []}
    names = set()
    for source in paths:
        data = json.loads(source.read_text())
        source_height = data["strip_height"]
        if not math.isfinite(source_height) or source_height <= 0:
            raise ValueError("Invalid source strip height")
        factor = height / source_height
        scaled = deepcopy(data)
        scaled["strip_height"] = height
        if "min_item_separation" in scaled:
            scaled["min_item_separation"] *= factor
        for item in scaled["items"]:
            scale_shape(item["shape"], factor)
        if source.name in names:
            raise ValueError("Duplicate output name")
        names.add(source.name)
        target = output / source.name
        target.write_text(json.dumps(scaled, ensure_ascii=False, indent=2) + "\n")
        manifest["inputs"].append({
            "name": data["name"], "source_path": str(source.resolve().relative_to(ROOT)),
            "source_sha256": digest(source), "source_strip_height": source_height,
            "scale": factor, "path": str(target.resolve().relative_to(ROOT)),
            "sha256": digest(target), "strip_height": height,
            "pieces": sum(item["demand"] for item in data["items"]),
        })
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", nargs="+", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--height", type=float, default=40.0)
    args = parser.parse_args()
    print(json.dumps(prepare(args.inputs, args.output, args.height), indent=2))


if __name__ == "__main__":
    main()
