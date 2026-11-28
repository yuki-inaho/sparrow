# /// script
# requires-python = ">=3.12"
# dependencies = ["nanobind>=2.9,<4", "cmake>=3.26,<5", "ninja>=1.11,<2"]
# ///
"""Regenerate geometric goldens from the original C++ kernels, never from Rust.

An optional original wheel can be used; by default the retained reference
sources are compiled in a temporary directory. Build metadata is expected to
change across machines, while numerical expectations must remain identical.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import zipfile


def load_kernels(reference: Path, build: Path, wheel: Path | None):
    native_hashes = {}
    modules = {}
    if wheel:
        with zipfile.ZipFile(wheel) as archive:
            for name in ("_polygon", "_raster"):
                matches = [p for p in archive.namelist()
                           if Path(p).name.startswith(name + ".") and p.endswith((".so", ".pyd"))]
                if len(matches) != 1:
                    raise ValueError(f"Expected one {name} extension in wheel")
                (build / Path(matches[0]).name).write_bytes(archive.read(matches[0]))
    else:
        subprocess.run(["cmake", "-S", str(reference), "-B", str(build), "-G", "Ninja",
                        "-DCMAKE_BUILD_TYPE=Release", f"-DPython_EXECUTABLE={sys.executable}"], check=True)
        subprocess.run(["cmake", "--build", str(build), "--parallel", "2"], check=True)
    for name in ("_polygon", "_raster"):
        matches = [p for p in build.rglob(name + ".*") if p.suffix in (".so", ".pyd")]
        if len(matches) != 1:
            raise RuntimeError(f"Expected one compiled extension for {name}: {matches}")
        target = matches[0]
        native_hashes[name] = hashlib.sha256(target.read_bytes()).hexdigest()
        spec = importlib.util.spec_from_file_location(name, target)
        if spec is None or spec.loader is None:
            raise RuntimeError(f"Cannot load {name}")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        modules[name] = module
    return modules, native_hashes


def generate(polygon, raster):
    rectangle = [[[-2., -1.], [4., -1.], [4., 3.], [-2., 3.]]]
    notch = [[[-10., -10.], [10., -10.], [10., 10.], [1., 10.], [1., 5.], [-1., 5.], [-1., 10.], [-10., 10.]]]
    frame = [[[-1., -1.], [8., -1.], [8., 8.], [-1., 8.]], [[2., 2.], [5., 2.], [5., 5.], [2., 5.]]]
    delta = 2.**-42
    short_edge = [[[0., 0.], [2., 0.], [2., 1.], [2., 1. + delta], [2., 2.], [1., 2.]]]
    continuous = []
    for name, rings, queries in [
        ('rectangle_contact', rectangle, [[1.5,1.],[4.,1.],[-2.,-1.],[4.01,1.],[0.,0.],[3.5,2.5]]),
        ('concave_depth_discontinuity', notch, [[-2.,0.],[-1.,0.],[0.,0.],[1.,0.],[2.,0.]]),
        ('positive_area_hole', frame, [[3.,3.],[1.5,3.],[2.,3.],[0.,0.],[5.,3.]]),
        ('nonzero_subtolerance_edge', short_edge, [[.25,1.],[1.,1.],[.25,1. + delta],[1.5,1.5]]),
    ]:
        continuous.append({'name':name,'rings':rings,'queries':[{'point':q,'depths':list(polygon.directional_depth(rings,*q))} for q in queries]})
    line_cases = [
        ('rectangle_nearest_tie', [rectangle], [[0.,0.]], [1.], 0, 1., -3., 8., 5.1),
        ('notch_event_minimum', [notch], [[0.,0.]], [1.], 0, 0., -2., 2., -2.),
        ('short_edge_event_minimum', [short_edge], [[0.,0.]], [1.], 0, 1., .1, 1.5, 1.),
        ('hole_inside', [frame], [[0.,0.]], [1.], 0, 3., 0., 4., 1.),
        ('weighted_x', [notch,rectangle,frame], [[0.,0.],[2.1,1.7],[-1.3,-1.1]], [1.,2.7,.6], 0, 2.41, .2, 4.3, 2.),
        ('weighted_y', [notch,rectangle,frame], [[0.,0.],[2.1,1.7],[-1.3,-1.1]], [1.,2.7,.6], 1, 2.41, .2, 4.3, 2.),
    ]
    continuous_lines = []
    for name,rings,offsets,weights,axis,fixed,lower,upper,current in line_cases:
        args={'rings':rings,'offsets':offsets,'weights':weights,'axis':axis,'fixed':fixed,'lower':lower,'upper':upper,'current':current}
        position,score=polygon.line_minimum(**args)
        continuous_lines.append({'name':name,'input':args,'position':position,'score':score})

    raster_inputs = [
        ('rectangle', [[1,1],[1,1]], [[1,1],[1,1]]),
        ('concavity', [[1,0,1],[1,0,1],[1,1,1]], [[1],[1]]),
        ('hole', [[1,1,1,1,1],[1,0,0,0,1],[1,0,0,0,1],[1,0,0,0,1],[1,1,1,1,1]], [[1,1],[1,1]]),
        ('disconnected_scanlines', [[1,0,0],[0,0,1],[1,1,1]], [[1,0],[0,1]]),
    ]
    raster_geometry=[]
    for name, first, second in raster_inputs:
        nfp=raster.NoFitRaster(first,second)
        queries=[]
        for y in range(-len(second)-1,len(first)+2):
            for x in range(-len(second[0])-1,len(first[0])+2):
                queries.append({'point':[x,y],'contains':nfp.contains(x,y),'depths':list(nfp.penetration_depths(x,y)),'penalty':nfp.penetration(x,y)})
        raster_geometry.append({'name':name,'first':first,'second':second,'queries':queries,'rows':nfp.scanlines(0),'columns':nfp.scanlines(1),'corners':nfp.corners()})

    rng=random.Random(20261128)
    raster_lines=[]
    for case in range(24):
        masks=[]
        for _ in range(5):
            mask=[[int(rng.random()<.8) for _ in range(6)] for _ in range(5)]
            mask[2][2]=1
            masks.append(mask)
        positions=[[rng.randrange(4),rng.randrange(4)] for _ in range(5)]
        args={'masks':masks,'positions':positions,'moving':case%5,'length':9,'width':8,'axis':case%2,'weights':[1.,1.25,2.,.75,1.5]}
        expected={mode:raster.debug_line_search(**args,mode=mode) for mode in ('paper','exact','full')}
        assert expected['exact']['coordinate']==expected['full']['coordinate']
        assert expected['exact']['value']==expected['full']['value']
        raster_lines.append({'name':f'fixed_weighted_line_{case:02d}','input':args,'expected':expected})

    return continuous, continuous_lines, raster_geometry, raster_lines


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, default=Path(__file__).resolve().parents[1] / "tests/reference")
    parser.add_argument("--wheel", type=Path)
    parser.add_argument("--output", type=Path, required=True,
                        help="Explicit destination; tracked goldens are never overwritten implicitly")
    args = parser.parse_args()
    reference = args.reference.resolve()
    with tempfile.TemporaryDirectory(prefix="sparrow-cpp-oracle-") as directory:
        modules, hashes = load_kernels(reference, Path(directory), args.wheel)
        continuous, lines, raster_geometry, raster_lines = generate(modules["_polygon"], modules["_raster"])
        result = {
            "schema_version": 1,
            "origin": "Original C++ nanobind reference; expected values are not computed from Rust.",
            "wheel_sha256": hashlib.sha256(args.wheel.read_bytes()).hexdigest() if args.wheel else None,
            "native_sha256": hashes,
            "source_sha256": {path: hashlib.sha256((reference / path).read_bytes()).hexdigest()
                              for path in ("cpp/polygon.cpp", "cpp/raster.cpp", "src/strip_packing/polygon.py", "src/strip_packing/raster.py")},
            "tolerance": {"continuous_absolute": 1e-8, "raster_integer": 0, "weighted_score_absolute": 1e-10},
            "continuous_geometry": continuous, "continuous_lines": lines,
            "raster_geometry": raster_geometry, "raster_lines": raster_lines,
        }
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
        print(json.dumps({"output": str(args.output), "sha256": hashlib.sha256(args.output.read_bytes()).hexdigest()}))


if __name__ == "__main__":
    main()
