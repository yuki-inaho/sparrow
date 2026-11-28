# /// script
# requires-python = ">=3.12"
# dependencies = ["shapely==2.1.2", "numpy>=2,<3"]
# ///
"""Independent validation contract: immutable inputs and matching public/native poses.

Run with ``uv run tests/test_validation.py``. Tests use small hand-built layouts;
no optimizer runs or benchmark outcomes are required.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path
import struct
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from validate_packing import grid_coordinate, physical_signature, validate_output


def imported(value):
    return struct.unpack("<f", struct.pack("<f", value))[0]


def fixture():
    source = {
        "name": "unit_squares", "strip_height": 1.0, "min_item_separation": 0.0,
        "items": [{"id": 11, "demand": 2, "min_quality": None,
                   "shape": {"type": "simple_polygon", "data": [[0, 0], [1, 0], [1, 1], [0, 1]]},
                   "orientation": {"rotation": {"mode": "discrete", "angles": [0.0]},
                                   "reflection_axes": []}}],
    }
    output = {
        "instance": copy.deepcopy(source),
        "solution": {"strip_width": 2.0, "layout": {"container_id": 0, "placed_items": [
            {"item_id": 11, "transformation": {"rotation": 0.0, "translation": [x, 0.0],
                                                 "reflected": False}} for x in (0.0, 1.0)]}},
    }
    piece = {"id": "11", "vertices": [[0, 0], [1, 0], [1, 1], [0, 1]],
             "holes": [], "angles": [0.0]}
    paper = {
        "schema_version": 1,
        "instance": {"name": "unit_squares", "width": 1.0, "pieces": [copy.deepcopy(piece), piece]},
        "solution": {"method": "gcdh", "length": 2.0,
                     "positions": [{"x": x, "y": 0.0, "angle": 0.0} for x in (0.0, 1.0)],
                     "diagnostics": {"resolution": 1}},
    }
    return source, output, paper


class ValidationContract(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.source_path = self.directory / "source.json"
        self.output_path = self.directory / "final.json"
        self.paper_path = self.directory / "final.paper.json"

    def write(self, source, output, paper=None):
        self.source_path.write_text(json.dumps(source))
        self.output_path.write_text(json.dumps(output))
        if paper is None:
            self.paper_path.unlink(missing_ok=True)
        else:
            self.paper_path.write_text(json.dumps(paper))

    def check(self, source, output, paper=None, **options):
        self.write(source, output, paper)
        return validate_output(self.output_path, expected_input=self.source_path, **options)

    def test_boundary_contact_is_valid_and_evidence_is_bound(self):
        source, output, _ = fixture()
        report = self.check(source, output)
        self.assertTrue(report["valid"])
        self.assertTrue(report["input_matches_expected"])
        self.assertFalse(report["paper_matches_external"])
        self.assertEqual(report["density"], 1.0)
        self.assertEqual(report["maximum_overlap_area"], 0.0)
        self.assertEqual(report["expected_input_sha256"], hashlib.sha256(self.source_path.read_bytes()).hexdigest())
        self.assertEqual(report["output_sha256"], hashlib.sha256(self.output_path.read_bytes()).hexdigest())
        self.assertIsNone(report["paper_sha256"])

    def test_overlap_and_outside_are_rejected(self):
        for x, expected in ((0.5, "Positive overlap"), (1.25, "protrudes outside")):
            with self.subTest(x=x):
                source, output, _ = fixture()
                output["solution"]["layout"]["placed_items"][1]["transformation"]["translation"][0] = x
                report = self.check(source, output)
                self.assertFalse(report["valid"])
                self.assertTrue(any(expected in error for error in report["errors"]))

    def test_missing_demand_is_rejected(self):
        source, output, _ = fixture()
        output["solution"]["layout"]["placed_items"].pop()
        self.assertFalse(self.check(source, output)["valid"])

    def test_unauthorized_rotation_and_reflection_are_rejected(self):
        for field, value in (("rotation", 90.0), ("reflected", True)):
            with self.subTest(field=field):
                source, output, _ = fixture()
                output["solution"]["layout"]["placed_items"][0]["transformation"][field] = value
                report = self.check(source, output)
                self.assertFalse(report["valid"])
                self.assertTrue(any("Unauthorized pose" in error for error in report["errors"]))

    def test_embedded_problem_cannot_drop_a_piece(self):
        source, output, _ = fixture()
        output["instance"]["items"][0]["demand"] = 1
        output["solution"]["layout"]["placed_items"].pop()
        output["solution"]["strip_width"] = 1.0
        with self.assertRaisesRegex(ValueError, "physical input differs"):
            self.check(source, output)

    def test_each_physical_constraint_is_compared(self):
        mutations = {
            "height": lambda instance: instance.update(strip_height=2.0),
            "geometry": lambda instance: instance["items"][0]["shape"]["data"][1].__setitem__(0, 0.75),
            "ID": lambda instance: instance["items"][0].update(id=12),
            "rotation": lambda instance: instance["items"][0]["orientation"]["rotation"].update(angles=[0.0, 90.0]),
            "reflection": lambda instance: instance["items"][0]["orientation"].update(reflection_axes=[0.0]),
            "quality": lambda instance: instance["items"][0].update(min_quality=1),
            "separation": lambda instance: instance.update(min_item_separation=0.25),
        }
        for field, mutate in mutations.items():
            with self.subTest(field=field):
                source, output, _ = fixture()
                mutate(output["instance"])
                with self.assertRaisesRegex(ValueError, "physical input differs"):
                    self.check(source, output)

    def test_metadata_changes_do_not_change_physical_identity(self):
        source, output, _ = fixture()
        output["instance"].update(name="different_label", ignored_drawing_hint="unused.dxf")
        self.assertTrue(self.check(source, output)["valid"])

    def test_source_and_output_use_the_same_f32_import(self):
        source, output, _ = fixture()
        source["strip_height"] = 0.1
        source["items"][0]["shape"]["data"] = [[0, 0], [1, 0], [1, 0.1], [0, 0.1]]
        output["instance"] = copy.deepcopy(source)
        output["instance"]["strip_height"] = 0.10000000149011612
        output["instance"]["items"][0]["shape"]["data"][2][1] = 0.10000000149011612
        output["instance"]["items"][0]["shape"]["data"][3][1] = 0.10000000149011612
        report = self.check(source, output)
        self.assertTrue(report["valid"])
        self.assertEqual(report["width"], 0.10000000149011612)
        self.assertEqual(report["vector_area"], 2 * 0.10000000149011612)
        self.assertEqual(physical_signature(source), physical_signature(output["instance"]))

    def test_separation_is_checked_geometrically(self):
        source, output, _ = fixture()
        source["min_item_separation"] = 0.25
        output["instance"] = copy.deepcopy(source)
        report = self.check(source, output)
        self.assertFalse(report["valid"])
        self.assertTrue(any("Minimum separation" in error for error in report["errors"]))

    def test_valid_native_raster_has_independent_cell_evidence(self):
        source, output, paper = fixture()
        report = self.check(source, output, paper)
        self.assertTrue(report["valid"])
        self.assertTrue(report["paper_matches_external"])
        self.assertEqual(report["raster"]["occupied_cells"], 2)
        self.assertEqual(report["raster"]["overlapping_cells"], 0)
        self.assertEqual(report["paper_sha256"], hashlib.sha256(self.paper_path.read_bytes()).hexdigest())

    def test_native_problem_cannot_change_source_constraints(self):
        mutations = {
            "width": lambda paper: paper["instance"].update(width=2),
            "ID": lambda paper: paper["instance"]["pieces"][0].update(id="12"),
            "geometry": lambda paper: paper["instance"]["pieces"][0]["vertices"][1].__setitem__(0, 0.75),
            "angles": lambda paper: paper["instance"]["pieces"][0].update(angles=[0.0, 90.0]),
            "piece_count": lambda paper: paper["instance"]["pieces"].pop(),
            "position_count": lambda paper: paper["solution"]["positions"].pop(),
            "method": lambda paper: paper["solution"].update(method="unknown"),
            "length": lambda paper: paper["solution"].update(length=3.0),
        }
        for field, mutate in mutations.items():
            with self.subTest(field=field):
                source, output, paper = fixture()
                mutate(paper)
                with self.assertRaises(ValueError):
                    self.check(source, output, paper)

    def test_native_f64_geometry_must_be_the_promoted_external_geometry(self):
        source, output, paper = fixture()
        source["strip_height"] = 0.1
        source["items"][0]["shape"]["data"] = [[0, 0], [1, 0], [1, 0.1], [0, 0.1]]
        output["instance"] = copy.deepcopy(source)
        paper["instance"]["width"] = imported(0.1)
        paper["solution"]["method"] = "fits"
        for piece in paper["instance"]["pieces"]:
            piece["vertices"] = [[0, 0], [1, 0], [1, imported(0.1)], [0, imported(0.1)]]
        self.assertTrue(self.check(source, output, paper)["valid"])
        # Both spellings round to the same f32, but the paper model stores f64:
        # accepting raw 0.1 here would let its geometry differ from the import.
        paper["instance"]["pieces"][0]["vertices"][2][1] = 0.1
        with self.assertRaisesRegex(ValueError, "geometry, ID or orientations"):
            self.check(source, output, paper)

    def test_native_and_exported_poses_must_correspond(self):
        source, output, paper = fixture()
        paper["solution"]["positions"][0]["x"] = 0.25
        with self.assertRaisesRegex(ValueError, "translations differ"):
            self.check(source, output, paper)
        source, output, paper = fixture()
        paper["solution"]["positions"][0]["angle"] = 90.0
        with self.assertRaisesRegex(ValueError, "Unauthorized paper angle"):
            self.check(source, output, paper)

    def test_raster_coordinates_and_resolution_must_be_on_declared_grid(self):
        for resolution in (0, -1, 1.5, True):
            with self.subTest(resolution=resolution):
                source, output, paper = fixture()
                paper["solution"]["diagnostics"]["resolution"] = resolution
                with self.assertRaisesRegex(ValueError, "positive integer"):
                    self.check(source, output, paper)
        source, output, paper = fixture()
        paper["solution"]["length"] = output["solution"]["strip_width"] = 2.25
        with self.assertRaisesRegex(ValueError, "integer grid"):
            self.check(source, output, paper)

    def test_stepped_angle_set_retains_f32_permission(self):
        source, output, paper = fixture()
        source["items"][0]["orientation"]["rotation"] = {"mode": "stepped", "step": 360.0 / 7.0}
        output["instance"] = copy.deepcopy(source)
        for piece in paper["instance"]["pieces"]:
            piece["angles"] = [imported(index * 360.0 / 7.0) for index in range(7)]
        paper["solution"]["method"] = "fits"
        self.assertTrue(self.check(source, output, paper)["valid"])
        paper["instance"]["pieces"][0]["angles"][1] = 360.0 / 7.0
        with self.assertRaisesRegex(ValueError, "orientations differ"):
            self.check(source, output, paper)

    def test_nonquadrantal_pose_rounds_to_public_transform(self):
        source, output, paper = fixture()
        source["strip_height"] = 2.0
        source["items"][0]["demand"] = 1
        source["items"][0]["shape"]["data"] = [[2, 3], [3, 3], [3, 4], [2, 4]]
        source["items"][0]["orientation"]["rotation"]["angles"] = [45.0]
        output["instance"] = copy.deepcopy(source)
        output["solution"]["layout"]["placed_items"] = [{"item_id": 11, "transformation": {
            "rotation": 45.0, "translation": [imported(math.sqrt(2)), imported(-5 / math.sqrt(2))],
            "reflected": False}}]
        paper["instance"].update(width=2.0, pieces=[{"id": "11", "vertices": source["items"][0]["shape"]["data"],
                                                  "holes": [], "angles": [45.0]}])
        paper["solution"].update(method="fits", positions=[{"x": 0.0, "y": 0.0, "angle": 45.0}])
        self.assertTrue(self.check(source, output, paper)["valid"])
        output["solution"]["layout"]["placed_items"][0]["transformation"]["translation"][0] += 0.001
        with self.assertRaisesRegex(ValueError, "translations differ"):
            self.check(source, output, paper)

    def test_nonzero_origin_rotation_matches_exported_transform(self):
        source, output, paper = fixture()
        source["strip_height"] = 2.0
        source["items"][0]["demand"] = 1
        source["items"][0]["shape"]["data"] = [[2, 3], [4, 3], [4, 4], [2, 4]]
        source["items"][0]["orientation"]["rotation"]["angles"] = [90.0]
        output["instance"] = copy.deepcopy(source)
        output["solution"]["strip_width"] = 1.0
        output["solution"]["layout"]["placed_items"] = [{"item_id": 11, "transformation": {
            "rotation": 90.0, "translation": [4.0, -2.0], "reflected": False}}]
        paper["instance"].update(width=2.0, pieces=[{"id": "11", "vertices": source["items"][0]["shape"]["data"],
                                                  "holes": [], "angles": [90.0]}])
        paper["solution"].update(length=1.0, positions=[{"x": 0.0, "y": 0.0, "angle": 90.0}])
        self.assertTrue(self.check(source, output, paper)["valid"])

    def test_holes_are_part_of_both_input_and_native_identity(self):
        source, output, paper = fixture()
        hole = [[0.25, 0.25], [0.75, 0.25], [0.75, 0.75], [0.25, 0.75]]
        source["items"][0]["shape"] = {"type": "polygon", "data": {
            "outer": source["items"][0]["shape"]["data"], "inner": [hole]}}
        output["instance"] = copy.deepcopy(source)
        for piece in paper["instance"]["pieces"]:
            piece["holes"] = [copy.deepcopy(hole)]
        self.assertTrue(self.check(source, output, paper)["valid"])
        paper["instance"]["pieces"][0]["holes"] = []
        with self.assertRaisesRegex(ValueError, "geometry, ID or orientations"):
            self.check(source, output, paper)

    def test_skipping_raster_does_not_skip_native_identity(self):
        source, output, paper = fixture()
        paper["instance"]["pieces"][0]["id"] = "forged"
        with self.assertRaisesRegex(ValueError, "geometry, ID or orientations"):
            self.check(source, output, paper, check_raster=False)

    def test_large_canonical_grid_coordinate_avoids_absolute_tolerance(self):
        self.assertEqual(grid_coordinate(1_000_000_001 / 3, 3, "test coordinate"), 1_000_000_001)
        with self.assertRaisesRegex(ValueError, "integer grid"):
            grid_coordinate(0.25, 3, "test coordinate")

    def test_optional_expected_input_is_reported_explicitly(self):
        source, output, _ = fixture()
        self.write(source, output)
        report = validate_output(self.output_path)
        self.assertTrue(report["valid"])
        self.assertFalse(report["input_matches_expected"])
        self.assertIsNone(report["expected_input_sha256"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
