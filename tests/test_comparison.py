# /// script
# requires-python = ">=3.12"
# dependencies = ["shapely==2.1.2", "numpy>=2,<3"]
# ///
"""Comparison evidence contract, using tiny fake solver processes.

Run with ``uv run tests/test_comparison.py``. No optimizer or benchmark runs.
The real validator checks generated square layouts except when a test explicitly
injects a geometry-library error or a missing raster-validation report.
"""
from __future__ import annotations

import contextlib
import copy
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from shapely.errors import GEOSException

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import compare_algorithms as comparison


class ComparisonContract(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.binary = self.root / "fake-solver"
        self.binary.write_bytes(b"not executed: subprocess.run is replaced by the test")
        self.source = {
            "name": "squares", "strip_height": 1.0,
            "items": [{"id": 11, "demand": 2,
                       "orientation": {"rotation": {"mode": "discrete", "angles": [0.0]}},
                       "shape": {"type": "simple_polygon", "data": [[0, 0], [1, 0], [1, 1], [0, 1]]}}],
        }
        self.source_path = self.root / "squares.json"
        self.source_path.write_text(json.dumps(self.source))
        self.protocol = {
            "inputs": [{"name": "squares", "path": "squares.json", "scale": 1.0,
                        "sha256": comparison.sha256(self.source_path)}],
            "seeds": [0, 1],
            "variants": [{"name": "gcdh-paper", "algorithm": "gcdh", "candidate_mode": "paper"}],
            "expected_trials": 2, "workers": 1, "search_seconds": 2,
            "process_timeout_seconds": 5, "resolution": 2,
            "max_outer": 10, "max_gls": 3, "max_sweeps": 4, "max_axis_passes": 6,
            "validation_relative_tolerance": 2e-6,
        }
        self.run_index = 0

    def metrics(self, algorithm="gcdh", seed=0, mode="paper"):
        config = {key: self.protocol[key] for key in ("max_outer", "max_gls", "max_sweeps", "max_axis_passes")}
        config.update(seed=seed, candidate_mode=mode, resolution=self.protocol["resolution"],
                      time_limit={"secs": self.protocol["search_seconds"], "nanos": 0})
        if algorithm == "sparrow":
            config = {"exploration_seconds": 1.6, "compression_seconds": 0.4,
                      "exploration_workers": 1, "compression_workers": 1}
        return {"algorithm": algorithm, "seed": seed, "workers": 1,
                "candidate_mode": mode if algorithm == "gcdh" else None,
                "resolution": self.protocol["resolution"] if algorithm == "gcdh" else None,
                "configuration": config, "preparation_seconds": 0.01, "search_seconds": 0.05,
                "construction_seconds": 0.02, "optimization_seconds": 0.03, "elapsed_seconds": 0.07}

    def output(self):
        return {"instance": copy.deepcopy(self.source), "solution": {"strip_width": 2.0,
                "layout": {"placed_items": [{"item_id": 11, "transformation": {
                    "rotation": 0.0, "translation": [x, 0.0], "reflected": False}} for x in (0.0, 1.0)]}}}

    def paper(self, algorithm="gcdh", mode="paper"):
        piece = {"id": "11", "vertices": [[0, 0], [1, 0], [1, 1], [0, 1]], "holes": [], "angles": [0.0]}
        return {"instance": {"name": "squares", "width": 1.0, "pieces": [copy.deepcopy(piece), piece]},
                "solution": {"method": algorithm, "length": 2.0,
                             "positions": [{"x": x, "y": 0.0, "angle": 0.0} for x in (0.0, 1.0)],
                             "diagnostics": {"resolution": self.protocol["resolution"], "candidate_mode": mode}}}

    def execute(self, mutate=None, validator=None):
        """Run the complete recorder with deterministic files from fake children."""
        self.run_index += 1
        output = self.root / f"results-{self.run_index}"
        protocol_path = self.root / "protocol.json"
        protocol_path.write_text(json.dumps(self.protocol))
        commands = []

        def fake_process(command, **_):
            commands.append(command)
            algorithm = command[command.index("--algorithm") + 1]
            mode = command[command.index("--candidate-mode") + 1] if "--candidate-mode" in command else "paper"
            seed = int(command[command.index("-s") + 1])
            directory = Path(command[command.index("--output-dir") + 1])
            stem = directory / "final_squares"
            stem.with_suffix(".json").write_text(json.dumps(self.output()))
            stem.with_suffix(".metrics.json").write_text(json.dumps(self.metrics(algorithm, seed, mode)))
            stem.with_suffix(".svg").write_text('<svg xmlns="http://www.w3.org/2000/svg"/>')
            if algorithm != "sparrow":
                stem.with_suffix(".paper.json").write_text(json.dumps(self.paper(algorithm, mode)))
            if mutate:
                mutate(stem, algorithm, seed)
            return subprocess.CompletedProcess(command, 0, stdout="fake process completed")

        def git_output(command, **_):
            return "0" * 40 + "\n" if "rev-parse" in command else ""

        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(comparison, "ROOT", self.root))
            stack.enter_context(patch.object(comparison.subprocess, "run", side_effect=fake_process))
            stack.enter_context(patch.object(comparison.subprocess, "check_output", side_effect=git_output))
            if validator is not None:
                stack.enter_context(patch.object(comparison, "validate_output", side_effect=validator))
            stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
            exit_code = comparison.run(self.binary, protocol_path, output)
        return exit_code, json.loads((output / "trials.json").read_text()), output, commands

    def test_protocol_count_and_unique_ids_are_enforced(self):
        self.assertEqual(comparison.validate_protocol(self.protocol), {"squares-gcdh-paper-seed0", "squares-gcdh-paper-seed1"})
        for mutation in ("count", "seed", "input", "variant"):
            with self.subTest(mutation=mutation):
                protocol = copy.deepcopy(self.protocol)
                if mutation == "count":
                    protocol["expected_trials"] += 1
                elif mutation == "seed":
                    protocol["seeds"] = [0, 0]
                else:
                    field = "inputs" if mutation == "input" else "variants"
                    protocol[field] *= 2
                    protocol["expected_trials"] *= 2
                with self.assertRaises(ValueError):
                    comparison.validate_protocol(protocol)

    def test_effective_top_level_settings_must_match(self):
        for key, incorrect in {"algorithm": "fits", "seed": 99, "workers": 2,
                               "candidate_mode": "full", "resolution": 3}.items():
            with self.subTest(field=key):
                metrics = self.metrics()
                metrics[key] = incorrect
                with self.assertRaises(ValueError):
                    comparison.verify_metrics(metrics, self.protocol, self.protocol["variants"][0], 0)

    def test_paper_time_seed_and_every_iteration_cap_must_match(self):
        for key in ("seed", "time_limit", "max_outer", "max_gls", "max_sweeps", "max_axis_passes"):
            with self.subTest(field=key):
                metrics = self.metrics()
                metrics["configuration"][key] = {"secs": 3, "nanos": 0} if key == "time_limit" else 999
                with self.assertRaises(ValueError):
                    comparison.verify_metrics(metrics, self.protocol, self.protocol["variants"][0], 0)

    def test_gcdh_nested_mode_and_resolution_must_match(self):
        for key, incorrect in (("candidate_mode", "full"), ("resolution", 3)):
            with self.subTest(field=key):
                metrics = self.metrics()
                metrics["configuration"][key] = incorrect
                with self.assertRaises(ValueError):
                    comparison.verify_metrics(metrics, self.protocol, self.protocol["variants"][0], 0)

    def test_sparrow_phase_budget_and_workers_must_match(self):
        variant = {"name": "sparrow", "algorithm": "sparrow"}
        comparison.verify_metrics(self.metrics("sparrow"), self.protocol, variant, 0)
        for key in ("exploration_seconds", "compression_seconds", "exploration_workers", "compression_workers"):
            with self.subTest(field=key):
                metrics = self.metrics("sparrow")
                metrics["configuration"][key] += 1
                with self.assertRaises(ValueError):
                    comparison.verify_metrics(metrics, self.protocol, variant, 0)

    def test_measured_times_must_be_finite_and_nonnegative(self):
        for key in ("preparation_seconds", "search_seconds", "construction_seconds", "optimization_seconds", "elapsed_seconds"):
            for value in (-1.0, float("inf"), float("nan")):
                with self.subTest(field=key, value=value):
                    metrics = self.metrics()
                    metrics[key] = value
                    with self.assertRaises(ValueError):
                        comparison.verify_metrics(metrics, self.protocol, self.protocol["variants"][0], 0)

    def test_successful_trials_retain_artifact_hashes_and_exact_trial_set(self):
        self.protocol["variants"] = [{"name": "sparrow", "algorithm": "sparrow"},
                                     {"name": "fits", "algorithm": "fits"}, *self.protocol["variants"]]
        self.protocol["expected_trials"] = 6
        code, records, output, commands = self.execute()
        self.assertEqual(code, 0)
        self.assertEqual(len(records), 6)
        self.assertEqual({row["trial_id"] for row in records}, comparison.validate_protocol(self.protocol))
        self.assertEqual([command[command.index("--algorithm") + 1] for command in commands],
                         ["sparrow", "fits", "gcdh", "fits", "gcdh", "sparrow"])
        for row in records:
            self.assertEqual(row["status"], "ok")
            self.assertEqual(set(row["artifacts"]), {"solution", "metrics", "svg", "validation"}
                             | ({"paper"} if row["algorithm"] != "sparrow" else set()))
            for artifact in row["artifacts"].values():
                self.assertEqual(artifact["sha256"], hashlib.sha256((output / artifact["path"]).read_bytes()).hexdigest())
            if row["algorithm"] == "gcdh":
                self.assertTrue(row["raster_validation"]["valid"])

    def test_missing_gcdh_companion_is_a_retained_failure(self):
        def omit_first(stem, _, seed):
            if seed == 0:
                stem.with_suffix(".paper.json").unlink()
        code, records, _, _ = self.execute(mutate=omit_first)
        self.assertEqual(code, 1)
        self.assertEqual([row["status"] for row in records], ["failed", "ok"])
        self.assertNotIn("paper", records[0]["artifacts"])
        self.assertIn(".paper.json", records[0]["error"])

    def test_gcdh_companion_settings_must_match_the_protocol(self):
        for key, incorrect in (("candidate_mode", "full"), ("resolution", 3)):
            with self.subTest(field=key):
                def change_companion(stem, _, seed):
                    if seed == 0:
                        path = stem.with_suffix(".paper.json")
                        data = json.loads(path.read_text())
                        data["solution"]["diagnostics"][key] = incorrect
                        path.write_text(json.dumps(data))
                code, records, _, _ = self.execute(mutate=change_companion)
                self.assertEqual(code, 1)
                self.assertEqual([row["status"] for row in records], ["failed", "ok"])

    def test_missing_raster_validation_cannot_be_successful(self):
        original = comparison.validate_output
        def without_raster(*args, **kwargs):
            result = original(*args, **kwargs)
            result["raster"] = None
            return result
        code, records, _, _ = self.execute(validator=without_raster)
        self.assertEqual(code, 1)
        self.assertEqual([row["status"] for row in records], ["failed", "failed"])
        self.assertTrue(all("raster validation is missing" in row["error"] for row in records))

    def test_validated_raster_resolution_must_match_the_protocol(self):
        original = comparison.validate_output
        def wrong_resolution(*args, **kwargs):
            result = original(*args, **kwargs)
            result["raster"]["resolution"] += 1
            return result
        code, records, _, _ = self.execute(validator=wrong_resolution)
        self.assertEqual(code, 1)
        self.assertEqual([row["status"] for row in records], ["failed", "failed"])
        self.assertTrue(all("raster resolution differs" in row["error"] for row in records))

    def test_geos_exception_retains_failure_and_continues_the_trial_set(self):
        original = comparison.validate_output
        calls = []
        def fail_first(*args, **kwargs):
            calls.append(kwargs["expected_input"])
            if len(calls) == 1:
                raise GEOSException("Injected topology failure")
            return original(*args, **kwargs)
        code, records, output, _ = self.execute(validator=fail_first)
        self.assertEqual(code, 1)
        self.assertEqual(calls, [self.source_path, self.source_path])
        self.assertEqual([row["status"] for row in records], ["failed", "ok"])
        self.assertIn("Injected topology failure", records[0]["error"])
        self.assertEqual(set(records[0]["artifacts"]), {"solution", "metrics", "paper", "svg"})
        for artifact in records[0]["artifacts"].values():
            self.assertEqual(artifact["sha256"], comparison.sha256(output / artifact["path"]))
        summary = json.loads((output / "summary.json").read_text())
        self.assertEqual((summary[0]["attempted"], summary[0]["valid"], summary[0]["failed"]), (2, 1, 1))


if __name__ == "__main__":
    unittest.main(verbosity=2)
