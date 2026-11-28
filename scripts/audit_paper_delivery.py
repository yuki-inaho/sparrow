#!/usr/bin/env python3
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Audit retained paper-packing evidence without rerunning the solvers.

The audit checks the frozen protocol, every trial and artifact hash, effective
settings, independent validation reports, aggregate arithmetic, terminal
interaction evidence, and local documentation links. It is not a replacement
for the completion guard, lead acceptance, or independent geometry validation.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile
import unicodedata
from urllib.parse import unquote, urlsplit


class AuditError(ValueError):
    """A retained artifact violates the accepted delivery contract."""


def require(condition, message):
    if not condition:
        raise AuditError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def finite(value):
    return type(value) in (int, float) and math.isfinite(value)


def close(actual, expected, label, *, relative=1e-12, absolute=1e-14):
    require(finite(actual) and finite(expected)
            and math.isclose(actual, expected, rel_tol=relative, abs_tol=absolute),
            f"{label}: {actual!r} differs from {expected!r}")


def f32(value):
    return struct.unpack("!f", struct.pack("!f", value))[0]


def external_number(value):
    """Compare geometry after the public f32 boundary, including decimal JSON."""
    if isinstance(value, list):
        return [external_number(item) for item in value]
    if isinstance(value, dict):
        return {key: external_number(item) for key, item in value.items()}
    return f32(value) if type(value) in (int, float) else value


def instance_identity(instance):
    items = []
    for item in instance["items"]:
        permission = item["orientation"]
        items.append({
            "id": item["id"], "demand": item["demand"],
            "rotation": external_number(permission["rotation"]),
            "reflection_axes": external_number(permission.get("reflection_axes", [])),
            "shape": external_number(item["shape"]),
            "min_quality": item.get("min_quality"),
        })
    require(len({item["id"] for item in items}) == len(items), "Duplicate item IDs")
    return {
        "name": instance["name"],
        "strip_height": f32(instance["strip_height"]),
        "min_item_separation": f32(instance.get("min_item_separation", 0.0)),
        "items": items,
    }


def statistics(values):
    """Independent arithmetic, rather than importing the comparison summarizer."""
    if not values:
        return None
    require(all(finite(value) for value in values), "Nonfinite aggregate input")
    ordered = sorted(values)
    count = len(values)
    mean = math.fsum(values) / count
    middle = count // 2
    median = ordered[middle] if count % 2 else (ordered[middle - 1] + ordered[middle]) / 2
    # Center differences before computing variance so identical large values
    # have exactly zero deviation, even if sum(values) / n rounds by one ULP.
    differences = [value - values[0] for value in values]
    difference_mean = math.fsum(differences) / count
    deviation = (math.sqrt(math.fsum((value - difference_mean) ** 2 for value in differences) / (count - 1))
                 if count > 1 else 0.0)
    return {"mean": mean, "median": median, "minimum": ordered[0],
            "maximum": ordered[-1], "sample_stddev": deviation}


STATISTIC_FIELDS = (
    "length", "original_unit_length", "density", "wall_seconds",
    "preparation_seconds", "search_seconds", "construction_seconds",
    "optimization_seconds", "solver_elapsed_seconds",
)


class Audit:
    def __init__(self, root):
        self.root = root.resolve()
        self.files = {}
        self.sections = []

    def path(self, relative):
        require(isinstance(relative, (str, Path)), "Missing artifact path")
        candidate = Path(relative)
        require(not candidate.is_absolute() and ".." not in candidate.parts,
                f"Artifact path must be relative to the repository: {relative}")
        resolved = (self.root / candidate).resolve()
        require(resolved.is_relative_to(self.root), f"Artifact escapes repository: {relative}")
        return resolved

    def file(self, relative, *, allow_empty=False):
        path = self.path(relative)
        require(path.is_file(), f"Missing file: {relative}")
        require(allow_empty or path.stat().st_size > 0, f"Empty file: {relative}")
        key = str(path.relative_to(self.root))
        self.files[key] = {"path": key, "sha256": digest(path), "bytes": path.stat().st_size}
        return path

    def read(self, relative):
        def invalid_constant(value):
            raise AuditError(f"Nonfinite JSON constant: {value}")
        return json.loads(self.file(relative).read_text(), parse_constant=invalid_constant)

    def hashed(self, reference, *, base="", allow_empty=False):
        require(isinstance(reference, dict), "Hash reference must be an object")
        path = self.file(Path(base) / reference["path"], allow_empty=allow_empty)
        require(re.fullmatch(r"[0-9a-f]{64}", reference.get("sha256", "")) is not None,
                f"Missing SHA-256: {reference['path']}")
        require(digest(path) == reference["sha256"], f"SHA-256 mismatch: {reference['path']}")
        return path

    def stage(self, name, operation):
        try:
            result = operation()
            self.sections.append({"id": name, "passed": True, "details": result})
            return result
        except (OSError, ValueError, KeyError, IndexError, TypeError, AttributeError, OverflowError) as error:
            self.sections.append({"id": name, "passed": False, "error": str(error)})
            return None


def verify_recorded_receipt(audit, relative, check_id):
    receipt = audit.read(relative)
    require(receipt.get("schema") == "recorded-check/1", f"{relative}: not a process receipt")
    require(receipt.get("check_id") == check_id, f"{relative}: wrong check ID")
    require(receipt.get("executed") is True and receipt.get("timed_out") is False
            and type(receipt.get("exit_code")) is int and receipt["exit_code"] == 0
            and receipt.get("runner_exit_code") == 0 and receipt.get("status") == "passed"
            and receipt.get("completion_eligible") is True
            and receipt.get("validation_errors") == [], f"{relative}: unsuccessful check")
    started = datetime.fromisoformat(receipt["started_at_utc"])
    finished = datetime.fromisoformat(receipt["finished_at_utc"])
    require(started.tzinfo is not None and finished.tzinfo is not None and finished >= started,
            f"{relative}: invalid process times")
    require(isinstance(receipt.get("argv"), list) and receipt["argv"],
            f"{relative}: missing executed command")
    for record in [receipt["stdout"], receipt["stderr"], *receipt["evidence"]]:
        original = Path(record["path"])
        require(original.is_absolute() and original.is_relative_to(audit.root),
                f"{relative}: recorded output is not in this execution repository")
        file = audit.file(original.relative_to(audit.root), allow_empty=True)
        require(digest(file) == record["sha256"] and file.stat().st_size == record["bytes"],
                f"{relative}: recorded output changed: {file.name}")
    return receipt


def verify_policy(audit, policy):
    require(policy["schema"] == "completion-policy/1", "Wrong policy schema")
    require(policy["required_dod_ids"] == [f"DOD-TR-{index}" for index in range(1, 7)],
            "Required DoD IDs changed")
    require(set(policy["required_checks"]) ==
            {"benchmark-comparison", "terminal-interaction", "final-evidence-check"},
            "Required completion checks changed")
    require(policy["not_before"] is None and policy["not_before_instruction_ref"] is None,
            "Unexpected invented continuation deadline")
    items = policy["required_execution_items"]
    require({item["id"] for item in items} ==
            {"benchmark-comparison-execution", "terminal-interaction-execution"},
            "Mandatory execution coverage changed")
    for item in items:
        require(item["required_check_ids"] and item["basis_evidence"],
                f"Unbound execution item: {item['id']}")
        for reference in item["basis_evidence"]:
            audit.hashed(reference)
    return {"dod_count": 6, "mandatory_executions": 2}


def verify_inventory(audit, policy):
    artifacts = policy["required_artifacts"]
    require(len({item["id"] for item in artifacts}) == len(artifacts), "Duplicate artifact IDs")
    for artifact in artifacts:
        audit.file(artifact["path"])
    return {"required_artifacts": len(artifacts)}


def verify_protocol(audit, policy):
    contract = policy["audit_contract"]
    directory = contract["benchmark_directory"]
    protocol = audit.read(Path(directory) / "protocol.json")
    require(protocol["expected_trials"] == contract["expected_trials"] == 45,
            "Expected comparison must contain 45 trials")
    require([item["name"] for item in protocol["inputs"]] == contract["expected_instances"],
            "Comparison input set changed")
    require(protocol["seeds"] == contract["expected_seeds"], "Comparison seed set changed")
    require([item["name"] for item in protocol["variants"]] == contract["expected_variants"],
            "Comparison variant set changed")
    require(protocol["workers"] == 1, "Comparison is not single-worker")
    require(protocol["resolution"] == 2 and protocol["normalization"]["target_strip_height"] == 40,
            "Comparison grid or normalization changed")
    manifest = audit.read(protocol["normalization"]["manifest"])
    require(manifest["inputs"] == protocol["inputs"], "Normalized input manifest differs from protocol")
    audit.hashed({"path": manifest["generator"], "sha256": manifest["generator_sha256"]})
    require(manifest["generator_sha256"] == protocol["normalization"]["generator_sha256"],
            "Normalization generator binding differs")
    for item in protocol["inputs"]:
        audit.hashed({"path": item["path"], "sha256": item["sha256"]})
        audit.hashed({"path": item["source_path"], "sha256": item["source_sha256"]})
        instance = audit.read(item["path"])
        require(instance["name"] == item["name"] and instance["strip_height"] == item["strip_height"],
                f"{item['name']}: wrong normalized instance")
        require(sum(piece["demand"] for piece in instance["items"]) == item["pieces"],
                f"{item['name']}: wrong physical piece count")
        close(item["scale"] * item["source_strip_height"], item["strip_height"],
              f"{item['name']}: normalization scale")
    return protocol


def verify_build(audit, policy, protocol):
    directory = Path(policy["audit_contract"]["benchmark_directory"])
    environment = audit.read(directory / "environment.json")
    build_path = audit.file(directory / "build.json")
    build = audit.read(directory / "build.json")
    require(environment["protocol_sha256"] == digest(audit.file(directory / "protocol.json")),
            "Environment is not bound to the frozen protocol")
    require(environment["build_info_sha256"] == digest(build_path),
            "Environment build evidence hash differs")
    require(environment["binary_sha256"] == build["binary_sha256"], "Build binary hash differs")
    for commit in (environment["source_commit"], build["source_commit"]):
        require(re.fullmatch(r"[0-9a-f]{40}", commit) is not None, "Invalid source commit")
    build_sources = ["Cargo.toml", "Cargo.lock", "src", "cli/Cargo.toml", "cli/src", ".cargo"]
    comparison = subprocess.run(
        ["git", "diff", "--exit-code", build["source_commit"], environment["source_commit"],
         "--", *build_sources], cwd=audit.root, capture_output=True, text=True, check=False)
    require(comparison.returncode == 0,
            "Compiled Rust sources differ between the build and comparison commits")
    require(environment["build_configuration"] == protocol["build"], "Effective build settings differ")
    require(build["profile"] == protocol["build"]["profile"]
            and build["features"] == protocol["build"]["features"], "Build flags differ")
    require(build["simd"] == protocol["build"]["simd"]
            and build["target_cpu_native"] == protocol["build"]["target_cpu_native"],
            "SIMD or host-specific build setting differs")
    require("rustc " in build["compiler"] and "cargo " in build["cargo"],
            "Compiler versions are not retained")
    require(isinstance(build["command"], list) and "--release" in build["command"]
            and "--locked" in build["command"], "Release build command is missing")
    reference = build["receipt"]
    if isinstance(reference, str):
        reference = {"path": reference, "sha256": build["receipt_sha256"]}
    require(environment["build_receipt"] == reference["path"], "Environment build receipt differs")
    audit.hashed(reference)
    receipt = verify_recorded_receipt(audit, reference["path"], "release-build")
    require(receipt["argv"] == build["command"], "Build command does not match execution receipt")
    require(any(item["sha256"] == build["binary_sha256"] for item in receipt["evidence"]),
            "Build receipt does not retain the measured binary hash")
    for key in ("platform", "architecture", "cpu_model", "python", "execution"):
        require(isinstance(environment.get(key), str) and environment[key], f"Missing environment {key}")
    require(type(environment["logical_cpus"]) is int and environment["logical_cpus"] > 0,
            "Missing logical CPU count")
    return {"source_commit": environment["source_commit"], "binary_sha256": environment["binary_sha256"]}


def verify_configuration(metrics, row, protocol, variant, seed, contract):
    expected = {"algorithm": variant["algorithm"], "seed": seed, "workers": protocol["workers"],
                "candidate_mode": variant.get("candidate_mode"),
                "resolution": protocol["resolution"] if variant["algorithm"] == "gcdh" else None}
    for key, value in expected.items():
        require(metrics.get(key) == value, f"{row['trial_id']}: effective {key} differs")
    config = metrics["configuration"]
    require(row["effective_configuration"] == config, "Trial configuration differs from saved metrics")
    if variant["algorithm"] == "sparrow":
        require(set(config) == {"exploration_seconds", "compression_seconds", "exploration_workers",
                                "compression_workers", "poly_simpl_tolerance", "narrow_concavity_cutoff_ratio"},
                "Incomplete Sparrow effective configuration")
        close(config["exploration_seconds"], protocol["search_seconds"] * 0.8,
              "Exploration budget", relative=1e-6, absolute=1e-8)
        close(config["compression_seconds"], protocol["search_seconds"] * 0.2,
              "Compression budget", relative=1e-6, absolute=1e-8)
        require(config["exploration_workers"] == config["compression_workers"] == protocol["workers"],
                "Sparrow phase worker settings differ")
        for key, value in contract["sparrow_preprocessing"].items():
            require(external_number(config[key]) == external_number(value),
                    f"Sparrow preprocessing changed: {key}")
    else:
        expected_config = dict(contract["paper_defaults"])
        expected_config.update({key: protocol[key] for key in
                                ("max_outer", "max_gls", "max_sweeps", "max_axis_passes", "resolution")})
        expected_config.update(seed=seed, candidate_mode=variant.get("candidate_mode", "paper"),
                               time_limit={"secs": protocol["search_seconds"], "nanos": 0})
        require(config == expected_config, f"Paper effective configuration differs: {config}")


def verify_trial(audit, row, item, variant, protocol, contract):
    directory = Path(contract["benchmark_directory"])
    trial_id = row["trial_id"]
    seed = row["seed"]
    require(row["instance"] == item["name"] and row["variant"] == variant["name"]
            and row["algorithm"] == variant["algorithm"], f"{trial_id}: trial identity differs")
    require(row["status"] == "ok" and type(row["exit_code"]) is int and row["exit_code"] == 0
            and row["validation_valid"] is True, f"{trial_id}: unsuccessful or unverified trial")
    expected_names = set(contract["full_trial_artifacts"])
    if variant["algorithm"] != "sparrow":
        expected_names.update(contract["paper_trial_additional_artifacts"])
    require(set(row["artifacts"]) == expected_names, f"{trial_id}: incomplete artifact set")
    paths = {key: audit.hashed(reference, base=directory)
             for key, reference in row["artifacts"].items()}
    expected_directory = directory / "runs" / trial_id
    stem = expected_directory / f"final_{item['name']}"
    expected_paths = {"solution": str(stem.with_suffix(".json")),
                      "metrics": str(stem.with_suffix(".metrics.json")),
                      "svg": str(stem.with_suffix(".svg")),
                      "validation": str(expected_directory / "validation.json")}
    if variant["algorithm"] != "sparrow":
        expected_paths["paper"] = str(stem.with_suffix(".paper.json"))
    for key, path in paths.items():
        require(path == audit.path(expected_paths[key]), f"{trial_id}: wrong {key} path")
    require(directory / row["solution"] == Path(expected_paths["solution"])
            and row["solution_sha256"] == digest(paths["solution"]), f"{trial_id}: solution hash differs")
    source = audit.read(item["path"])
    exported = audit.read(expected_paths["solution"])
    instance = exported.get("instance", exported)
    require(instance_identity(instance) == instance_identity(source), f"{trial_id}: output input differs")
    solution = exported["solution"]
    placed = solution["layout"]["placed_items"]
    require(Counter(piece["item_id"] for piece in placed) ==
            Counter({piece["id"]: piece["demand"] for piece in source["items"]}),
            f"{trial_id}: wrong IDs or demands")
    metrics = audit.read(expected_paths["metrics"])
    verify_configuration(metrics, row, protocol, variant, seed, contract)
    validation = audit.read(expected_paths["validation"])
    require(validation["valid"] is True and validation["errors"] == [],
            f"{trial_id}: independent validation failed")
    require(validation["relative_tolerance"] == protocol["validation_relative_tolerance"]
            and validation["absolute_area_tolerance"] == 0.0, f"{trial_id}: validation tolerance changed")
    require(validation["items"] == item["pieces"] and validation["width"] == item["strip_height"],
            f"{trial_id}: validation covers a different input")
    require(validation["input_matches_expected"] is True
            and validation["expected_input_sha256"] == item["sha256"]
            and validation["output_sha256"] == digest(paths["solution"]),
            f"{trial_id}: independent validation is not bound to the expected input and output")
    require(re.fullmatch(r"[0-9a-f]{64}", validation["physical_input_sha256"]) is not None,
            f"{trial_id}: physical input identity is missing")
    if variant["algorithm"] != "sparrow":
        require(validation["paper_matches_external"] is True
                and validation["paper_sha256"] == digest(paths["paper"]),
                f"{trial_id}: internal paper result is not bound to the validated external result")
    else:
        require(validation["paper_matches_external"] is False and validation["paper_sha256"] is None,
                f"{trial_id}: unexpected paper validation for Sparrow")
    require("Shapely" in validation["validator"] and "GEOS" in validation["validator"],
            f"{trial_id}: independent validator identity missing")
    for key in ("length", "density", "maximum_overlap_area", "maximum_outside_area"):
        close(row[key], validation[key], f"{trial_id}: retained {key}")
    # The JSON serializer emits a short f32-roundtripping decimal. The
    # independent validator reports the exact reconstructed f32 value in f64.
    close(f32(solution["strip_width"]), validation["length"], f"{trial_id}: saved f32 length")
    close(metrics["length"], validation["length"], f"{trial_id}: f32/f64 length", relative=2e-6)
    close(validation["density"], validation["vector_area"] / (validation["width"] * validation["length"]),
          f"{trial_id}: independently computed density")
    close(row["original_unit_length"], row["length"] / item["scale"], f"{trial_id}: original units")
    require(solution["run_time_sec"] == math.floor(metrics["elapsed_seconds"]),
            f"{trial_id}: integer runtime does not match facade timing")
    for key in ("preparation_seconds", "search_seconds", "construction_seconds", "optimization_seconds"):
        require(finite(metrics[key]) and metrics[key] >= 0, f"{trial_id}: invalid {key}")
        close(row[key], metrics[key], f"{trial_id}: {key}")
    close(row["solver_elapsed_seconds"], metrics["elapsed_seconds"], f"{trial_id}: total solver time")
    close(metrics["search_seconds"], metrics["construction_seconds"] + metrics["optimization_seconds"],
          f"{trial_id}: search time split")
    require(finite(row["wall_seconds"]) and row["wall_seconds"] >= metrics["elapsed_seconds"],
            f"{trial_id}: process time shorter than solver time")
    require(finite(row["validation_seconds"]) and row["validation_seconds"] >= 0,
            f"{trial_id}: independent validation time missing")
    close(row["optimization_overrun_seconds"], max(0.0, metrics["optimization_seconds"] - protocol["search_seconds"]),
          f"{trial_id}: optimization overrun")
    require(row["raster_validation"] == validation["raster"], f"{trial_id}: raster report differs")
    if variant["algorithm"] == "gcdh":
        raster = validation["raster"]
        require(isinstance(raster, dict) and raster["valid"] is True
                and raster["overlapping_cells"] == raster["outside_cells"] == 0
                and raster["resolution"] == protocol["resolution"], f"{trial_id}: missing valid raster check")
    if variant["algorithm"] != "sparrow":
        paper = audit.read(expected_paths["paper"])
        require(paper["schema_version"] == 1 and paper["solution"]["method"] == variant["algorithm"],
                f"{trial_id}: paper method differs")
        require(len(paper["instance"]["pieces"]) == len(paper["solution"]["positions"]) == item["pieces"],
                f"{trial_id}: incomplete full precision output")
        close(paper["solution"]["length"], metrics["length"], f"{trial_id}: full precision length")
    command = row["command"]
    expected_arguments = ["-i", item["path"], "--algorithm", variant["algorithm"], "-s", str(seed),
                          "--workers", str(protocol["workers"]), "-t", str(protocol["search_seconds"]),
                          "--output-dir", str(expected_directory)]
    if variant["algorithm"] != "sparrow":
        for key in ("max_outer", "max_gls", "max_sweeps", "max_axis_passes"):
            expected_arguments += ["--" + key.replace("_", "-"), str(protocol[key])]
    if variant["algorithm"] == "gcdh":
        expected_arguments += ["--candidate-mode", variant["candidate_mode"], "--resolution", str(protocol["resolution"])]
    require(command[1:] == expected_arguments, f"{trial_id}: actual arguments differ from protocol")
    binary = audit.file(command[0])
    environment = audit.read(directory / "environment.json")
    require(digest(binary) == environment["binary_sha256"], f"{trial_id}: measured binary changed")
    return {"artifacts": len(paths), "validation_valid": True}


def verify_trials(audit, policy, protocol):
    contract = policy["audit_contract"]
    records = audit.read(Path(contract["benchmark_directory"]) / "trials.json")
    expected = []
    for seed_index, seed in enumerate(protocol["seeds"]):
        variants = protocol["variants"][seed_index % len(protocol["variants"]):] + protocol["variants"][:seed_index % len(protocol["variants"])]
        for item in protocol["inputs"]:
            expected.extend((f"{item['name']}-{variant['name']}-seed{seed}", item, variant, seed)
                            for variant in variants)
    require(len(records) == len(expected) == 45, "Missing or additional comparison trials")
    require([row["trial_id"] for row in records] == [entry[0] for entry in expected],
            "Trial IDs, execution order or uniqueness differs from protocol")
    for row, (trial_id, item, variant, seed) in zip(records, expected, strict=True):
        require(row["seed"] == seed, f"{trial_id}: wrong seed")
        audit.stage("trial:" + trial_id,
                    lambda row=row, item=item, variant=variant:
                    verify_trial(audit, row, item, variant, protocol, contract))
    return records


def verify_aggregates(audit, policy, records):
    directory = Path(policy["audit_contract"]["benchmark_directory"])
    actual = audit.read(directory / "summary.json")
    groups = defaultdict(list)
    for row in records:
        groups[(row["instance"], row["variant"])].append(row)
    require(len(actual) == len(groups) == 15, "Summary group count differs")
    require(len({(row["instance"], row["variant"]) for row in actual}) == len(actual),
            "Summary has duplicate groups")
    expected_rows = {}
    for group in actual:
        key = (group["instance"], group["variant"])
        runs = groups[key]
        valid = [row for row in runs if row["status"] == "ok"]
        require(group["attempted"] == len(runs) == 3 and group["valid"] == len(valid)
                and group["failed"] == len(runs) - len(valid), f"{key}: wrong summary denominator")
        for field in STATISTIC_FIELDS:
            expected = statistics([row[field] for row in valid])
            if expected is None:
                require(group[field] is None, f"{key}: missing values were invented")
            else:
                require(set(group[field]) == set(expected), f"{key}: incomplete statistics for {field}")
                for name, value in expected.items():
                    close(group[field][name], value, f"{key}: {field}.{name}")
        require(len(valid) == 3, f"{key}: unsuccessful trials remain")
        expected_rows[key] = [
            key[0], key[1], "3 / 3", f"{group['length']['mean']:.4f}",
            f"{group['density']['mean'] * 100:.2f}%",
            *(f"{group[field]['mean']:.4f}" for field in
              ("preparation_seconds", "construction_seconds", "optimization_seconds", "wall_seconds")),
        ]
    result_rows = []
    for line in audit.file(directory / "results.md").read_text().splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if len(cells) >= 2 and (cells[0], cells[1]) in expected_rows:
            result_rows.append(cells)
    require(len(result_rows) == 15, "Results table is missing a group or duplicates a group")
    for cells in result_rows:
        require(cells == expected_rows[(cells[0], cells[1])], f"Results table differs from raw data: {cells[:2]}")
    return {"groups": 15, "raw_trials": len(records), "statistics": "independently recomputed"}


def verify_terminal_layout(output, fixture):
    """Recheck the retained four-diamond fixture analytically, without GEOS."""
    instance = output.get("instance", output)
    require(instance_identity(instance) == instance_identity(fixture), "Terminal embedded input changed")
    solution = output["solution"]
    length, height = solution["strip_width"], instance["strip_height"]
    require(finite(length) and length > 0, "Invalid terminal strip length")
    placed = solution["layout"]["placed_items"]
    require(len(placed) == 4 and all(piece["item_id"] == 17 for piece in placed),
            "Terminal output lost IDs or physical pieces")
    tolerance = 1e-5
    centers = []
    for piece in placed:
        pose = piece["transformation"]
        angle = pose["rotation"]
        require(finite(angle) and all(finite(value) for value in pose["translation"]),
                "Nonfinite terminal placement")
        require(not pose.get("reflected", False)
                and min(angle % 180, 180 - angle % 180) <= 1e-4,
                "Unauthorized terminal orientation")
        sine, cosine = math.sin(math.radians(angle)), math.cos(math.radians(angle))
        x, y = cosine - sine + pose["translation"][0], sine + cosine + pose["translation"][1]
        require(1 - tolerance <= x <= length - 1 + tolerance
                and 1 - tolerance <= y <= height - 1 + tolerance,
                "Retained terminal diamond protrudes outside the strip")
        centers.append((x, y))
    for index, first in enumerate(centers):
        for second in centers[index + 1:]:
            require(abs(first[0] - second[0]) + abs(first[1] - second[1]) >= 2 - tolerance,
                    "Retained terminal diamonds overlap")


def verify_terminal(audit, policy):
    plan = audit.read(policy["audit_contract"]["terminal_plan"])
    audit.hashed(plan["script"])
    report = audit.read(plan["report_path"])
    receipt = verify_recorded_receipt(audit, plan["receipt_path"], "terminal-interaction")
    require(any(item["sha256"] == digest(audit.file(plan["report_path"])) for item in receipt["evidence"]),
            "Terminal report is not retained by its execution receipt")
    cases = report["cases"]
    require(len(cases) == policy["audit_contract"]["expected_terminal_cases"] == 9,
            "Terminal case count differs")
    require([case["name"] for case in cases] == [case["id"] for case in plan["cases"]],
            "Terminal case IDs or order differs")
    directory = Path(plan["output_directory"])
    fixture = audit.file(directory / "input.json")
    require(digest(fixture) == report["fixture_sha256"], "Terminal fixture changed")
    fixture_data = audit.read(directory / "input.json")
    require(fixture_data["strip_height"] == plan["fixture"]["strip_height"],
            "Terminal fixture differs from the common-height plan")
    for case, expected in zip(cases, plan["cases"], strict=True):
        require(case["status"] == "passed" and case["exit_code"] == 0
                and case["terminal_restored"] is True and case["alternate_screen_restored"] is True,
                f"Terminal case failed: {case['name']}")
        audit.file(directory / (case["name"] + ".terminal.log"))
        if expected["action"] == "cancel_before_start":
            require(not audit.path(directory / case["name"]).exists(), "Cancelled selection produced solver output")
            continue
        require(case["algorithm"] == expected["algorithm"]
                and case["candidate_mode"] == expected["candidate_mode"]
                and case["analytic_geometry_valid"] is True and case["placed_count"] == 4,
                f"Terminal saved result differs: {case['name']}")
        stem = directory / case["name"] / ("final_" + plan["fixture"]["name"])
        metrics = audit.read(stem.with_suffix(".metrics.json"))
        require(metrics["algorithm"] == expected["algorithm"]
                and metrics["candidate_mode"] == expected["candidate_mode"],
                f"Terminal selected solver did not reach metrics: {case['name']}")
        output = audit.read(stem.with_suffix(".json"))
        verify_terminal_layout(output, fixture_data)
        close(case["length"], output["solution"]["strip_width"], "Terminal saved length")
        audit.file(stem.with_suffix(".svg"))
        if expected["algorithm"] != "sparrow":
            audit.file(stem.with_suffix(".paper.json"))
    return {"cases": 9, "saved_layouts": 8, "prior_failure_retained": audit.file(plan["prior_failure"]["receipt_path"]).name}


def heading_slug(text):
    return "".join(character for character in text.lower()
                   if character in "-_ " or unicodedata.category(character)[0] in "LN").replace(" ", "-")


def verify_documentation(audit, policy):
    links = 0
    required_paths = set(policy["audit_contract"]["documentation_paths"])
    required_paths.update(str(path.relative_to(audit.root))
                          for path in (audit.root / "docs").rglob("*.md"))
    for relative in sorted(required_paths):
        source = audit.file(relative)
        contents = source.read_text()
        require(contents.count(chr(96) * 3) % 2 == 0 and contents.count("$$") % 2 == 0,
                f"Unclosed documentation block: {relative}")
        for target in re.findall(r"\]\(([^)]+)\)", contents):
            url = urlsplit(target)
            if url.scheme or url.netloc:
                continue
            destination = (source.parent / unquote(url.path)).resolve() if url.path else source
            require(destination.is_relative_to(audit.root) and destination.exists(),
                    f"Broken local link in {relative}: {target}")
            if url.fragment and destination.suffix == ".md":
                headings = re.findall(r"^#{1,6}\s+(.+)$", destination.read_text(), re.MULTILINE)
                require(unquote(url.fragment) in {heading_slug(heading) for heading in headings},
                        f"Broken section link in {relative}: {target}")
            links += 1
    return {"local_links": links}


def verify_goldens(audit):
    fixture = audit.read("tests/fixtures/native_goldens.json")
    for relative, expected in fixture["source_sha256"].items():
        audit.hashed({"path": "tests/reference/" + relative, "sha256": expected})
    require(fixture["tolerance"] == {"continuous_absolute": 1e-8, "raster_integer": 0,
                                     "weighted_score_absolute": 1e-10}, "Golden tolerances changed")
    counts = [sum(len(case["queries"]) for case in fixture["continuous_geometry"]),
              len(fixture["continuous_lines"]),
              sum(len(case["queries"]) for case in fixture["raster_geometry"]),
              len(fixture["raster_lines"])]
    require(counts == [20, 6, 269, 24], "Original C++ golden coverage changed")
    return {"continuous_points": counts[0], "continuous_lines": counts[1],
            "raster_points": counts[2], "raster_lines": counts[3]}


def verify_retained_checks(audit, policy):
    retained = audit.read(policy["audit_contract"]["retained_checks"])
    require(retained["schema"] == "paper-retained-checks/1", "Wrong retained-check evidence schema")
    require(retained["not_a_recorded_check_receipt"] is True, "Manual evidence mislabeled as process receipt")
    required = {"workspace-tests", "terminal-unit-tests", "workspace-clippy", "changed-source-format",
                "original-cpp-regeneration", "boundary-regression-audit", "independent-validator-contract",
                "comparison-runner-contract", "comparison-fault-injection"}
    require({check["id"] for check in retained["checks"]} == required
            and len(retained["checks"]) == len(required), "Retained quality-check coverage differs")
    for check in retained["checks"]:
        audit.hashed(check["sanitized_log"], allow_empty=True)
        require(check["exit_code"] == 0 and check["exit_code_source"] == "parent_confirmed_visible_tool_history",
                f"Unverified retained exit code: {check['id']}")
    golden = retained["golden_section_comparison"]
    require(golden["all_equal"] is True, "Historical C++ regeneration did not match")
    tracked = audit.read(audit.hashed(golden["tracked_fixture"]).relative_to(audit.root))
    regenerated = audit.read(audit.hashed(golden["regenerated"]).relative_to(audit.root))
    require(golden["sections"] == ["source_sha256", "continuous_geometry", "continuous_lines", "raster_geometry", "raster_lines"],
            "Historical golden comparison omitted a numeric section")
    require(all(tracked[key] == regenerated[key] for key in golden["sections"]),
            "Regenerated C++ values differ from the tracked golden fixture")
    return {"historical_checks": len(retained["checks"]), "method": "log review; no tests rerun by this audit"}


def self_test():
    """Small negative cases exercise the auditor, never the packing outcomes."""
    cases = 0
    expected = statistics([1.0, 2.0, 3.0])
    require(expected == {"mean": 2.0, "median": 2.0, "minimum": 1.0, "maximum": 3.0, "sample_stddev": 1.0},
            "Independent statistics self-test failed")
    cases += 1
    for invalid in (float("nan"), float("inf"), True):
        try:
            close(invalid, 1, "invalid numeric")
        except AuditError:
            cases += 1
        else:
            raise AuditError("Invalid numeric value was accepted")
    sample = {"name": "example", "strip_height": 40, "items": [
        {"id": 7, "demand": 2, "orientation": {"rotation": {"mode": "discrete", "angles": [0]}},
         "shape": {"type": "simple_polygon", "data": [[0, 0], [0.1, 0], [0, 0.1]]}}]}
    copied = json.loads(json.dumps(sample))
    copied["items"][0]["shape"]["data"][1][0] = f32(0.1)
    require(instance_identity(sample) == instance_identity(copied), "f32 normalization self-test failed")
    copied["items"][0]["demand"] = 1
    require(instance_identity(sample) != instance_identity(copied), "Demand mutation was missed")
    cases += 2
    require(heading_slug("元C++から生成した期待値") == "元cから生成した期待値", "Heading anchor self-test failed")
    cases += 1
    close(f32(34.649445), 34.649444580078125, "Short decimal f32 round trip")
    cases += 1
    with tempfile.TemporaryDirectory(prefix="paper-delivery-audit-") as directory:
        audit = Audit(Path(directory))
        original = Path(directory) / "evidence.json"
        original.write_text('{"value": 1}\n')
        reference = {"path": "evidence.json", "sha256": digest(original)}
        audit.hashed(reference)
        original.write_text('{"value": 2}\n')
        for operation in (lambda: audit.hashed(reference), lambda: audit.path("../escape")):
            try:
                operation()
            except AuditError:
                cases += 1
            else:
                raise AuditError("Evidence mutation or repository escape was accepted")
    protocol = {"workers": 1, "resolution": 2, "search_seconds": 2,
                "max_outer": 100000, "max_gls": 40, "max_sweeps": 12, "max_axis_passes": 64}
    defaults = {"max_stagnation": 200, "r_dec": 0.02, "r_inc": 0.005, "fast_local_search": True}
    configuration = dict(defaults, **{key: protocol[key] for key in
                                    ("resolution", "max_outer", "max_gls", "max_sweeps", "max_axis_passes")},
                         seed=0, candidate_mode="exact", time_limit={"secs": 2, "nanos": 0})
    metrics = {"algorithm": "gcdh", "seed": 0, "workers": 1, "resolution": 2,
               "candidate_mode": "exact", "configuration": configuration}
    row = {"trial_id": "fixture", "effective_configuration": configuration.copy()}
    verify_configuration(metrics, row, protocol, {"algorithm": "gcdh", "candidate_mode": "exact"},
                         0, {"paper_defaults": defaults})
    configuration["max_stagnation"] = 1
    row["effective_configuration"]["max_stagnation"] = 1
    try:
        verify_configuration(metrics, row, protocol, {"algorithm": "gcdh", "candidate_mode": "exact"},
                             0, {"paper_defaults": defaults})
    except AuditError:
        cases += 1
    else:
        raise AuditError("A matching pair of changed configurations bypassed the fixed protocol")
    print(json.dumps({"self_test": "passed", "cases": cases, "scope": "auditor helpers only"}))
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--policy", type=Path, default=Path("docs/verification/completion-policy.json"))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--self-test", action="store_true")
    arguments = parser.parse_args()
    if arguments.self_test:
        return self_test()
    if arguments.output is None:
        parser.error("--output is required for a retained delivery audit")
    audit = Audit(arguments.root)
    output = audit.path(arguments.output)
    require(not output.exists(), "Audit output already exists; use a new evidence filename")
    policy = audit.read(arguments.policy)
    audit.stage("fixed-policy", lambda: verify_policy(audit, policy))
    audit.stage("required-artifacts", lambda: verify_inventory(audit, policy))
    audit.stage("original-goldens", lambda: verify_goldens(audit))
    audit.stage("retained-quality-checks", lambda: verify_retained_checks(audit, policy))
    protocol = audit.stage("benchmark-protocol", lambda: verify_protocol(audit, policy))
    if protocol is not None:
        audit.stage("release-build-evidence", lambda: verify_build(audit, policy, protocol))
        records = audit.stage("complete-trial-set", lambda: verify_trials(audit, policy, protocol))
        if records is not None:
            audit.stage("independent-reaggregation", lambda: verify_aggregates(audit, policy, records))
    audit.stage("terminal-interaction", lambda: verify_terminal(audit, policy))
    audit.stage("documentation-links", lambda: verify_documentation(audit, policy))
    failures = [section for section in audit.sections if not section["passed"]]
    report = {
        "schema": "paper-delivery-audit/1", "evaluated_at_utc": datetime.now(timezone.utc).isoformat(),
        "all_pass": not failures, "policy_sha256": digest(audit.file(arguments.policy)),
        "sections": audit.sections, "verified_files": list(audit.files.values()),
        "limits": [
            "This audit verifies retained evidence and arithmetic; it does not rerun geometry or optimization.",
            "Human instruction provenance, scientific claims, final DoD acceptance and publication remain lead responsibilities.",
            "Successful audit is necessary evidence, not a completion declaration; run the separately pinned completion guard.",
        ],
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x") as handle:
        json.dump(report, handle, ensure_ascii=False, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps({"all_pass": not failures, "failed_sections": failures,
                      "verified_files": len(audit.files), "report": str(arguments.output)}, ensure_ascii=False))
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
