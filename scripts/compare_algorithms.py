# /// script
# requires-python = ">=3.12"
# dependencies = ["shapely==2.1.2", "numpy>=2,<3"]
# ///
"""Run a frozen comparison protocol and independently validate every result.

Fresh solver processes run serially. The manifest identifies every input,
algorithm/mode, seed, budget and failure. Compilation is outside all timings.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import statistics
import subprocess
import time

from validate_packing import validate_output

ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate_protocol(protocol: dict):
    ids = [f"{item['name']}-{variant['name']}-seed{seed}"
           for seed in protocol["seeds"] for item in protocol["inputs"] for variant in protocol["variants"]]
    if not ids or len(ids) != protocol["expected_trials"] or len(set(ids)) != len(ids):
        raise ValueError("Protocol trial count or uniqueness does not match expected_trials")
    if protocol["workers"] != 1:
        raise ValueError("This comparison requires one worker for every algorithm")
    if not math.isfinite(protocol["validation_relative_tolerance"]) or protocol["validation_relative_tolerance"] < 0:
        raise ValueError("Invalid validation tolerance")
    for variant in protocol["variants"]:
        if variant["algorithm"] not in ("sparrow", "fits", "gcdh"):
            raise ValueError("Unknown comparison algorithm")
        if variant["algorithm"] == "gcdh" and variant.get("candidate_mode") not in ("paper", "exact", "full"):
            raise ValueError("Invalid GCDH candidate mode")
    return set(ids)


def verify_metrics(metrics: dict, protocol: dict, variant: dict, seed: int):
    expected = {"algorithm": variant["algorithm"], "seed": seed, "workers": protocol["workers"],
                "candidate_mode": variant.get("candidate_mode"),
                "resolution": protocol["resolution"] if variant["algorithm"] == "gcdh" else None}
    for key, value in expected.items():
        if metrics.get(key) != value:
            raise ValueError(f"Effective {key} differs from protocol: {metrics.get(key)} != {value}")
    config = metrics["configuration"]
    if variant["algorithm"] == "sparrow":
        budget = config["exploration_seconds"] + config["compression_seconds"]
        if not math.isclose(budget, protocol["search_seconds"], rel_tol=1e-6, abs_tol=1e-8):
            raise ValueError("Sparrow effective optimization budget differs from protocol")
        if config["exploration_workers"] != protocol["workers"] or config["compression_workers"] != protocol["workers"]:
            raise ValueError("Sparrow effective phase worker count differs from protocol")
    else:
        for key in ("max_outer", "max_gls", "max_sweeps", "max_axis_passes"):
            if config[key] != protocol[key]:
                raise ValueError(f"Effective {key} differs from protocol")
        if config["seed"] != seed or config["time_limit"] != {"secs": protocol["search_seconds"], "nanos": 0}:
            raise ValueError("Paper effective seed or time limit differs from protocol")
        if variant["algorithm"] == "gcdh":
            if config["candidate_mode"] != variant["candidate_mode"] or config["resolution"] != protocol["resolution"]:
                raise ValueError("Effective GCDH nested configuration differs from protocol")
    for key in ("preparation_seconds", "search_seconds", "construction_seconds", "optimization_seconds", "elapsed_seconds"):
        if not math.isfinite(metrics[key]) or metrics[key] < 0:
            raise ValueError(f"Invalid measured time: {key}")


def summarize(records: list[dict], output: Path):
    groups = defaultdict(list)
    for record in records:
        groups[(record["instance"], record["variant"])].append(record)
    summary = []
    for (instance, variant), runs in sorted(groups.items()):
        valid = [row for row in runs if row["status"] == "ok"]
        group = {"instance": instance, "variant": variant, "attempted": len(runs),
                 "valid": len(valid), "failed": len(runs) - len(valid)}
        for key in ("length", "original_unit_length", "density", "wall_seconds", "preparation_seconds", "search_seconds",
                    "construction_seconds", "optimization_seconds", "solver_elapsed_seconds"):
            values = [row[key] for row in valid]
            group[key] = {"mean": statistics.mean(values), "median": statistics.median(values),
                          "minimum": min(values), "maximum": max(values),
                          "sample_stddev": statistics.stdev(values) if len(values) > 1 else 0.0} if values else None
        summary.append(group)
    output.joinpath("summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    lines = ["# 比較実験の実測結果", "", "実行条件は [測定条件](protocol.md)、全試行は [原票](trials.json) に保存しています。",
             "充填率は全方式で元の入力多角形面積を使って独立に再計算しました。値は有効試行の平均です。",
             "帯長は固定帯幅40への正規化単位です。元の単位での帯長も原票と集計JSONに保存しています。",
             "無効・失敗試行は原票と有効数の分母に保持し、有効試行のみの統計と区別します。", "",
             "| 入力 | 方式 / 候補モード | 有効 / 全試行 | 帯長 | 充填率 | 準備秒 | 構築秒 | 最適化秒 | プロセス全体秒 |",
             "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for row in summary:
        values = [f"{row[key]['mean']:.4f}" if row[key] else "—" for key in
                  ("length", "preparation_seconds", "construction_seconds", "optimization_seconds", "wall_seconds")]
        density = f"{100 * row['density']['mean']:.2f}%" if row["density"] else "—"
        lines.append(f"| {row['instance']} | {row['variant']} | {row['valid']} / {row['attempted']} | "
                     f"{values[0]} | {density} | {values[1]} | {values[2]} | {values[3]} | {values[4]} |")
    lines.extend(["", "## 読み方", "",
        "- 探索時間上限は初期配置の構築後から適用します。全体時間にはプロセス起動、入力、前処理、初期構築、探索、内部検証、保存を含みます。独立したPython検証は全体時間の外側です。",
        "- 形状ごとの前処理と初期構築の負担が異なります。探索時間だけで処理全体の速さを判断しません。",
        "- GCDHは画素化した制約を解きます。入力多角形の充填率と画素面積の充填率は同じ量ではありません。画素の値は各 `.paper.json` に別途保存しています。",
        "- 同じseedでも方式間で乱数列は同一ではありません。時間制限付きの実行は、同じseedだけで配置の完全一致を保証しません。",
        "- この入力群・計算環境・短時間予算の測定です。原論文の全ベンチマーク条件の再現や、全入力への一般的な優劣は主張しません。", ""])
    failures = [row for row in records if row["status"] != "ok"]
    if failures:
        lines.extend(["## 不成功の試行", ""])
        for row in failures:
            lines.append(f"- {row['trial_id']}: {row['status']} — {row.get('error', '')}")
        lines.append("")
    output.joinpath("results.md").write_text("\n".join(lines))
    return summary


def run(binary: Path, protocol_path: Path, output: Path):
    protocol = json.loads(protocol_path.read_text())
    expected_ids = validate_protocol(protocol)
    output.mkdir(parents=True, exist_ok=True)
    if (output / "trials.json").exists():
        raise ValueError("This output already has trials.json; choose a new directory to retain prior evidence")
    for item in protocol["inputs"]:
        if sha256(ROOT / item["path"]) != item["sha256"]:
            raise ValueError(f"Input hash changed: {item['path']}")
    environment = {
        "platform": platform.platform(), "architecture": platform.machine(),
        "logical_cpus": os.cpu_count(), "binary_sha256": sha256(binary),
        "protocol_sha256": sha256(protocol_path),
        "source_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "source_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
        "python": platform.python_version(), "execution": "serial fresh processes; no simultaneous solver trials",
        "build_configuration": protocol.get("build"),
    }
    build_path = protocol_path.parent / "build.json"
    if build_path.exists():
        build = json.loads(build_path.read_text())
        if build["binary_sha256"] != environment["binary_sha256"]:
            raise ValueError("Measured executable differs from recorded release build")
        environment["build_info_sha256"] = sha256(build_path)
        environment["build_receipt"] = build["receipt"]["path"]
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        environment["cpu_model"] = next((line.split(":", 1)[1].strip() for line in cpuinfo.read_text().splitlines()
                                          if line.startswith("model name")), "unknown")
    output.joinpath("environment.json").write_text(json.dumps(environment, indent=2) + "\n")
    records = []
    variants = protocol["variants"]
    for seed_index, seed in enumerate(protocol["seeds"]):
        ordered = variants[seed_index % len(variants):] + variants[:seed_index % len(variants)]
        for item in protocol["inputs"]:
            for variant in ordered:
                trial_id = f"{item['name']}-{variant['name']}-seed{seed}"
                directory = output / "runs" / trial_id
                directory.mkdir(parents=True)
                command = [str(binary), "-i", item["path"], "--algorithm", variant["algorithm"],
                           "-s", str(seed), "--workers", str(protocol["workers"]), "-t", str(protocol["search_seconds"]),
                           "--output-dir", str(directory)]
                if variant["algorithm"] != "sparrow":
                    command += ["--max-outer", str(protocol["max_outer"]),
                                "--max-gls", str(protocol["max_gls"]),
                                "--max-sweeps", str(protocol["max_sweeps"]),
                                "--max-axis-passes", str(protocol["max_axis_passes"])]
                if variant["algorithm"] == "gcdh":
                    command += ["--candidate-mode", variant["candidate_mode"],
                                "--resolution", str(protocol["resolution"])]
                recorded_command = command.copy()
                recorded_command[0] = str(binary.relative_to(ROOT)) if binary.is_relative_to(ROOT) else binary.name
                recorded_command[recorded_command.index("--output-dir") + 1] = (
                    str(directory.relative_to(ROOT)) if directory.is_relative_to(ROOT) else directory.name)
                record = {"trial_id": trial_id, "instance": item["name"], "variant": variant["name"],
                          "algorithm": variant["algorithm"], "seed": seed, "status": "failed",
                          "command": recorded_command}
                started = time.perf_counter()
                try:
                    process = subprocess.run(command, cwd=ROOT, text=True, stdout=subprocess.PIPE,
                                             stderr=subprocess.STDOUT, timeout=protocol["process_timeout_seconds"])
                    record["wall_seconds"] = time.perf_counter() - started
                    record["exit_code"] = process.returncode
                    # Successful verbose optimizer logs are not needed to reconstruct
                    # metrics; failures retain their final diagnostic lines in the raw row.
                    if process.returncode:
                        raise RuntimeError(process.stdout[-4000:])
                    solution_path = directory / f"final_{item['name']}.json"
                    metrics_path = directory / f"final_{item['name']}.metrics.json"
                    metrics = json.loads(metrics_path.read_text())
                    verify_metrics(metrics, protocol, variant, seed)
                    if variant["algorithm"] in ("fits", "gcdh"):
                        paper = json.loads(solution_path.with_suffix(".paper.json").read_text())
                        if paper["solution"]["method"] != variant["algorithm"]:
                            raise ValueError("Paper output method differs from selected algorithm")
                        if variant["algorithm"] == "gcdh":
                            diagnostics = paper["solution"]["diagnostics"]
                            if (diagnostics["candidate_mode"] != variant["candidate_mode"] or
                                diagnostics["resolution"] != protocol["resolution"]):
                                raise ValueError("GCDH paper diagnostics differ from the frozen mode or resolution")
                    validation_started = time.perf_counter()
                    validation = validate_output(solution_path, protocol["validation_relative_tolerance"],
                                                 expected_input=ROOT / item["path"])
                    record["validation_seconds"] = time.perf_counter() - validation_started
                    directory.joinpath("validation.json").write_text(json.dumps(validation, indent=2) + "\n")
                    if variant["algorithm"] == "gcdh" and validation["raster"] is None:
                        raise ValueError("GCDH independent raster validation is missing")
                    if variant["algorithm"] == "gcdh" and validation["raster"]["resolution"] != protocol["resolution"]:
                        raise ValueError("Validated raster resolution differs from protocol")
                    record.update({key: metrics[key] for key in ("preparation_seconds", "search_seconds",
                                   "construction_seconds", "optimization_seconds")})
                    record.update({"length": validation["length"], "density": validation["density"],
                                   "original_unit_length": validation["length"] / item.get("scale", 1.0),
                                   "solver_elapsed_seconds": metrics["elapsed_seconds"],
                                   "effective_configuration": metrics["configuration"],
                                   "optimization_overrun_seconds": max(0.0, metrics["optimization_seconds"] - protocol["search_seconds"]),
                                   "maximum_overlap_area": validation["maximum_overlap_area"],
                                   "maximum_outside_area": validation["maximum_outside_area"],
                                   "validation_valid": validation["valid"], "raster_validation": validation["raster"],
                                   "solution_sha256": sha256(solution_path),
                                   "solution": str(solution_path.relative_to(output))})
                    record["status"] = "ok" if validation["valid"] else "invalid"
                    if not validation["valid"]:
                        record["error"] = "; ".join(validation["errors"])
                except subprocess.TimeoutExpired:
                    record.update({"status": "timeout", "wall_seconds": time.perf_counter() - started,
                                   "error": "Process exceeded the explicit wall-clock timeout"})
                except Exception as error:
                    # A failed independent geometry library call is a retained
                    # failed trial. KeyboardInterrupt/SystemExit still propagate.
                    record["error"] = str(error).replace(str(ROOT), ".")
                artifact_names = {"solution": f"final_{item['name']}.json",
                                  "metrics": f"final_{item['name']}.metrics.json",
                                  "paper": f"final_{item['name']}.paper.json",
                                  "svg": f"final_{item['name']}.svg", "validation": "validation.json"}
                record["artifacts"] = {
                    name: {"path": str((directory / filename).relative_to(output)),
                           "sha256": sha256(directory / filename)}
                    for name, filename in artifact_names.items() if (directory / filename).is_file()
                }
                records.append(record)
                output.joinpath("trials.json").write_text(json.dumps(records, ensure_ascii=False, indent=2) + "\n")
                print(json.dumps({key: record.get(key) for key in ("trial_id", "status", "length", "density", "wall_seconds")}), flush=True)
    if {row["trial_id"] for row in records} != expected_ids:
        raise ValueError("Completed trial set differs from the frozen protocol")
    summarize(records, output)
    return 0 if all(row["status"] == "ok" for row in records) else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "target/release/sparrow")
    parser.add_argument("--protocol", type=Path, default=ROOT / "docs/benchmarks/protocol.json")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summarize-only", action="store_true")
    args = parser.parse_args()
    output = args.output.resolve()
    if args.summarize_only:
        summarize(json.loads((output / "trials.json").read_text()), output)
    else:
        raise SystemExit(run(args.binary.resolve(), args.protocol.resolve(), output))


if __name__ == "__main__":
    main()
