#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Exercise the real terminal UI in a POSIX pseudo-terminal.

Build the TUI first, then run this script. Each case records raw terminal output,
exit status, restoration of terminal attributes, and the saved solver selection.
The fixture's diamond geometry has an independent analytic feasibility check.
No optional Python packages or browser automation are needed.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import select
import signal
import struct
import sys
import time
from datetime import datetime, timezone

if os.name == "posix":
    import fcntl
    import termios

ANSI = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]|\x1b\][^\x07]*(?:\x07|\x1b\\)")
DOWN = b"\x1b[B"
FIXTURE_NAME = "tui_diamonds"
FIXTURE = {
    "name": FIXTURE_NAME,
    "strip_height": 2.5,
    "items": [
        {
            "id": 17,
            "demand": 4,
            "orientation": {"rotation": {"mode": "discrete", "angles": [0, 180]}},
            "shape": {"type": "simple_polygon", "data": [[0, 1], [1, 0], [2, 1], [1, 2]]},
        }
    ],
}


class PtySession:
    """Own the child and both PTY ends until exit and terminal restoration checks."""

    def __init__(self, command: list[str], cwd: Path, timeout: float):
        self.timeout = timeout
        self.started = time.monotonic()
        self.raw = bytearray()
        self.exit_code: int | None = None
        self.master, self.slave = os.openpty()
        self.original_attributes = termios.tcgetattr(self.slave)
        fcntl.ioctl(self.slave, termios.TIOCSWINSZ, struct.pack("HHHH", 36, 140, 0, 0))
        self.pid = os.fork()
        if self.pid == 0:
            try:
                os.close(self.master)
                os.setsid()
                fcntl.ioctl(self.slave, termios.TIOCSCTTY, 0)
                for descriptor in (0, 1, 2):
                    os.dup2(self.slave, descriptor)
                if self.slave > 2:
                    os.close(self.slave)
                os.chdir(cwd)
                environment = os.environ.copy()
                environment["TERM"] = "xterm-256color"
                os.execve(command[0], command, environment)
            except BaseException as error:
                os.write(2, f"PTY child startup failed: {error}\n".encode())
                os._exit(127)

    @property
    def text(self) -> str:
        return ANSI.sub("", self.raw.decode("utf-8", errors="replace"))

    def contains_text(self, text: str) -> bool:
        # Ratatui may move the cursor over blank cells instead of printing spaces.
        return "".join(text.split()) in "".join(self.text.split())

    def poll(self, delay: float = 0.05) -> None:
        if select.select([self.master], [], [], delay)[0]:
            try:
                self.raw.extend(os.read(self.master, 65536))
            except OSError:
                pass
        if self.exit_code is None:
            pid, status = os.waitpid(self.pid, os.WNOHANG)
            if pid:
                self.exit_code = os.waitstatus_to_exitcode(status)

    def expect(self, predicate, description: str) -> None:
        deadline = time.monotonic() + self.timeout
        while True:
            self.poll()
            if predicate():
                return
            if self.exit_code is not None:
                raise RuntimeError(f"child exited {self.exit_code} before {description}: {self.text[-1200:]}")
            if time.monotonic() >= deadline:
                raise TimeoutError(f"timed out waiting for {description}: {self.text[-1200:]}")

    def send(self, keys: bytes) -> None:
        os.write(self.master, keys)

    def finish(self) -> dict:
        self.expect(lambda: self.exit_code is not None, "process exit")
        while select.select([self.master], [], [], 0)[0]:
            self.poll(0)
        return {
            "exit_code": self.exit_code,
            "terminal_restored": termios.tcgetattr(self.slave) == self.original_attributes,
            "alternate_screen_restored": b"\x1b[?1049l" in self.raw,
            "elapsed_seconds": time.monotonic() - self.started,
        }

    def close(self) -> None:
        # Failed cases still reap the child. Forced cleanup never makes a case pass.
        if self.exit_code is None:
            try:
                self.send(b"q")
                deadline = time.monotonic() + 2.0
                while self.exit_code is None and time.monotonic() < deadline:
                    self.poll()
                if self.exit_code is None:
                    os.killpg(self.pid, signal.SIGKILL)
                    _, status = os.waitpid(self.pid, 0)
                    self.exit_code = os.waitstatus_to_exitcode(status)
            except ProcessLookupError:
                pass
        os.close(self.master)
        os.close(self.slave)


def validate_saved_result(directory: Path, algorithm: str, mode: str | None) -> dict:
    stem = directory / f"final_{FIXTURE_NAME}"
    metrics = json.loads(stem.with_suffix(".metrics.json").read_text())
    output = json.loads(stem.with_suffix(".json").read_text())
    if metrics["algorithm"] != algorithm or metrics.get("candidate_mode") != mode:
        raise AssertionError(f"selection did not reach solver: {metrics}")
    if not stem.with_suffix(".svg").is_file():
        raise AssertionError("final SVG is missing")
    if algorithm != "sparrow" and not stem.with_suffix(".paper.json").is_file():
        raise AssertionError("full precision paper result is missing")
    placed = output["solution"]["layout"]["placed_items"]
    if len(placed) != 4 or any(item["item_id"] != 17 for item in placed):
        raise AssertionError("saved result lost item IDs or demand")
    length = output["solution"]["strip_width"]
    if not math.isfinite(length) or length <= 0:
        raise AssertionError("invalid strip length")
    centers = []
    tolerance = 1e-5  # Fixture coordinates are in fixed units with diamond radius 1.
    for item in placed:
        transform = item["transformation"]
        angle = transform["rotation"]
        if transform.get("reflected", False) or min(angle % 180, 180 - angle % 180) > 1e-4:
            raise AssertionError("saved placement uses an unauthorized orientation")
        radians = math.radians(angle)
        translation = transform["translation"]
        center = (math.cos(radians) - math.sin(radians) + translation[0],
                  math.sin(radians) + math.cos(radians) + translation[1])
        if not (1 - tolerance <= center[0] <= length - 1 + tolerance
                and 1 - tolerance <= center[1] <= FIXTURE["strip_height"] - 1 + tolerance):
            raise AssertionError(f"saved diamond lies outside the strip: {center}, length={length}")
        centers.append(center)
    for index, first in enumerate(centers):
        for second in centers[index + 1:]:
            if abs(first[0] - second[0]) + abs(first[1] - second[1]) < 2 - tolerance:
                raise AssertionError("saved diamonds have positive overlap")
    return {"algorithm": metrics["algorithm"], "candidate_mode": metrics.get("candidate_mode"),
            "length": length, "placed_count": len(placed), "analytic_geometry_valid": True}


def run_case(binary: Path, root: Path, output: Path, fixture: Path, case: dict, timeout: float) -> dict:
    directory = output / case["name"]
    command = [str(binary), "--input", str(fixture), "--output-dir", str(directory),
               "--workers", "1", "--rng-seed", "0", "--global-time", "60" if case.get("stop") else "0"]
    algorithm = case.get("algorithm", "sparrow")
    if case.get("select", True):
        command.append("--select")
    else:
        command += ["--algorithm", algorithm]
        if case.get("mode"):
            command += ["--candidate-mode", case["mode"]]
    if algorithm != "sparrow":
        command += ["--max-outer", "1000000" if case.get("stop") else "0",
                    "--max-gls", "2", "--max-sweeps", "2", "--max-axis-passes", "2"]
    result = {"name": case["name"], "command": command, "status": "failed"}
    session = PtySession(command, root, timeout)
    try:
        if case.get("select", True):
            session.expect(lambda: session.contains_text("algorithm selection"), "selection screen")
            if case.get("cancel_selection"):
                session.send(b"\x1b")
            else:
                keys = DOWN * {"sparrow": 0, "fits": 1, "gcdh": 2}[algorithm]
                if algorithm == "gcdh" and case.get("mode") != "paper":
                    keys += b"\t" + DOWN * {"exact": 1, "full": 2}[case["mode"]]
                session.send(keys + b"\r")
        if case.get("stop"):
            phase = "exploring" if algorithm == "sparrow" else "guided search"
            session.expect(lambda: session.contains_text(phase), "active optimizer progress")
            session.send(case["stop"])
        elif not case.get("cancel_selection"):
            final_svg = directory / f"final_{FIXTURE_NAME}.svg"
            session.expect(final_svg.is_file, "saved final solution")
            session.send(b"q")
        result.update(session.finish())
        if result["exit_code"] != 0 or not result["terminal_restored"] or not result["alternate_screen_restored"]:
            raise AssertionError("process exit or terminal restoration failed")
        if case.get("cancel_selection"):
            if directory.exists():
                raise AssertionError("selection cancellation unexpectedly created output")
        else:
            result.update(validate_saved_result(directory, algorithm, case.get("mode")))
        result["status"] = "passed"
    except (AssertionError, OSError, RuntimeError, TimeoutError, ValueError, KeyError) as error:
        result["error"] = str(error)
        result["exit_code"] = session.exit_code
    finally:
        (output / f"{case['name']}.terminal.log").write_bytes(session.raw)
        session.close()
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("target/debug/sparrow"))
    parser.add_argument("--output", type=Path, default=Path("output/tui-check"))
    parser.add_argument("--timeout", type=float, default=20.0, help="per-stage timeout in seconds")
    arguments = parser.parse_args()
    if os.name != "posix":
        parser.error("the PTY check requires a POSIX host")
    if not math.isfinite(arguments.timeout) or arguments.timeout <= 0:
        parser.error("--timeout must be finite and positive")
    root = Path(__file__).resolve().parents[1]
    binary = (root / arguments.binary).resolve()
    output = (root / arguments.output).resolve()
    if not binary.is_file():
        parser.error(f"TUI binary does not exist: {binary}")
    if output.exists() and any(output.iterdir()):
        parser.error("--output must be empty; choose a new directory to avoid stale evidence")
    output.mkdir(parents=True, exist_ok=True)
    fixture = output / "input.json"
    fixture.write_text(json.dumps(FIXTURE, indent=2) + "\n")
    cases = [
        {"name": "select_sparrow", "algorithm": "sparrow"},
        {"name": "select_fits", "algorithm": "fits"},
        {"name": "select_gcdh_paper", "algorithm": "gcdh", "mode": "paper"},
        {"name": "select_gcdh_exact", "algorithm": "gcdh", "mode": "exact"},
        {"name": "select_gcdh_full", "algorithm": "gcdh", "mode": "full"},
        {"name": "cancel_selection", "cancel_selection": True},
        {"name": "stop_sparrow_escape", "algorithm": "sparrow", "select": False, "stop": b"\x1b"},
        {"name": "stop_fits_ctrl_c", "algorithm": "fits", "select": False, "stop": b"\x03"},
        {"name": "stop_gcdh_q", "algorithm": "gcdh", "mode": "paper", "select": False, "stop": b"q"},
    ]
    report = {"schema_version": 1, "created_at": datetime.now(timezone.utc).isoformat(),
              "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
              "fixture_sha256": hashlib.sha256(fixture.read_bytes()).hexdigest(), "cases": []}
    for case in cases:
        result = run_case(binary, root, output, fixture, case, arguments.timeout)
        report["cases"].append(result)
        print(f"{result['name']}: {result['status']}", flush=True)
        (output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    failed = sum(result["status"] != "passed" for result in report["cases"])
    print(f"{len(cases) - failed}/{len(cases)} passed; report: {output / 'report.json'}")
    return int(failed > 0)


if __name__ == "__main__":
    sys.exit(main())
