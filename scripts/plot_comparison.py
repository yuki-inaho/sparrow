# /// script
# requires-python = ">=3.12"
# dependencies = ["matplotlib==3.10.8"]
# ///
"""Plot retained trials; bars are means, dots are individual seeds, whiskers ranges."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import statistics

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "sparrow-paper-comparison-v1"
import matplotlib.pyplot as plt

VARIANTS = ["sparrow", "fits", "gcdh-paper", "gcdh-exact", "gcdh-full"]
LABELS = ["Sparrow", "FITS", "GCDH\npaper", "GCDH\nexact", "GCDH\nfull"]
COLORS = ["#3568a8", "#c46b27", "#439183", "#537f59", "#8565a3"]


def plot(trials: Path, output: Path):
    records = json.loads(trials.read_text())
    instances = list(dict.fromkeys(row["instance"] for row in records))
    maximum_time = max((r["wall_seconds"] for r in records if r["status"] == "ok"), default=1.0)
    fig, axes = plt.subplots(2, len(instances), figsize=(5.2 * len(instances), 8.0), squeeze=False)
    for column, instance in enumerate(instances):
        for row_index, (key, multiplier, ylabel) in enumerate([
            ("density", 100.0, "Packing density (%)"),
            ("wall_seconds", 1.0, "Total process time (s)"),
        ]):
            ax = axes[row_index, column]
            for position, variant in enumerate(VARIANTS):
                attempted = [r for r in records if r["instance"] == instance and r["variant"] == variant]
                values = [r[key] * multiplier for r in attempted if r["status"] == "ok"]
                if not values:
                    ax.text(position, 0.03, "No valid\ntrials", ha="center", transform=ax.get_xaxis_transform())
                    continue
                mean = statistics.mean(values)
                ax.bar(position, mean, color=COLORS[position], width=0.66, alpha=0.84, zorder=2)
                ax.errorbar(position, mean, yerr=[[mean - min(values)], [max(values) - mean]],
                            fmt="none", color="#222222", capsize=4, linewidth=1.2, zorder=4)
                for index, value in enumerate(values):
                    offset = (index - (len(values) - 1) / 2) * 0.10
                    ax.scatter(position + offset, value, s=22, color="#111111", edgecolors="white", linewidths=0.4, zorder=5)
                if len(values) != len(attempted):
                    ax.text(position, mean, f"{len(values)}/{len(attempted)} valid", ha="center", va="bottom", fontsize=8)
            ax.set_xticks(range(len(VARIANTS)), LABELS, fontsize=9)
            ax.set_ylabel(ylabel)
            ax.set_title(instance.capitalize())
            ax.set_ylim(bottom=0)
            if key == "density":
                ax.set_ylim(0, 100)
            else:
                ax.set_ylim(0, maximum_time * 1.12)
            ax.grid(axis="y", color="#dddddd", linewidth=0.7, zorder=0)
            ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Short-budget packing comparison", fontsize=18, y=0.99)
    fig.text(0.5, 0.945, "Same normalized input per solver · strip height 40 · GCDH 80 cells high · 2 s optimization budget · 1 worker",
             ha="center", fontsize=11)
    fig.text(0.5, 0.015, "Bars: valid-trial means. Dots: seeds 0, 1, 2. Whiskers: observed min–max, not confidence intervals.\n"
             "Process time includes preparation, initial construction, optimization, internal validation and saving.",
             ha="center", fontsize=10)
    fig.tight_layout(rect=(0, 0.07, 1, 0.92))
    output.mkdir(parents=True, exist_ok=True)
    svg_path = output / "quality_runtime.svg"
    fig.savefig(svg_path, metadata={"Date": None})
    svg_path.write_text("\n".join(line.rstrip() for line in svg_path.read_text().splitlines()) + "\n")
    fig.savefig(output / "quality_runtime.png", dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=Path, default=Path("docs/benchmarks/trials.json"))
    parser.add_argument("--output", type=Path, default=Path("docs/benchmarks/figures"))
    args = parser.parse_args()
    plot(args.trials, args.output)


if __name__ == "__main__":
    main()
