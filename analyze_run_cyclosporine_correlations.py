#!/usr/bin/env python3
"""Correlate CyclicChamp run_cyclosporine_output scores with Rosetta score.sc terms."""

from __future__ import annotations

import csv
import math
import os
import re
import tempfile
from pathlib import Path

CACHE_DIR = Path(tempfile.gettempdir()) / "cyclicchamp_plot_cache"
(CACHE_DIR / "matplotlib").mkdir(parents=True, exist_ok=True)
(CACHE_DIR / "xdg").mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(CACHE_DIR / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(CACHE_DIR / "xdg"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent
RUN_DIR = ROOT / "run_cyclosporine_output"
RESULTS_CSV = RUN_DIR / "results.csv"
SCORE_SC = RUN_DIR / "score.sc"

PAIRED_CSV = ROOT / "run_cyclosporine_energy_correlation_pairs.csv"
SUMMARY_CSV = ROOT / "run_cyclosporine_energy_correlation_summary.csv"
PLOT_PNG = ROOT / "run_cyclosporine_energy_correlations.png"
REPORT_MD = ROOT / "run_cyclosporine_energy_correlation_report.md"

TERM_MAPPINGS = [
    {
        "label": "rep vs fa_rep",
        "cyclicchamp_column": "rep",
        "rosetta_column": "fa_rep",
        "x_label": "CyclicChamp rep",
        "y_label": "Rosetta fa_rep",
    },
    {
        "label": "hbond_count vs min_internal_hbonds",
        "cyclicchamp_column": "hbond_count",
        "rosetta_column": "min_internal_hbonds",
        "x_label": "CyclicChamp hbond_count",
        "y_label": "Rosetta min_internal_hbonds",
    },
    {
        "label": "rama vs rama_prepro",
        "cyclicchamp_column": "rama",
        "rosetta_column": "rama_prepro",
        "x_label": "CyclicChamp rama",
        "y_label": "Rosetta rama_prepro",
    },
    {
        "label": "omega vs omega",
        "cyclicchamp_column": "omega",
        "rosetta_column": "omega",
        "x_label": "CyclicChamp omega",
        "y_label": "Rosetta omega",
    },
]


def parse_float(value: str) -> float:
    if value.lower() == "nan":
        return math.nan
    return float(value)


def trajectory_id_from_name(name: str) -> int | None:
    match = re.search(r"SA(\d+)_best", name)
    return int(match.group(1)) if match else None


def read_results(path: Path) -> dict[int, dict[str, str]]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    out: dict[int, dict[str, str]] = {}
    for row in rows:
        if row.get("has_candidate") != "1" or not row.get("filename"):
            continue
        trajectory_id = int(row["trajectory_id"])
        out[trajectory_id] = row
    return out


def read_score_sc(path: Path) -> dict[int, dict[str, str]]:
    header: list[str] | None = None
    rows: dict[int, dict[str, str]] = {}
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line.startswith("SCORE:"):
                continue
            tokens = line.split()
            values = tokens[1:]
            if not values:
                continue
            if values[0] == "total_score":
                header = values
                continue
            if header is None:
                raise ValueError(f"Found score row before SCORE header in {path}")
            if len(values) != len(header):
                raise ValueError(
                    f"Score row has {len(values)} fields but header has {len(header)} fields: {line}"
                )
            row = dict(zip(header, values, strict=True))
            trajectory_id = trajectory_id_from_name(row["description"])
            if trajectory_id is not None:
                rows[trajectory_id] = row
    return rows


def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    if n < 2:
        return math.nan
    mean_x = sum(xs) / n
    mean_y = sum(ys) / n
    dx = [x - mean_x for x in xs]
    dy = [y - mean_y for y in ys]
    denom_x = sum(x * x for x in dx)
    denom_y = sum(y * y for y in dy)
    if denom_x == 0.0 or denom_y == 0.0:
        return math.nan
    return sum(x * y for x, y in zip(dx, dy, strict=True)) / math.sqrt(denom_x * denom_y)


def linear_fit(xs: list[float], ys: list[float]) -> tuple[float, float]:
    n = len(xs)
    if n < 2:
        return math.nan, math.nan
    mean_x = sum(xs) / n
    mean_y = sum(ys) / n
    denom = sum((x - mean_x) ** 2 for x in xs)
    if denom == 0.0:
        return math.nan, math.nan
    slope = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys, strict=True)) / denom
    intercept = mean_y - slope * mean_x
    return slope, intercept


def summarize(values: list[float]) -> tuple[float, float, float]:
    return min(values), sum(values) / len(values), max(values)


def write_paired_csv(paired_rows: list[dict[str, object]]) -> None:
    columns = [
        "trajectory_id",
        "description",
        "filename",
        "cc_total",
        "rosetta_total_score",
    ]
    for mapping in TERM_MAPPINGS:
        columns.append(f"cc_{mapping['cyclicchamp_column']}")
        columns.append(f"rosetta_{mapping['rosetta_column']}")
    with PAIRED_CSV.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(paired_rows)


def write_summary_csv(summary_rows: list[dict[str, object]]) -> None:
    columns = [
        "comparison",
        "n",
        "pearson_r",
        "r_squared",
        "slope",
        "intercept",
        "cyclicchamp_min",
        "cyclicchamp_mean",
        "cyclicchamp_max",
        "rosetta_min",
        "rosetta_mean",
        "rosetta_max",
    ]
    with SUMMARY_CSV.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(summary_rows)


def plot_correlations(paired_rows: list[dict[str, object]], summary_rows: list[dict[str, object]]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11, 9), constrained_layout=True)
    for ax, mapping, summary in zip(axes.flat, TERM_MAPPINGS, summary_rows, strict=True):
        cc_key = f"cc_{mapping['cyclicchamp_column']}"
        rosetta_key = f"rosetta_{mapping['rosetta_column']}"
        xs = [float(row[cc_key]) for row in paired_rows]
        ys = [float(row[rosetta_key]) for row in paired_rows]
        ax.scatter(xs, ys, s=34, alpha=0.8, edgecolor="white", linewidth=0.5)
        slope = float(summary["slope"])
        intercept = float(summary["intercept"])
        if math.isfinite(slope) and math.isfinite(intercept):
            x_min, x_max = min(xs), max(xs)
            ax.plot([x_min, x_max], [slope * x_min + intercept, slope * x_max + intercept], color="#b3261e")
        ax.set_title(f"{mapping['label']}\nr={float(summary['pearson_r']):.3f}, n={summary['n']}")
        ax.set_xlabel(mapping["x_label"])
        ax.set_ylabel(mapping["y_label"])
        ax.grid(True, alpha=0.25)
    fig.suptitle("run_cyclosporine_output: Rosetta vs CyclicChamp Score-Term Correlations", fontsize=14)
    fig.savefig(PLOT_PNG, dpi=220)
    plt.close(fig)


def write_report(
    paired_rows: list[dict[str, object]],
    summary_rows: list[dict[str, object]],
    result_count: int,
    rosetta_count: int,
) -> None:
    lines = [
        "# run_cyclosporine_output Energy-Term Correlations",
        "",
        f"- CyclicChamp candidates in results.csv: {result_count}",
        f"- Rosetta score rows in score.sc: {rosetta_count}",
        f"- Paired structures by trajectory id: {len(paired_rows)}",
        "",
        "| Comparison | n | Pearson r | R^2 | slope | intercept |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in summary_rows:
        r = float(row["pearson_r"])
        r2 = float(row["r_squared"])
        slope = float(row["slope"])
        intercept = float(row["intercept"])
        lines.append(
            f"| {row['comparison']} | {row['n']} | {r:.6f} | {r2:.6f} | {slope:.6f} | {intercept:.6f} |"
        )
    lines.extend(
        [
            "",
            f"Paired data: `{PAIRED_CSV.name}`",
            f"Summary table: `{SUMMARY_CSV.name}`",
            f"Plot: `{PLOT_PNG.name}`",
            "",
        ]
    )
    REPORT_MD.write_text("\n".join(lines))


def main() -> None:
    cyclicchamp = read_results(RESULTS_CSV)
    rosetta = read_score_sc(SCORE_SC)
    common_ids = sorted(set(cyclicchamp) & set(rosetta))
    if not common_ids:
        raise SystemExit("No paired structures found between results.csv and score.sc")

    paired_rows: list[dict[str, object]] = []
    for trajectory_id in common_ids:
        cc_row = cyclicchamp[trajectory_id]
        rosetta_row = rosetta[trajectory_id]
        row: dict[str, object] = {
            "trajectory_id": trajectory_id,
            "description": rosetta_row["description"],
            "filename": cc_row["filename"],
            "cc_total": parse_float(cc_row["total"]),
            "rosetta_total_score": parse_float(rosetta_row["total_score"]),
        }
        for mapping in TERM_MAPPINGS:
            row[f"cc_{mapping['cyclicchamp_column']}"] = parse_float(cc_row[mapping["cyclicchamp_column"]])
            row[f"rosetta_{mapping['rosetta_column']}"] = parse_float(rosetta_row[mapping["rosetta_column"]])
        paired_rows.append(row)

    summary_rows: list[dict[str, object]] = []
    for mapping in TERM_MAPPINGS:
        cc_key = f"cc_{mapping['cyclicchamp_column']}"
        rosetta_key = f"rosetta_{mapping['rosetta_column']}"
        xs = [float(row[cc_key]) for row in paired_rows]
        ys = [float(row[rosetta_key]) for row in paired_rows]
        r = pearson(xs, ys)
        slope, intercept = linear_fit(xs, ys)
        x_min, x_mean, x_max = summarize(xs)
        y_min, y_mean, y_max = summarize(ys)
        summary_rows.append(
            {
                "comparison": mapping["label"],
                "n": len(xs),
                "pearson_r": r,
                "r_squared": r * r if math.isfinite(r) else math.nan,
                "slope": slope,
                "intercept": intercept,
                "cyclicchamp_min": x_min,
                "cyclicchamp_mean": x_mean,
                "cyclicchamp_max": x_max,
                "rosetta_min": y_min,
                "rosetta_mean": y_mean,
                "rosetta_max": y_max,
            }
        )

    write_paired_csv(paired_rows)
    write_summary_csv(summary_rows)
    plot_correlations(paired_rows, summary_rows)
    write_report(paired_rows, summary_rows, len(cyclicchamp), len(rosetta))

    print(f"paired structures: {len(paired_rows)}")
    for row in summary_rows:
        print(f"{row['comparison']}: r={float(row['pearson_r']):.6f}, n={row['n']}")
    print(f"wrote {PAIRED_CSV.name}, {SUMMARY_CSV.name}, {PLOT_PNG.name}, {REPORT_MD.name}")


if __name__ == "__main__":
    main()
