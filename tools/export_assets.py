#!/usr/bin/env python3
"""Export CyclicChamp assets to portable C++ runtime tables."""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from scipy.interpolate import CubicSpline

from build_rama_tables import build_rama_tables


def write_numbers(handle, values, per_line=8):
    values = list(values)
    for i in range(0, len(values), per_line):
        handle.write(" ".join(f"{float(x):.17g}" for x in values[i : i + per_line]))
        handle.write("\n")


def export_rama(src: Path, dst: Path) -> None:
    build_rama_tables(src / "RamaMap", dst / "RamaMap", make_plots=False)


def read_histogram(path: Path) -> tuple[float, float, float, list[float]]:
    min_val = max_val = step = None
    values: list[float] = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("@minimum"):
            min_val = float(line.split()[1])
        elif line.startswith("@maximum"):
            max_val = float(line.split()[1])
        elif line.startswith("@step"):
            step = float(line.split()[1])
        elif not line.startswith("@"):
            values.append(float(line))
    if min_val is None or max_val is None or step is None:
        raise ValueError(f"incomplete histogram metadata: {path}")
    expected = round((max_val - min_val) / step)
    if len(values) != expected:
        raise ValueError(f"histogram bin number is incorrect: {path}")
    values.append(values[-1])
    return min_val, max_val, step, values


def inclusive_range(min_val: float, step: float, max_val: float) -> list[float]:
    n = round((max_val - min_val) / step)
    return [min_val + i * step for i in range(n + 1)]


def export_disulfide_splines(src: Path, dst: Path) -> None:
    data_dst = dst / "disulfide_thioether"
    data_dst.mkdir(parents=True, exist_ok=True)
    specs = [
        ("CaCbCb", "centroid_CaCbCb_angle_score", True),
        ("CaCbCbCa", "centroid_CaCbCbCa_dihedral_score", False),
        ("NCaCaC", "centroid_backbone_dihedral_score", False),
    ]
    with (data_dst / "disulfide_splines.table").open("w") as handle:
        handle.write("CYCLICCHAMP_DISULFIDE_SPLINES_V1\n")
        for label, filename, prepend in specs:
            min_val, max_val, step, values = read_histogram(src / "disulfide_thioether" / filename)
            x = inclusive_range(min_val, step, max_val)
            y = values
            if prepend:
                x = [0.0] + x
                y = [100.0] + y
            spline = CubicSpline(x, y, bc_type="not-a-knot")
            coeff = spline.c.T.reshape(-1)
            handle.write(f"spline {label} {len(x)}\n")
            handle.write("breaks\n")
            write_numbers(handle, x)
            handle.write("coefficients\n")
            write_numbers(handle, coeff, per_line=4)
        handle.write("END\n")


def copy_text_assets(src: Path, dst: Path) -> None:
    for rel_dir in ["OmegaMap", "Residue_types"]:
        out_dir = dst / rel_dir
        out_dir.mkdir(parents=True, exist_ok=True)
        for path in (src / rel_dir).iterdir():
            if not path.is_file() or path.name.startswith("."):
                continue
            shutil.copy2(path, out_dir / path.name)
    data_dst = dst / "disulfide_thioether"
    data_dst.mkdir(parents=True, exist_ok=True)
    for name in [
        "centroid_CaCbCbCa_dihedral_score",
        "centroid_CaCbCb_angle_score",
        "centroid_backbone_dihedral_score",
        "thioether_dihedral_potential.table",
    ]:
        shutil.copy2(src / "disulfide_thioether" / name, data_dst / name)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    export_rama(args.source, args.dest)
    export_disulfide_splines(args.source, args.dest)
    copy_text_assets(args.source, args.dest)


if __name__ == "__main__":
    main()
