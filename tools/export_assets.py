#!/usr/bin/env python3
"""Export MATLAB CyclicChamp assets to portable C++ runtime tables."""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

import scipy.io
from scipy.interpolate import CubicSpline


def write_numbers(handle, values, per_line=8):
    values = list(values)
    for i in range(0, len(values), per_line):
        handle.write(" ".join(f"{float(x):.17g}" for x in values[i : i + per_line]))
        handle.write("\n")


def export_rama(src: Path, dst: Path) -> None:
    rama_src = src / "RamaMap"
    rama_dst = dst / "RamaMap"
    rama_dst.mkdir(parents=True, exist_ok=True)
    for mat_path in sorted(rama_src.glob("rama_prepro_*.mat")):
        data = scipy.io.loadmat(mat_path, squeeze_me=True, chars_as_strings=True)
        out_path = rama_dst / (mat_path.stem + ".table")
        parts = mat_path.stem.removeprefix("rama_prepro_").split("_")
        template = "_".join(parts[:-1])
        situation = parts[-1]
        is_prepro = situation == "prepro"
        resname, source_file = rama_metadata(template, is_prepro)
        with out_path.open("w") as handle:
            handle.write("CYCLICCHAMP_RAMA_V1\n")
            handle.write(f"template {template}\n")
            handle.write(f"situation {situation}\n")
            handle.write(f"resname {resname}\n")
            handle.write(f"source_file {source_file}\n")
            handle.write(f"is_prepro {1 if is_prepro else 0}\n")
            handle.write(f"mirror {1 if bool(data['mirror']) else 0}\n")
            handle.write(f"allowed_energy_cutoff {float(data['allowed_energy_cutoff']):.17g}\n")
            handle.write(f"cache_version {int(data['cache_version'])}\n")
            handle.write(f"n_bins {int(data['n_bins'])}\n")
            handle.write(f"step {float(data['step']):.17g}\n")
            offset = data["offset_deg"].reshape(-1)
            handle.write(f"offset_deg {float(offset[0]):.17g} {float(offset[1]):.17g}\n")
            handle.write("phi_grid\n")
            write_numbers(handle, data["phi_grid"].reshape(-1))
            handle.write("psi_grid\n")
            write_numbers(handle, data["psi_grid"].reshape(-1))
            handle.write("Map\n")
            write_numbers(handle, data["Map"].astype(int).reshape(-1, order="C"), per_line=36)
            handle.write("A\n")
            write_numbers(handle, data["A"].reshape(-1, order="C"), per_line=8)
            handle.write("END\n")


def rama_metadata(template: str, is_prepro: bool) -> tuple[str, str]:
    canonical = {
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
        "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    }
    if template in canonical:
        return template, "prepro.ramaProb" if is_prepro else "all.ramaProb"
    if template == "DALA":
        return "ALA", "prepro.ramaProb" if is_prepro else "all.ramaProb"
    if template == "DCYS":
        return "CYS", "prepro.ramaProb" if is_prepro else "all.ramaProb"
    if template == "DPRO":
        return "PRO", "prepro.ramaProb" if is_prepro else "all.ramaProb"
    if template in {"NALA", "DNALA"}:
        return (
            "GENERIC_L_ALPHA_NMETHYL_AA",
            "Generic_L_Alpha_Nmethyl_AA_prepro_ramatable_QM.txt"
            if is_prepro
            else "Generic_L_Alpha_Nmethyl_AA_ramatable_QM.txt",
        )
    if template == "SAR":
        return (
            "GENERIC_NMETHYLGLYCINE_AA",
            "sarcosine_ramatable_prepro_MM.txt" if is_prepro else "sarcosine_ramatable_MM.txt",
        )
    raise ValueError(f"unsupported Rama template {template}")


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
    mf_dst = dst / "my_functions"
    mf_dst.mkdir(parents=True, exist_ok=True)
    specs = [
        ("CaCbCb", "centroid_CaCbCb_angle_score", True),
        ("CaCbCbCa", "centroid_CaCbCbCa_dihedral_score", False),
        ("NCaCaC", "centroid_backbone_dihedral_score", False),
    ]
    with (mf_dst / "disulfide_splines.table").open("w") as handle:
        handle.write("CYCLICCHAMP_DISULFIDE_SPLINES_V1\n")
        for label, filename, prepend in specs:
            min_val, max_val, step, values = read_histogram(src / "my_functions" / filename)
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


def export_thioether(src: Path, dst: Path) -> None:
    mf_dst = dst / "my_functions"
    mf_dst.mkdir(parents=True, exist_ok=True)
    data = scipy.io.loadmat(src / "my_functions" / "thioether_dihedral_potential.mat", squeeze_me=True)
    with (mf_dst / "thioether_dihedral_potential.table").open("w") as handle:
        handle.write("CYCLICCHAMP_THIOETHER_V1\n")
        handle.write(f"y_mean {float(data['y_mean']):.17g}\n")
        handle.write(f"K12 {int(data['K12'])}\n")
        handle.write(f"K23 {int(data['K23'])}\n")
        beta = data["beta"].reshape(-1)
        handle.write(f"beta {len(beta)}\n")
        write_numbers(handle, beta)
        handle.write("END\n")


def copy_text_assets(src: Path, dst: Path) -> None:
    for rel_dir in ["OmegaMap", "Residue_types"]:
        out_dir = dst / rel_dir
        out_dir.mkdir(parents=True, exist_ok=True)
        for path in (src / rel_dir).glob("*.txt"):
            shutil.copy2(path, out_dir / path.name)
    mf_dst = dst / "my_functions"
    mf_dst.mkdir(parents=True, exist_ok=True)
    for name in [
        "centroid_CaCbCbCa_dihedral_score",
        "centroid_CaCbCb_angle_score",
        "centroid_backbone_dihedral_score",
    ]:
        shutil.copy2(src / "my_functions" / name, mf_dst / name)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    export_rama(args.source, args.dest)
    export_thioether(args.source, args.dest)
    export_disulfide_splines(args.source, args.dest)
    copy_text_assets(args.source, args.dest)


if __name__ == "__main__":
    main()
