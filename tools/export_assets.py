#!/usr/bin/env python3
"""Export MATLAB CyclicChamp assets to portable C++ runtime tables."""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

import numpy as np
import scipy.io
from scipy.interpolate import CubicSpline


def mat_scalar(value):
    if hasattr(value, "item"):
        value = value.item()
    if isinstance(value, bytes):
        return value.decode()
    return value


def mat_string(value) -> str:
    return str(mat_scalar(value))


def mat_bool(value) -> bool:
    return bool(mat_scalar(value))


def write_numbers(handle, values, per_line=8):
    values = list(values)
    for i in range(0, len(values), per_line):
        handle.write(" ".join(f"{float(x):.17g}" for x in values[i : i + per_line]))
        handle.write("\n")


def rama_export_cutoff(template: str) -> float:
    return 6.0 if template.upper() in {"NALA", "DNALA"} else 12.0


def clean_allowed_map(allowed: np.ndarray, min_component_size: int = 10) -> np.ndarray:
    allowed = np.asarray(allowed, dtype=bool)
    n_phi, n_psi = allowed.shape
    visited = np.zeros_like(allowed, dtype=bool)
    cleaned = np.zeros_like(allowed, dtype=bool)

    for i0 in range(n_phi):
        for j0 in range(n_psi):
            if not allowed[i0, j0] or visited[i0, j0]:
                continue

            stack = [(i0, j0)]
            visited[i0, j0] = True
            component: list[tuple[int, int]] = []
            while stack:
                i, j = stack.pop()
                component.append((i, j))
                for di in (-1, 0, 1):
                    for dj in (-1, 0, 1):
                        if di == 0 and dj == 0:
                            continue
                        ni = (i + di) % n_phi
                        nj = (j + dj) % n_psi
                        if allowed[ni, nj] and not visited[ni, nj]:
                            visited[ni, nj] = True
                            stack.append((ni, nj))

            if len(component) >= min_component_size:
                for i, j in component:
                    cleaned[i, j] = True

    return cleaned


def export_rama(src: Path, dst: Path) -> None:
    rama_src = src / "RamaMap"
    rama_dst = dst / "RamaMap"
    rama_dst.mkdir(parents=True, exist_ok=True)
    required = {
        "template_name", "resname", "source_file", "is_prepro", "mirror",
        "allowed_energy_cutoff", "n_bins", "step", "offset_deg", "phi_grid",
        "psi_grid", "raw_score", "Map", "A",
    }
    for mat_path in sorted(rama_src.glob("rama_prepro_*.mat")):
        data = scipy.io.loadmat(mat_path, squeeze_me=True, chars_as_strings=True)
        missing = sorted(name for name in required if name not in data)
        if missing:
            raise ValueError(f"Rama cache {mat_path.name} is missing required metadata: {', '.join(missing)}")
        out_path = rama_dst / (mat_path.stem + ".table")
        parts = mat_path.stem.removeprefix("rama_prepro_").split("_")
        expected_template = "_".join(parts[:-1])
        expected_situation = parts[-1]
        template = mat_string(data["template_name"])
        is_prepro = mat_bool(data["is_prepro"])
        situation = "prepro" if is_prepro else "normal"
        if template != expected_template or situation != expected_situation:
            raise ValueError(
                f"Rama cache metadata does not match filename {mat_path.name}: "
                f"template={template}, situation={situation}"
            )
        resname = mat_string(data["resname"])
        source_file = mat_string(data["source_file"])
        allowed_energy_cutoff = rama_export_cutoff(template)
        rama_map = clean_allowed_map(np.asarray(data["raw_score"]) <= allowed_energy_cutoff)
        with out_path.open("w") as handle:
            handle.write("CYCLICCHAMP_RAMA_V1\n")
            handle.write(f"template {template}\n")
            handle.write(f"situation {situation}\n")
            handle.write(f"resname {resname}\n")
            handle.write(f"source_file {source_file}\n")
            handle.write(f"is_prepro {1 if is_prepro else 0}\n")
            handle.write(f"mirror {1 if mat_bool(data['mirror']) else 0}\n")
            handle.write(f"allowed_energy_cutoff {allowed_energy_cutoff:.17g}\n")
            handle.write(f"n_bins {int(data['n_bins'])}\n")
            handle.write(f"step {float(data['step']):.17g}\n")
            offset = data["offset_deg"].reshape(-1)
            handle.write(f"offset_deg {float(offset[0]):.17g} {float(offset[1]):.17g}\n")
            handle.write("phi_grid\n")
            write_numbers(handle, data["phi_grid"].reshape(-1))
            handle.write("psi_grid\n")
            write_numbers(handle, data["psi_grid"].reshape(-1))
            handle.write("raw_score\n")
            write_numbers(handle, data["raw_score"].reshape(-1, order="C"), per_line=36)
            handle.write("Map\n")
            write_numbers(handle, rama_map.astype(int).reshape(-1, order="C"), per_line=36)
            handle.write("A\n")
            write_numbers(handle, data["A"].reshape(-1, order="C"), per_line=8)
            handle.write("END\n")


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
