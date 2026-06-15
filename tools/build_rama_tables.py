#!/usr/bin/env python3
"""Build portable CyclicChamp RamaPrePro tables from Rosetta text sources."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np


CANONICAL_RESIDUES = [
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
]
TEMPLATES = CANONICAL_RESIDUES + ["DALA", "DCYS", "DPRO", "SAR", "NALA", "DNALA"]
N_BINS = 36
STEP_DEG = 10.0
STEP_RAD = np.deg2rad(STEP_DEG)
ORDINARY_CUTOFF = 12.0
NMETHYL_CUTOFF = 6.0
MIN_ALLOWED_COMPONENT_SIZE = 10


@dataclass(frozen=True)
class RamaSpec:
    template: str
    situation: str
    resname: str
    source_file: str
    is_prepro: bool
    mirror: bool
    allowed_energy_cutoff: float


@dataclass
class RamaEntry:
    spec: RamaSpec
    raw_score: np.ndarray
    score: np.ndarray
    allowed_map: np.ndarray
    coeff: np.ndarray
    offset_deg: np.ndarray
    phi_grid: np.ndarray
    psi_grid: np.ndarray


def repo_root() -> Path:
    return Path(__file__).resolve().parents[1]


def wrap_degrees(angle_deg):
    return np.mod(angle_deg + 180.0, 360.0) - 180.0


def wrap_angle(angle_rad):
    return np.mod(angle_rad + np.pi, 2.0 * np.pi) - np.pi


def angle_to_index(angle_deg: float) -> int:
    return int(round((angle_deg % 360.0) / STEP_DEG)) % N_BINS


def rama_spec(template: str, is_prepro: bool) -> RamaSpec:
    name = template.upper()
    situation = "prepro" if is_prepro else "normal"
    if name == "DALA":
        resname, source_file, mirror, cutoff = "ALA", canonical_filename(is_prepro), True, ORDINARY_CUTOFF
    elif name == "DCYS":
        resname, source_file, mirror, cutoff = "CYS", canonical_filename(is_prepro), True, ORDINARY_CUTOFF
    elif name == "DPRO":
        resname, source_file, mirror, cutoff = "PRO", canonical_filename(is_prepro), True, ORDINARY_CUTOFF
    elif name in {"NALA", "DNALA"}:
        resname = "NMe_ALA"
        source_file = "NMe_ALA_prepro_MP2_RosettaQM.rama" if is_prepro else "NMe_ALA_MP2_RosettaQM.rama"
        mirror = name == "DNALA"
        cutoff = NMETHYL_CUTOFF
    elif name == "SAR":
        resname = "GENERIC_NMETHYLGLYCINE_AA"
        source_file = "sarcosine_ramatable_prepro_MM.txt" if is_prepro else "sarcosine_ramatable_MM.txt"
        mirror = False
        cutoff = ORDINARY_CUTOFF
    else:
        if name not in CANONICAL_RESIDUES:
            raise ValueError(f"Unsupported Rama template: {template}")
        resname, source_file, mirror, cutoff = name, canonical_filename(is_prepro), False, ORDINARY_CUTOFF
    return RamaSpec(name, situation, resname, source_file, is_prepro, mirror, cutoff)


def canonical_filename(is_prepro: bool) -> str:
    return "prepro.ramaProb" if is_prepro else "all.ramaProb"


def read_rosetta_rama_table(rama_dir: Path, spec: RamaSpec) -> RamaEntry:
    table_path = rama_dir / spec.source_file
    if not table_path.exists():
        raise FileNotFoundError(f"Missing Rama source table: {table_path}")

    prob = np.full((N_BINS, N_BINS), np.nan, dtype=float)
    raw_score = np.full((N_BINS, N_BINS), np.nan, dtype=float)
    offset_deg = np.array([0.0, 0.0], dtype=float)

    for raw_line in table_path.read_text().splitlines():
        line = raw_line.split("#", 1)[0].strip()
        if not line:
            continue
        fields = line.split()
        if fields[0].startswith("@"):
            if fields[0] == "@OFFSETS":
                if len(fields) < 3:
                    raise ValueError(f"Invalid @OFFSETS row in {table_path}: {raw_line}")
                offset_deg = np.array([float(fields[1]), float(fields[2])], dtype=float)
            continue
        if len(fields) < 5 or fields[0] != spec.resname:
            continue
        phi = float(fields[1])
        psi = float(fields[2])
        p = float(fields[3])
        e = float(fields[4])
        if not np.isfinite([phi, psi, p, e]).all() or p <= 0.0:
            raise ValueError(f"Invalid Rama row in {table_path}: {raw_line}")
        prob[angle_to_index(phi), angle_to_index(psi)] = p
        raw_score[angle_to_index(phi), angle_to_index(psi)] = e

    if np.isnan(prob).any() or np.isnan(raw_score).any():
        raise ValueError(f"Rama source table {table_path} is incomplete for residue {spec.resname}")

    score = -np.log(prob) - float(np.sum(prob * raw_score))
    phi_grid_deg = np.mod(offset_deg[0] + np.arange(N_BINS) * STEP_DEG, 360.0)
    psi_grid_deg = np.mod(offset_deg[1] + np.arange(N_BINS) * STEP_DEG, 360.0)
    if spec.resname == "GLY":
        raw_score, score = symmetrize_gly_from_left_half(raw_score, score, phi_grid_deg, psi_grid_deg)

    allowed_map = clean_allowed_map(raw_score <= spec.allowed_energy_cutoff)
    coeff = build_periodic_bicubic_coefficients(score)
    return RamaEntry(
        spec=spec,
        raw_score=raw_score,
        score=score,
        allowed_map=allowed_map,
        coeff=coeff,
        offset_deg=offset_deg,
        phi_grid=np.deg2rad(wrap_degrees(phi_grid_deg)),
        psi_grid=np.deg2rad(wrap_degrees(psi_grid_deg)),
    )


def symmetrize_gly_from_left_half(raw_score: np.ndarray, score: np.ndarray, phi_grid_deg, psi_grid_deg):
    raw_source = raw_score.copy()
    score_source = score.copy()
    phi_wrapped = wrap_degrees(phi_grid_deg)
    psi_wrapped = wrap_degrees(psi_grid_deg)

    for i, phi in enumerate(phi_wrapped):
        if phi <= 0.0:
            continue
        source_i = find_angle_index(-phi, phi_wrapped)
        for j, psi in enumerate(psi_wrapped):
            source_j = find_angle_index(-psi, psi_wrapped)
            raw_score[i, j] = raw_source[source_i, source_j]
            score[i, j] = score_source[source_i, source_j]

    for i, phi in enumerate(phi_wrapped):
        if phi not in (0.0, -180.0):
            continue
        for j, psi in enumerate(psi_wrapped):
            if psi <= 0.0:
                continue
            source_j = find_angle_index(-psi, psi_wrapped)
            raw_score[i, j] = raw_source[i, source_j]
            score[i, j] = score_source[i, source_j]
    return raw_score, score


def find_angle_index(target: float, grid: np.ndarray) -> int:
    matches = np.where(np.abs(wrap_degrees(grid - target)) < 1e-9)[0]
    if matches.size == 0:
        raise ValueError(f"Could not find Rama grid angle {target}")
    return int(matches[0])


def clean_allowed_map(allowed: np.ndarray) -> np.ndarray:
    allowed = np.asarray(allowed, dtype=bool)
    visited = np.zeros_like(allowed, dtype=bool)
    cleaned = np.zeros_like(allowed, dtype=bool)

    for i0 in range(N_BINS):
        for j0 in range(N_BINS):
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
                        ni = (i + di) % N_BINS
                        nj = (j + dj) % N_BINS
                        if allowed[ni, nj] and not visited[ni, nj]:
                            visited[ni, nj] = True
                            stack.append((ni, nj))
            if len(component) >= MIN_ALLOWED_COMPONENT_SIZE:
                for i, j in component:
                    cleaned[i, j] = True
    return cleaned


def build_periodic_bicubic_coefficients(score: np.ndarray) -> np.ndarray:
    prev_idx = np.r_[N_BINS - 1, np.arange(N_BINS - 1)]
    next_idx = np.r_[np.arange(1, N_BINS), 0]
    dfdx = (score[next_idx, :] - score[prev_idx, :]) / (2.0 * STEP_RAD)
    dfdy = (score[:, next_idx] - score[:, prev_idx]) / (2.0 * STEP_RAD)
    dfdxdy = (
        score[np.ix_(next_idx, next_idx)]
        - score[np.ix_(next_idx, prev_idx)]
        - score[np.ix_(prev_idx, next_idx)]
        + score[np.ix_(prev_idx, prev_idx)]
    ) / (4.0 * STEP_RAD * STEP_RAD)

    cmat = np.array(
        [
            [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0],
            [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
            [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 1, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0],
            [0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3],
            [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 3, 0, 0, 0],
            [0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3],
            [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 1, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 3, 0, 0],
            [0, 0, 0, 0, 0, 1, 2, 3, 0, 2, 4, 6, 0, 3, 6, 9],
        ],
        dtype=float,
    )

    coeff = np.zeros((N_BINS, N_BINS, 16), dtype=float)
    for i in range(N_BINS):
        i2 = (i + 1) % N_BINS
        for j in range(N_BINS):
            j2 = (j + 1) % N_BINS
            bvec = np.array(
                [
                    score[i, j],
                    score[i2, j],
                    score[i, j2],
                    score[i2, j2],
                    dfdx[i, j] * STEP_RAD,
                    dfdx[i2, j] * STEP_RAD,
                    dfdx[i, j2] * STEP_RAD,
                    dfdx[i2, j2] * STEP_RAD,
                    dfdy[i, j] * STEP_RAD,
                    dfdy[i2, j] * STEP_RAD,
                    dfdy[i, j2] * STEP_RAD,
                    dfdy[i2, j2] * STEP_RAD,
                    dfdxdy[i, j] * STEP_RAD * STEP_RAD,
                    dfdxdy[i2, j] * STEP_RAD * STEP_RAD,
                    dfdxdy[i, j2] * STEP_RAD * STEP_RAD,
                    dfdxdy[i2, j2] * STEP_RAD * STEP_RAD,
                ],
                dtype=float,
            )
            coeff[i, j, :] = np.linalg.solve(cmat, bvec)
    return coeff


def write_numbers(handle, values, per_line: int = 8) -> None:
    flat = np.asarray(values).reshape(-1)
    for i in range(0, flat.size, per_line):
        handle.write(" ".join(f"{float(x):.17g}" for x in flat[i : i + per_line]))
        handle.write("\n")


def write_table(entry: RamaEntry, out_dir: Path) -> Path:
    spec = entry.spec
    out_path = out_dir / f"rama_prepro_{spec.template}_{spec.situation}.table"
    with out_path.open("w") as handle:
        handle.write("CYCLICCHAMP_RAMA_V1\n")
        handle.write(f"template {spec.template}\n")
        handle.write(f"situation {spec.situation}\n")
        handle.write(f"resname {spec.resname}\n")
        handle.write(f"source_file {spec.source_file}\n")
        handle.write(f"is_prepro {1 if spec.is_prepro else 0}\n")
        handle.write(f"mirror {1 if spec.mirror else 0}\n")
        handle.write(f"allowed_energy_cutoff {spec.allowed_energy_cutoff:.17g}\n")
        handle.write(f"n_bins {N_BINS}\n")
        handle.write(f"step {STEP_RAD:.17g}\n")
        handle.write(f"offset_deg {entry.offset_deg[0]:.17g} {entry.offset_deg[1]:.17g}\n")
        handle.write("phi_grid\n")
        write_numbers(handle, entry.phi_grid)
        handle.write("psi_grid\n")
        write_numbers(handle, entry.psi_grid)
        handle.write("raw_score\n")
        write_numbers(handle, entry.raw_score.reshape(-1, order="C"), per_line=36)
        handle.write("Map\n")
        write_numbers(handle, entry.allowed_map.astype(int).reshape(-1, order="C"), per_line=36)
        handle.write("A\n")
        write_numbers(handle, entry.coeff.reshape(-1, order="C"), per_line=8)
        handle.write("END\n")
    return out_path


def bicubic_energy_map(phi_deg: np.ndarray, psi_deg: np.ndarray, entry: RamaEntry) -> np.ndarray:
    if entry.spec.mirror:
        phi_deg = -phi_deg
        psi_deg = -psi_deg
    u = np.mod((np.mod(phi_deg, 360.0) - entry.offset_deg[0]) / STEP_DEG, N_BINS)
    v = np.mod((np.mod(psi_deg, 360.0) - entry.offset_deg[1]) / STEP_DEG, N_BINS)
    u_floor = np.floor(u).astype(int)
    v_floor = np.floor(v).astype(int)
    i = np.mod(u_floor, N_BINS)
    j = np.mod(v_floor, N_BINS)
    x = u - u_floor
    y = v - v_floor

    basis = np.stack(
        [
            np.ones_like(x),
            x,
            x**2,
            x**3,
            y,
            x * y,
            x**2 * y,
            x**3 * y,
            y**2,
            x * y**2,
            x**2 * y**2,
            x**3 * y**2,
            y**3,
            x * y**3,
            x**2 * y**3,
            x**3 * y**3,
        ],
        axis=-1,
    )
    return np.sum(entry.coeff[i, j, :] * basis, axis=-1)


def parula_colormap():
    from matplotlib.colors import LinearSegmentedColormap

    colors = [
        (0.2081, 0.1663, 0.5292),
        (0.1180, 0.3410, 0.6470),
        (0.0680, 0.4830, 0.7250),
        (0.1280, 0.5660, 0.7100),
        (0.2670, 0.6590, 0.6280),
        (0.4780, 0.7420, 0.4430),
        (0.7410, 0.7650, 0.2430),
        (0.9932, 0.9062, 0.1439),
    ]
    return LinearSegmentedColormap.from_list("parula_approx", colors, N=256)


def plot_rama_maps(entry: RamaEntry, out_dir: Path) -> tuple[Path, Path]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    spec = entry.spec
    title = f"{spec.template} prepro" if spec.is_prepro else spec.template
    phi_values = np.arange(-180.0, 181.0, 2.0)
    psi_values = np.arange(-180.0, 181.0, 2.0)
    phi_grid, psi_grid = np.meshgrid(phi_values, psi_values, indexing="ij")
    energy = bicubic_energy_map(phi_grid, psi_grid, entry)

    energy_path = out_dir / f"rama_energy_{spec.template}_{spec.situation}.png"
    fig, ax = plt.subplots(figsize=(6, 5.5), facecolor="white")
    im = ax.imshow(
        energy.T,
        origin="lower",
        extent=[-180, 180, -180, 180],
        aspect="equal",
        cmap=parula_colormap(),
        vmin=float(np.min(energy)),
        vmax=float(min(np.max(energy), 20.0)),
    )
    levels = np.arange(0.0, spec.allowed_energy_cutoff + 0.001, 2.0)
    ax.contour(phi_values, psi_values, energy.T, levels=levels, colors="white", linewidths=0.45)
    format_rama_axes(ax, title)
    cb = fig.colorbar(im, ax=ax)
    cb.set_label("energy")
    fig.tight_layout()
    fig.savefig(energy_path, dpi=180)
    plt.close(fig)

    allowed_path = out_dir / f"allowed_rama_{spec.template}_{spec.situation}.png"
    phi = entry.phi_grid
    psi = entry.psi_grid
    if spec.mirror:
        phi = wrap_angle(-phi)
        psi = wrap_angle(-psi)
    plot_phi, plot_psi = np.meshgrid(np.rad2deg(phi), np.rad2deg(psi), indexing="ij")
    allowed = entry.allowed_map
    fig, ax = plt.subplots(figsize=(6, 5.5), facecolor="white")
    ax.scatter(plot_phi[~allowed], plot_psi[~allowed], s=16, c=[(0.86, 0.86, 0.86)], marker="o")
    ax.scatter(plot_phi[allowed], plot_psi[allowed], s=20, c=[(0.10, 0.35, 0.75)], marker="o")
    format_rama_axes(ax, title)
    fig.tight_layout()
    fig.savefig(allowed_path, dpi=180)
    plt.close(fig)
    return energy_path, allowed_path


def format_rama_axes(ax, title: str) -> None:
    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks(np.arange(-180, 181, 60))
    ax.set_yticks(np.arange(-180, 181, 60))
    ax.set_xlabel(r"$\phi$")
    ax.set_ylabel(r"$\psi$")
    ax.set_title(title)


def build_rama_tables(rama_dir: Path, out_dir: Path | None = None, make_plots: bool = True) -> list[Path]:
    rama_dir = Path(rama_dir)
    out_dir = Path(out_dir) if out_dir is not None else rama_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    outputs: list[Path] = []
    for template in TEMPLATES:
        for is_prepro in (False, True):
            spec = rama_spec(template, is_prepro)
            entry = read_rosetta_rama_table(rama_dir, spec)
            outputs.append(write_table(entry, out_dir))
            if make_plots:
                outputs.extend(plot_rama_maps(entry, out_dir))
    return outputs


def main() -> None:
    default_rama_dir = repo_root() / "assets" / "v1" / "RamaMap"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rama-dir", type=Path, default=default_rama_dir, help="Directory containing Rama source tables")
    parser.add_argument("--out-dir", type=Path, default=None, help="Output directory for generated tables and plots")
    parser.add_argument("--no-plots", action="store_true", help="Generate tables only")
    args = parser.parse_args()

    outputs = build_rama_tables(args.rama_dir, args.out_dir, make_plots=not args.no_plots)
    n_tables = sum(1 for path in outputs if path.suffix == ".table")
    n_png = sum(1 for path in outputs if path.suffix == ".png")
    print(f"Wrote {n_tables} Rama tables and {n_png} Rama plots")


if __name__ == "__main__":
    main()
