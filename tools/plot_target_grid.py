#!/usr/bin/env python3
"""Plot CyclicChamp target grids and build an interactive PyMOL bundle."""

from __future__ import annotations

import argparse
import dataclasses
import json
import pathlib
import struct
import subprocess
from typing import BinaryIO

import matplotlib.pyplot as plt
import numpy as np


@dataclasses.dataclass
class Grid:
    edge_min: np.ndarray
    edge_max: np.ndarray
    translation: np.ndarray
    spacing: float
    boundary_margin: float
    boundary_edge_penalty: float
    dimensions: tuple[int, int, int]
    probes: list[tuple[float, float]]
    target_residues: list[tuple[str, int, str]]
    target_ca: np.ndarray
    values: np.ndarray


@dataclasses.dataclass(frozen=True)
class ProbeChannel:
    """One distinct peptide LJ probe stored in the target-grid cache."""

    index: int
    label: str
    aliases: tuple[str, ...]
    radius: float
    well_depth: float


@dataclasses.dataclass(frozen=True)
class RewardSettings:
    """Parameters used by the runtime direct C-alpha reward calculation."""

    radius: float = 6.0
    sigma: float = 2.0
    saturation_scale: float = 1.0
    gate_center: float = 1.0
    gate_width: float = 0.5


# Prefer the atom names that appear in backbone models and PyMOL controls.
PROBE_LABEL_PRIORITY = (
    "CAbb",
    "CObb",
    "Nbb",
    "OCbb",
    "HNbb",
    "Hapo",
    "OOC",
    "SH1",
)


def read_exact(handle: BinaryIO, count: int) -> bytes:
    data = handle.read(count)
    if len(data) != count:
        raise ValueError("truncated ccgrid file")
    return data


def read_u32(handle: BinaryIO) -> int:
    return struct.unpack("<I", read_exact(handle, 4))[0]


def read_i32(handle: BinaryIO) -> int:
    return struct.unpack("<i", read_exact(handle, 4))[0]


def read_u64(handle: BinaryIO) -> int:
    return struct.unpack("<Q", read_exact(handle, 8))[0]


def read_f64(handle: BinaryIO) -> float:
    return struct.unpack("<d", read_exact(handle, 8))[0]


def read_string(handle: BinaryIO) -> str:
    return read_exact(handle, read_u32(handle)).decode("utf-8")


def read_vec3(handle: BinaryIO) -> np.ndarray:
    return np.asarray(struct.unpack("<3d", read_exact(handle, 24)), dtype=float)


def skip_target_atom(handle: BinaryIO, schema: int) -> None:
    read_i32(handle)
    if schema == 1:
        for _ in range(3):
            read_string(handle)
        read_i32(handle)
        for _ in range(3):
            read_string(handle)
        read_exact(handle, 48)
        return
    for _ in range(5):  # record, atom, altloc, residue, chain
        read_string(handle)
    read_i32(handle)
    for _ in range(2):  # insertion code, original element
        read_string(handle)
    read_exact(handle, 16)  # occupancy, B-factor
    read_string(handle)  # LJ kind
    read_exact(handle, 48)  # coordinate and three LJ/scaling values


def read_grid(path: pathlib.Path) -> Grid:
    with path.open("rb") as handle:
        if read_exact(handle, 8) != b"CCGRID1\0":
            raise ValueError("not a CYCLICCHAMP ccgrid file")
        schema = read_u32(handle)
        if schema not in (1, 2):
            raise ValueError("unsupported ccgrid schema")
        read_u64(handle)  # cache key
        read_u64(handle)  # source hash
        edge_min = read_vec3(handle)
        edge_max = read_vec3(handle)
        translation = read_vec3(handle)
        spacing = read_f64(handle)
        boundary_margin = read_f64(handle)
        boundary_edge_penalty = read_f64(handle)
        nx, ny, nz = read_u32(handle), read_u32(handle), read_u32(handle)
        probe_count = read_u32(handle)
        atom_count = read_u32(handle)
        target_count = read_u32(handle)
        ca_count = read_u32(handle)
        warning_count = read_u32(handle)
        value_count = read_u64(handle)
        probes = [(read_f64(handle), read_f64(handle)) for _ in range(probe_count)]
        for _ in range(atom_count):
            skip_target_atom(handle, schema)
        target_residues = [
            (read_string(handle), read_i32(handle), read_string(handle))
            for _ in range(target_count)
        ]
        target_ca = np.asarray([read_vec3(handle) for _ in range(ca_count)])
        for _ in range(warning_count):
            read_string(handle)
        expected = probe_count * nx * ny * nz
        if value_count != expected:
            raise ValueError(f"ccgrid payload has {value_count} values; expected {expected}")
        values = np.frombuffer(read_exact(handle, value_count * 4), dtype="<f4").copy()
        read_exact(handle, 8)  # checksum; C++ validates it when loading
        if handle.read(1):
            raise ValueError("trailing ccgrid data")
    return Grid(
        edge_min=edge_min,
        edge_max=edge_max,
        translation=translation,
        spacing=spacing,
        boundary_margin=boundary_margin,
        boundary_edge_penalty=boundary_edge_penalty,
        dimensions=(nx, ny, nz),
        probes=probes,
        target_residues=target_residues,
        target_ca=target_ca,
        values=values.reshape((probe_count, nz, ny, nx)),
    )


def atom_property(asset_dir: pathlib.Path, name: str) -> tuple[float, float]:
    properties = atom_properties(asset_dir)
    try:
        return properties[name]
    except KeyError as error:
        path = asset_dir / "Residue_types" / "atom_properties.txt"
        raise ValueError(f"atom type {name!r} not found in {path}") from error


def atom_properties(asset_dir: pathlib.Path) -> dict[str, tuple[float, float]]:
    """Read Rosetta LJ radius/well-depth pairs from the committed asset file."""
    path = asset_dir / "Residue_types" / "atom_properties.txt"
    properties: dict[str, tuple[float, float]] = {}
    for line in path.read_text().splitlines():
        fields = line.split()
        if len(fields) < 4 or fields[0] == "NAME" or fields[0].startswith("#"):
            continue
        try:
            properties[fields[0]] = (float(fields[2]), float(fields[3]))
        except ValueError:
            # A few source lines lack whitespace before a negative LK value,
            # but the LJ fields parsed above remain well formed.
            continue
    return properties


def describe_probe_channels(grid: Grid, asset_dir: pathlib.Path) -> list[ProbeChannel]:
    """Assign stable, human-readable atom-type labels to cached LJ probes."""
    properties = atom_properties(asset_dir)
    priority = {name: index for index, name in enumerate(PROBE_LABEL_PRIORITY)}
    channels: list[ProbeChannel] = []
    used_labels: set[str] = set()
    for index, (radius, well_depth) in enumerate(grid.probes):
        aliases = sorted(
            (
                name
                for name, values in properties.items()
                if abs(values[0] - radius) + abs(values[1] - well_depth) <= 1e-8
            ),
            key=lambda name: (priority.get(name, len(priority)), name),
        )
        label = aliases[0] if aliases else f"probe_{index + 1:02d}"
        if label in used_labels:
            label = f"{label}_{index + 1:02d}"
        used_labels.add(label)
        channels.append(
            ProbeChannel(
                index=index,
                label=label,
                aliases=tuple(aliases),
                radius=radius,
                well_depth=well_depth,
            )
        )
    return channels


def read_reward_settings(config_path: pathlib.Path | None) -> RewardSettings:
    if config_path is None:
        return RewardSettings()
    document = json.loads(config_path.read_text())
    reward = document.get("target_binding", {}).get("reward", {})
    settings = RewardSettings(
        radius=float(reward.get("radius", 6.0)),
        sigma=float(reward.get("sigma", 2.0)),
        saturation_scale=float(reward.get("saturation_scale", 1.0)),
        gate_center=float(reward.get("gate_center", 1.0)),
        gate_width=float(reward.get("gate_width", 0.5)),
    )
    if settings.sigma <= 0 or settings.saturation_scale <= 0 or settings.gate_width <= 0:
        raise ValueError("reward sigma, saturation_scale, and gate_width must be positive")
    return settings


def probe_channel(grid: Grid, probe: tuple[float, float]) -> int:
    differences = [abs(radius - probe[0]) + abs(well - probe[1]) for radius, well in grid.probes]
    channel = int(np.argmin(differences))
    if differences[channel] > 1e-8:
        raise ValueError(f"probe {probe} is not present in the cache")
    return channel


def axes_centers(grid: Grid) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    nx, ny, nz = grid.dimensions
    x = grid.edge_min[0] + (np.arange(nx) + 0.5) * grid.spacing
    y = grid.edge_min[1] + (np.arange(ny) + 0.5) * grid.spacing
    z = grid.edge_min[2] + (np.arange(nz) + 0.5) * grid.spacing
    return x, y, z


def single_ca_reward_volume(grid: Grid, ca_channel: int,
                            settings: RewardSettings) -> np.ndarray:
    """Evaluate the runtime reward for one hypothetical peptide CA per cell."""
    x, y, z = axes_centers(grid)
    xx = x[np.newaxis, np.newaxis, :]
    yy = y[np.newaxis, :, np.newaxis]
    zz = z[:, np.newaxis, np.newaxis]

    def axis_wall(values: np.ndarray, lower: float, upper: float) -> np.ndarray:
        return grid.boundary_edge_penalty * (
            np.maximum(0.0, 1.0 + (lower - values) / grid.boundary_margin) ** 2
            + np.maximum(0.0, 1.0 + (values - upper) / grid.boundary_margin) ** 2
        )

    # Grid metadata stores the raw LJ channel; runtime adds the boundary wall
    # when sampling it for reward gating.
    ca_rep = grid.values[ca_channel].astype(np.float64)
    ca_rep = ca_rep + axis_wall(xx, grid.edge_min[0], grid.edge_max[0])
    ca_rep = ca_rep + axis_wall(yy, grid.edge_min[1], grid.edge_max[1])
    ca_rep = ca_rep + axis_wall(zz, grid.edge_min[2], grid.edge_max[2])
    gate = np.where(
        ca_rep <= settings.gate_center,
        1.0,
        np.exp(-(ca_rep - settings.gate_center) / settings.gate_width),
    )

    reward = np.zeros_like(ca_rep)
    for target_ca in grid.target_ca:
        distance = np.sqrt(
            (xx - target_ca[0]) ** 2 + (yy - target_ca[1]) ** 2 + (zz - target_ca[2]) ** 2
        )
        radial = (distance - settings.radius) / settings.sigma
        q_value = np.exp(-0.5 * radial * radial) * gate
        reward += 1.0 - np.exp(-q_value / settings.saturation_scale)
    return reward.astype(np.float32)


def read_pdb_ca(path: pathlib.Path, translation: np.ndarray | None = None) -> np.ndarray:
    coordinates: list[tuple[float, float, float]] = []
    seen: set[tuple[str, int, str]] = set()
    for line in path.read_text().splitlines():
        if line[:6].strip() not in {"ATOM", "HETATM"} or line[12:16].strip() != "CA":
            continue
        if line[16:17] not in {" ", "A"}:
            continue
        key = (line[21:22].strip(), int(line[22:26]), line[26:27].strip())
        if key in seen:
            continue
        seen.add(key)
        coordinates.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    if not coordinates:
        raise ValueError(f"no CA atoms found in {path}")
    result = np.asarray(coordinates)
    return result if translation is None else result - translation


def nearby_points(points: np.ndarray, axis: int, value: float, width: float = 3.0) -> np.ndarray:
    return points[np.abs(points[:, axis] - value) <= width]


def plot_slices(grid: Grid, volume: np.ndarray, reference_ca: np.ndarray,
                output: pathlib.Path, atom_type: str) -> None:
    x, y, z = axes_centers(grid)
    slice_center = reference_ca.mean(axis=0) if reference_ca.size else np.zeros(3)
    ix = int(np.argmin(abs(x - slice_center[0])))
    iy = int(np.argmin(abs(y - slice_center[1])))
    iz = int(np.argmin(abs(z - slice_center[2])))
    transformed = np.log10(1.0 + np.maximum(volume, 0.0))
    vmax = np.log10(26.0)
    levels = np.log10(1.0 + np.asarray([1.0, 5.0, 20.0]))
    target = grid.target_ca

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.3), constrained_layout=True)
    panels = [
        (x, y, transformed[iz, :, :], nearby_points(target, 2, z[iz]), nearby_points(reference_ca, 2, z[iz]),
         (0, 1), f"XY at z={z[iz]:.1f} Å", "x (Å)", "y (Å)"),
        (x, z, transformed[:, iy, :], nearby_points(target, 1, y[iy]), nearby_points(reference_ca, 1, y[iy]),
         (0, 2), f"XZ at y={y[iy]:.1f} Å", "x (Å)", "z (Å)"),
        (y, z, transformed[:, :, ix], nearby_points(target, 0, x[ix]), nearby_points(reference_ca, 0, x[ix]),
         (1, 2), f"YZ at x={x[ix]:.1f} Å", "y (Å)", "z (Å)"),
    ]
    image = None
    for axis, (horizontal, vertical, data, target_near, reference_near, projected_axes,
               title, xlabel, ylabel) in zip(axes, panels):
        image = axis.imshow(
            data,
            origin="lower",
            extent=(horizontal[0], horizontal[-1], vertical[0], vertical[-1]),
            cmap="magma",
            vmin=0.0,
            vmax=vmax,
            interpolation="bilinear",
            aspect="equal",
        )
        axis.contour(horizontal, vertical, data, levels=levels, colors=("#56c8ff", "#ffffff", "#ffb347"),
                     linewidths=(1.4, 1.0, 0.9))
        if len(target_near):
            axis.scatter(target_near[:, projected_axes[0]], target_near[:, projected_axes[1]],
                         s=42, marker="o", facecolor="#2de2a6", edgecolor="black", linewidth=0.6,
                         label="target Cα within 3 Å")
        if len(reference_near):
            axis.scatter(reference_near[:, projected_axes[0]], reference_near[:, projected_axes[1]],
                         s=36, marker="D", facecolor="#3b82f6", edgecolor="white", linewidth=0.6,
                         label="bound peptide Cα within 3 Å")
        axis.axhline(0, color="white", alpha=0.18, linewidth=0.7)
        axis.axvline(0, color="white", alpha=0.18, linewidth=0.7)
        axis.set(title=title, xlabel=xlabel, ylabel=ylabel)
        axis.set_facecolor("#130f18")
    colorbar = fig.colorbar(image, ax=axes, shrink=0.84, pad=0.02)
    ticks = np.log10(1.0 + np.asarray([0.0, 1.0, 5.0, 20.0]))
    colorbar.set_ticks(ticks, labels=["0", "1", "5", "20"])
    colorbar.set_label("raw target repulsion (log color scale)")
    fig.suptitle(f"PD-L1 target-repulsion grid: {atom_type} probe\n"
                 "slices cross the bound-peptide centroid; contours = raw repulsion 1/5/20",
                 fontsize=13)
    fig.savefig(output, dpi=220, facecolor="white")
    plt.close(fig)


def plot_reward_slices(grid: Grid, volume: np.ndarray, reference_ca: np.ndarray,
                       output: pathlib.Path) -> None:
    """Plot the favorable-positive, single-CA reward field on three planes."""
    x, y, z = axes_centers(grid)
    center = reference_ca.mean(axis=0) if reference_ca.size else np.zeros(3)
    ix = int(np.argmin(abs(x - center[0])))
    iy = int(np.argmin(abs(y - center[1])))
    iz = int(np.argmin(abs(z - center[2])))
    vmax = max(2.0, float(np.percentile(volume, 99.5)))
    contour_levels = [level for level in (0.5, 1.0, 2.0) if level < float(volume.max())]
    target = grid.target_ca

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.3), constrained_layout=True)
    panels = [
        (x, y, volume[iz, :, :], nearby_points(target, 2, z[iz]), nearby_points(reference_ca, 2, z[iz]),
         (0, 1), f"XY at z={z[iz]:.1f} Å", "x (Å)", "y (Å)"),
        (x, z, volume[:, iy, :], nearby_points(target, 1, y[iy]), nearby_points(reference_ca, 1, y[iy]),
         (0, 2), f"XZ at y={y[iy]:.1f} Å", "x (Å)", "z (Å)"),
        (y, z, volume[:, :, ix], nearby_points(target, 0, x[ix]), nearby_points(reference_ca, 0, x[ix]),
         (1, 2), f"YZ at x={x[ix]:.1f} Å", "y (Å)", "z (Å)"),
    ]
    image = None
    for axis, (horizontal, vertical, data, target_near, reference_near, projected_axes,
               title, xlabel, ylabel) in zip(axes, panels):
        image = axis.imshow(
            data,
            origin="lower",
            extent=(horizontal[0], horizontal[-1], vertical[0], vertical[-1]),
            cmap="viridis",
            vmin=0.0,
            vmax=vmax,
            interpolation="bilinear",
            aspect="equal",
        )
        if contour_levels:
            axis.contour(horizontal, vertical, data, levels=contour_levels,
                         colors=("#f9e547", "#ff8c42", "#e639a6")[:len(contour_levels)],
                         linewidths=(1.1, 1.3, 1.5)[:len(contour_levels)])
        if len(target_near):
            axis.scatter(target_near[:, projected_axes[0]], target_near[:, projected_axes[1]],
                         s=42, marker="o", facecolor="#2de2a6", edgecolor="black", linewidth=0.6)
        if len(reference_near):
            axis.scatter(reference_near[:, projected_axes[0]], reference_near[:, projected_axes[1]],
                         s=36, marker="D", facecolor="#3b82f6", edgecolor="white", linewidth=0.6)
        axis.set(title=title, xlabel=xlabel, ylabel=ylabel)
        axis.set_facecolor("#130f18")
    colorbar = fig.colorbar(image, ax=axes, shrink=0.84, pad=0.02)
    colorbar.set_label("single-CA target reward strength (higher is favorable)")
    fig.suptitle("PD-L1 target reward field\n"
                 "runtime Gaussian, CAbb soft gate, and independent per-target saturation",
                 fontsize=13)
    fig.savefig(output, dpi=220, facecolor="white")
    plt.close(fig)


def plot_3d_contours(grid: Grid, volume: np.ndarray, protein_ca: np.ndarray,
                     reference_ca: np.ndarray, output: pathlib.Path, atom_type: str,
                     *, contour_levels: tuple[float, ...] = (1.0, 5.0, 20.0),
                     contour_colors: tuple[str, ...] = ("#00bcd4", "#f59e0b", "#dc2626"),
                     title: str | None = None) -> None:
    x, y, z = axes_centers(grid)
    center = reference_ca.mean(axis=0) if reference_ca.size else np.zeros(3)
    ix = int(np.argmin(abs(x - center[0])))
    iy = int(np.argmin(abs(y - center[1])))
    iz = int(np.argmin(abs(z - center[2])))
    levels = [level for level in contour_levels if level < float(volume.max())]
    colors = list(contour_colors[:len(levels)])

    fig = plt.figure(figsize=(10.5, 8.5))
    axis = fig.add_subplot(111, projection="3d")
    axis.plot(protein_ca[:, 0], protein_ca[:, 1], protein_ca[:, 2], color="#6b7280",
              linewidth=1.4, alpha=0.55, label="PD-L1 Cα trace")
    axis.scatter(grid.target_ca[:, 0], grid.target_ca[:, 1], grid.target_ca[:, 2],
                 s=34, color="#10b981", edgecolor="#064e3b", linewidth=0.6, depthshade=False,
                 label="target Cα")
    if reference_ca.size:
        closed = np.vstack([reference_ca, reference_ca[0]])
        axis.plot(closed[:, 0], closed[:, 1], closed[:, 2], color="#2563eb", linewidth=2.4,
                  label="bound 8ALX peptide")
        axis.scatter(reference_ca[:, 0], reference_ca[:, 1], reference_ca[:, 2], color="#60a5fa",
                     edgecolor="white", linewidth=0.5, s=28, depthshade=False)

    def add_plane_contours(horizontal: np.ndarray, vertical: np.ndarray, data: np.ndarray,
                           fixed_axis: str, offset: float) -> None:
        temporary, flat_axis = plt.subplots()
        contour_set = flat_axis.contour(horizontal, vertical, data, levels=levels)
        plt.close(temporary)
        for level_index, segments in enumerate(contour_set.allsegs):
            for vertices in segments:
                if len(vertices) < 2:
                    continue
                if fixed_axis == "z":
                    axis.plot(vertices[:, 0], vertices[:, 1], offset,
                              color=colors[level_index], linewidth=1.1)
                elif fixed_axis == "y":
                    axis.plot(vertices[:, 0], offset, vertices[:, 1],
                              color=colors[level_index], linewidth=1.1)
                else:
                    axis.plot(offset, vertices[:, 0], vertices[:, 1],
                              color=colors[level_index], linewidth=1.1)

    add_plane_contours(x, y, volume[iz, :, :], "z", z[iz])
    add_plane_contours(x, z, volume[:, iy, :], "y", y[iy])
    add_plane_contours(y, z, volume[:, :, ix], "x", x[ix])
    axis.set(xlabel="x (Å)", ylabel="y (Å)", zlabel="z (Å)",
             xlim=(x[0], x[-1]), ylim=(y[0], y[-1]), zlim=(z[0], z[-1]))
    axis.set_box_aspect((np.ptp(x), np.ptp(y), np.ptp(z)))
    axis.view_init(elev=23, azim=-52)
    axis.legend(loc="upper left", frameon=True, fontsize=9)
    axis.set_title(title or f"PD-L1 {atom_type} target-repulsion grid\n"
                   "three non-occluding planes through the bound-peptide centroid; contours 1/5/20")
    fig.savefig(output, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def write_dx(grid: Grid, channel: ProbeChannel, output: pathlib.Path,
             *, original_frame: bool = True) -> None:
    """Write one cache channel as OpenDX with PyMOL-compatible ordering."""
    nx, ny, nz = grid.dimensions
    origin = grid.edge_min + 0.5 * grid.spacing
    if original_frame:
        origin = origin + grid.translation
    volume = grid.values[channel.index]
    # OpenDX uses the last grid index as its fastest-varying dimension.
    ordered = np.transpose(volume, (2, 1, 0)).ravel()
    with output.open("w") as handle:
        handle.write(f"# CyclicChamp probe {channel.label}\n")
        handle.write(f"# aliases {','.join(channel.aliases) if channel.aliases else 'none'}\n")
        handle.write(f"# lj_radius {channel.radius:.12g}\n")
        handle.write(f"# lj_well_depth {channel.well_depth:.12g}\n")
        handle.write(f"# coordinate_frame {'original_pdb' if original_frame else 'centered'}\n")
        handle.write(f"object 1 class gridpositions counts {nx} {ny} {nz}\n")
        handle.write(f"origin {origin[0]:.12g} {origin[1]:.12g} {origin[2]:.12g}\n")
        handle.write(f"delta {grid.spacing:.12g} 0 0\n")
        handle.write(f"delta 0 {grid.spacing:.12g} 0\n")
        handle.write(f"delta 0 0 {grid.spacing:.12g}\n")
        handle.write(f"object 2 class gridconnections counts {nx} {ny} {nz}\n")
        handle.write(f"object 3 class array type float rank 0 items {ordered.size} data follows\n")
        for start in range(0, ordered.size, 3):
            handle.write(" ".join(f"{value:.9g}" for value in ordered[start:start + 3]) + "\n")
        handle.write('attribute "dep" string "positions"\n')
        handle.write('object "target_repulsion" class field\n')
        handle.write('component "positions" value 1\n')
        handle.write('component "connections" value 2\n')
        handle.write('component "data" value 3\n')


def write_reward_dx(grid: Grid, volume: np.ndarray, settings: RewardSettings,
                    output: pathlib.Path) -> None:
    """Write the favorable-positive single-CA reward field in the PDB frame."""
    nx, ny, nz = grid.dimensions
    origin = grid.edge_min + 0.5 * grid.spacing + grid.translation
    ordered = np.transpose(volume, (2, 1, 0)).ravel()
    with output.open("w") as handle:
        handle.write("# CyclicChamp field target_reward_single_ca\n")
        handle.write("# sign favorable_positive\n")
        handle.write(f"# target_count {len(grid.target_ca)}\n")
        handle.write(f"# reward_radius {settings.radius:.12g}\n")
        handle.write(f"# reward_sigma {settings.sigma:.12g}\n")
        handle.write(f"# saturation_scale {settings.saturation_scale:.12g}\n")
        handle.write(f"# gate_center {settings.gate_center:.12g}\n")
        handle.write(f"# gate_width {settings.gate_width:.12g}\n")
        handle.write("# coordinate_frame original_pdb\n")
        handle.write(f"object 1 class gridpositions counts {nx} {ny} {nz}\n")
        handle.write(f"origin {origin[0]:.12g} {origin[1]:.12g} {origin[2]:.12g}\n")
        handle.write(f"delta {grid.spacing:.12g} 0 0\n")
        handle.write(f"delta 0 {grid.spacing:.12g} 0\n")
        handle.write(f"delta 0 0 {grid.spacing:.12g}\n")
        handle.write(f"object 2 class gridconnections counts {nx} {ny} {nz}\n")
        handle.write(f"object 3 class array type float rank 0 items {ordered.size} data follows\n")
        for start in range(0, ordered.size, 3):
            handle.write(" ".join(f"{value:.9g}" for value in ordered[start:start + 3]) + "\n")
        handle.write('attribute "dep" string "positions"\n')
        handle.write('object "target_reward_single_ca" class field\n')
        handle.write('component "positions" value 1\n')
        handle.write('component "connections" value 2\n')
        handle.write('component "data" value 3\n')


def validate_dx_volume(grid: Grid, volume: np.ndarray, path: pathlib.Path) -> None:
    """Verify exported DX dimensions, original-frame origin, and value order."""
    lines = path.read_text().splitlines()
    nx, ny, nz = grid.dimensions
    expected_origin = grid.edge_min + 0.5 * grid.spacing + grid.translation
    if "# coordinate_frame original_pdb" not in lines:
        raise ValueError(f"wrong coordinate-frame metadata in {path}")
    dimensions_line = next(line for line in lines if line.startswith("object 1 class gridpositions"))
    if dimensions_line != f"object 1 class gridpositions counts {nx} {ny} {nz}":
        raise ValueError(f"wrong DX dimensions in {path}")
    origin_line = next(line for line in lines if line.startswith("origin "))
    origin = np.fromstring(origin_line.removeprefix("origin "), sep=" ")
    if origin.size != 3 or not np.allclose(origin, expected_origin, atol=1e-10, rtol=0.0):
        raise ValueError(f"wrong original-frame DX origin in {path}")
    data_start = next(index for index, line in enumerate(lines) if line.endswith("data follows")) + 1
    data_end = next(index for index, line in enumerate(lines[data_start:], data_start)
                    if line.startswith("attribute "))
    exported = np.fromstring(" ".join(lines[data_start:data_end]), sep=" ")
    expected = np.transpose(volume, (2, 1, 0)).ravel()
    if exported.size != expected.size or not np.allclose(exported, expected, atol=1e-7, rtol=1e-7):
        raise ValueError(f"wrong DX payload size or ordering in {path}")


def validate_dx(grid: Grid, channel: ProbeChannel, path: pathlib.Path) -> None:
    lines = path.read_text().splitlines()
    if lines[0] != f"# CyclicChamp probe {channel.label}":
        raise ValueError(f"wrong probe metadata in {path}")
    validate_dx_volume(grid, grid.values[channel.index], path)


def pymol_path(path: pathlib.Path) -> str:
    return '"' + str(path.resolve()).replace("\\", "/").replace('"', '\\"') + '"'


def target_selection(grid: Grid) -> str:
    selections: list[str] = []
    for chain, residue, insertion_code in grid.target_residues:
        chain_expression = f"chain {chain}" if chain else "chain ''"
        selections.append(f"({chain_expression} and resi {residue}{insertion_code})")
    return "pdl1 and (" + " or ".join(selections) + ")"


def write_display_pdb(source: pathlib.Path, output: pathlib.Path) -> None:
    """Copy the first model and retain only blank/A alternate locations."""
    lines: list[str] = []
    in_first_model = True
    saw_model = False
    for line in source.read_text().splitlines():
        record = line[:6].strip()
        if record == "MODEL":
            if saw_model:
                break
            saw_model = True
            in_first_model = True
            continue
        if record == "ENDMDL":
            if saw_model:
                break
            continue
        if not in_first_model:
            continue
        if record in {"ATOM", "HETATM"} and line[16:17] not in {" ", "A"}:
            continue
        if record in {"ATOM", "HETATM", "TER", "CONECT", "CRYST1", "MODRES", "LINK"}:
            lines.append(line)
    lines.append("END")
    output.write_text("\n".join(lines) + "\n")


def channel_object_names(label: str) -> dict[str, str]:
    return {
        "group": f"grid_{label}",
        "map": f"{label}_map",
        "ramp": f"{label}_ramp",
        "local_1": f"{label}_rep_1_local",
        "local_5": f"{label}_rep_5_local",
        "full_1": f"{label}_rep_1_full",
        "xy": f"{label}_slice_XY",
        "xz": f"{label}_slice_XZ",
        "yz": f"{label}_slice_YZ",
    }


def slice_commands(names: dict[str, str], center: np.ndarray) -> list[str]:
    """Create fixed world-axis slices through the reference-peptide centroid."""
    commands = [
        "reset",
        f"origin position=[{center[0]:.8g}, {center[1]:.8g}, {center[2]:.8g}]",
        f"slice_new {names['xy']}, {names['map']}",
        f"set slice_track_camera, 0, {names['xy']}",
        f"set slice_dynamic_grid, 0, {names['xy']}",
        "turn x, 90",
        f"slice_new {names['xz']}, {names['map']}",
        f"set slice_track_camera, 0, {names['xz']}",
        f"set slice_dynamic_grid, 0, {names['xz']}",
        "turn x, -90",
        "turn y, 90",
        f"slice_new {names['yz']}, {names['map']}",
        f"set slice_track_camera, 0, {names['yz']}",
        f"set slice_dynamic_grid, 0, {names['yz']}",
        "reset",
    ]
    for slice_name in (names["xy"], names["xz"], names["yz"]):
        commands.extend(
            [
                f"color {names['ramp']}, {slice_name}",
                f"set transparency, 0.25, {slice_name}",
                f"set two_sided_lighting, 1, {slice_name}",
            ]
        )
    return commands


def write_interactive_pymol_script(
    grid: Grid,
    channels: list[ProbeChannel],
    dx_paths: dict[str, pathlib.Path],
    pdb: pathlib.Path,
    reference_peptide: pathlib.Path,
    reward_dx: pathlib.Path,
    output: pathlib.Path,
    default_label: str,
) -> None:
    center = read_pdb_ca(reference_peptide).mean(axis=0)
    commands = [
        "# Interactive CyclicChamp target-grid session. No rendering or quit commands.",
        "reinitialize",
        f"load {pymol_path(pdb)}, pdl1",
        f"load {pymol_path(reference_peptide)}, bound_peptide",
        "hide everything, all",
        "show cartoon, pdl1",
        "color gray80, pdl1",
        "set cartoon_transparency, 0.35, pdl1",
        f"select target_site, {target_selection(grid)}",
        "show sticks, target_site",
        "show spheres, target_site and name CA",
        "set sphere_scale, 0.42, target_site and name CA",
        "color tv_green, target_site",
        "show sticks, bound_peptide",
        "color marine, bound_peptide",
        "set stick_radius, 0.13, bound_peptide",
        "hide sticks, hydro",
        "hide spheres, hydro",
        "group structures, pdl1 bound_peptide",
        "set mesh_skip, 2",
        "set line_smooth, on",
    ]
    for channel in channels:
        names = channel_object_names(channel.label)
        commands.extend(
            [
                f"load {pymol_path(dx_paths[channel.label])}, {names['map']}",
                f"ramp_new {names['ramp']}, {names['map']}, [0, 1, 5, 20], [white, cyan, orange, red]",
                f"isomesh {names['local_1']}, {names['map']}, 1.0, bound_peptide, 3.0, 1, 6.0",
                f"isomesh {names['local_5']}, {names['map']}, 5.0, bound_peptide, 3.0, 1, 6.0",
                f"isomesh {names['full_1']}, {names['map']}, 1.0",
                f"color cyan, {names['local_1']}",
                f"color orange, {names['local_5']}",
                f"color gray60, {names['full_1']}",
                f"set mesh_width, 0.9, {names['local_1']}",
                f"set mesh_width, 1.2, {names['local_5']}",
                f"set mesh_width, 0.6, {names['full_1']}",
            ]
        )
        commands.extend(slice_commands(names, center))
        members = " ".join(
            names[key]
            for key in ("map", "ramp", "local_1", "local_5", "full_1", "xy", "xz", "yz")
        )
        commands.extend(
            [
                f"group {names['group']}, {members}",
                f"disable {names['ramp']}",
                f"disable {names['full_1']}",
                f"disable {names['xz']}",
                f"disable {names['yz']}",
                f"disable {names['group']}",
            ]
        )
    reward_names = {
        "group": "target_reward",
        "map": "target_reward_map",
        "ramp": "target_reward_ramp",
        "local_1": "target_reward_0_5_local",
        "local_5": "target_reward_1_0_local",
        "full_1": "target_reward_0_5_full",
        "xy": "target_reward_slice_XY",
        "xz": "target_reward_slice_XZ",
        "yz": "target_reward_slice_YZ",
    }
    commands.extend(
        [
            f"load {pymol_path(reward_dx)}, {reward_names['map']}",
            f"ramp_new {reward_names['ramp']}, {reward_names['map']}, "
            "[0, 0.5, 1, 2], [white, lightblue, violet, magenta]",
            f"isomesh {reward_names['local_1']}, {reward_names['map']}, "
            "0.5, bound_peptide, 4.0, 1, 8.0",
            f"isomesh {reward_names['local_5']}, {reward_names['map']}, "
            "1.0, bound_peptide, 4.0, 1, 8.0",
            f"isomesh {reward_names['full_1']}, {reward_names['map']}, 0.5",
            f"color violet, {reward_names['local_1']}",
            f"color magenta, {reward_names['local_5']}",
            f"color gray60, {reward_names['full_1']}",
            f"set mesh_width, 1.0, {reward_names['local_1']}",
            f"set mesh_width, 1.3, {reward_names['local_5']}",
            f"set mesh_width, 0.6, {reward_names['full_1']}",
        ]
    )
    commands.extend(slice_commands(reward_names, center))
    reward_members = " ".join(
        reward_names[key]
        for key in ("map", "ramp", "local_1", "local_5", "full_1", "xy", "xz", "yz")
    )
    commands.extend(
        [
            f"group {reward_names['group']}, {reward_members}",
            f"disable {reward_names['ramp']}",
            f"disable {reward_names['local_1']}",
            f"disable {reward_names['full_1']}",
            f"disable {reward_names['xy']}",
            f"disable {reward_names['xz']}",
            f"disable {reward_names['yz']}",
        ]
    )
    commands.extend(
        [
            f"enable grid_{default_label}",
            "bg_color white",
            "set depth_cue, 0",
            "set ray_opaque_background, on",
            "set antialias, 2",
            "reset",
            "origin bound_peptide",
            "center bound_peptide",
            "zoom bound_peptide, 8",
            "turn x, 89",
            "turn z, -20",
        ]
    )
    output.write_text("\n".join(commands) + "\n")


def write_render_pymol_script(interactive: pathlib.Path, output: pathlib.Path,
                              first_png: pathlib.Path, second_png: pathlib.Path) -> None:
    commands = [
        f"@{interactive.resolve()}",
        "ray 1600, 1200",
        f"png {first_png.resolve()}, dpi=220",
        "turn y, 75",
        "turn x, 18",
        "ray 1600, 1200",
        f"png {second_png.resolve()}, dpi=220",
        "quit",
    ]
    output.write_text("\n".join(commands) + "\n")


def build_pymol_session(interactive: pathlib.Path, session: pathlib.Path,
                        executable: str) -> None:
    subprocess.run(
        [executable, "-cq", str(interactive), "-d", f"save {session}", "-d", "quit"],
        check=True,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", required=True, type=pathlib.Path)
    parser.add_argument("--pdb", required=True, type=pathlib.Path)
    parser.add_argument("--config", type=pathlib.Path,
                        help="JSON config supplying the exact target reward parameters")
    parser.add_argument("--assets", default=pathlib.Path("assets/v1"), type=pathlib.Path)
    parser.add_argument("--outdir", required=True, type=pathlib.Path)
    parser.add_argument("--atom-type", default="CAbb")
    parser.add_argument("--reference-peptide", type=pathlib.Path)
    parser.add_argument("--all-channels", action="store_true",
                        help="export every distinct cached LJ probe channel")
    parser.add_argument("--pymol-session", action="store_true",
                        help="build the interactive PML, render PML, and PSE")
    parser.add_argument("--pymol-executable", default="pymol",
                        help="PyMOL executable used to create the PSE")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    grid = read_grid(args.grid)
    channels = describe_probe_channels(grid, args.assets)
    reward_settings = read_reward_settings(args.config)
    channel_index = probe_channel(grid, atom_property(args.assets, args.atom_type))
    default_channel = channels[channel_index]
    selected_channels = channels if args.all_channels or args.pymol_session else [default_channel]
    volume = grid.values[channel_index]
    ca_channel_index = probe_channel(grid, atom_property(args.assets, "CAbb"))
    reward_volume = single_ca_reward_volume(grid, ca_channel_index, reward_settings)
    protein_ca = read_pdb_ca(args.pdb, grid.translation)
    reference_ca = (read_pdb_ca(args.reference_peptide, grid.translation)
                    if args.reference_peptide else np.empty((0, 3)))
    stem = args.pdb.stem
    slices = args.outdir / f"{stem}_{args.atom_type}_target_rep_slices.png"
    overview = args.outdir / f"{stem}_{args.atom_type}_target_rep_3d.png"
    contours_3d = args.outdir / f"{stem}_{args.atom_type}_target_rep_3d_contours.png"
    reward_slices = args.outdir / f"{stem}_target_reward_slices.png"
    reward_contours_3d = args.outdir / f"{stem}_target_reward_3d_contours.png"
    plot_slices(grid, volume, reference_ca, slices, args.atom_type)
    plot_3d_contours(grid, volume, protein_ca, reference_ca, contours_3d, args.atom_type)
    plot_reward_slices(grid, reward_volume, reference_ca, reward_slices)
    plot_3d_contours(
        grid,
        reward_volume,
        protein_ca,
        reference_ca,
        reward_contours_3d,
        "single-CA target reward",
        contour_levels=(0.5, 1.0, 2.0),
        contour_colors=("#f9e547", "#ff8c42", "#e639a6"),
        title="PD-L1 single-CA target reward field\n"
              "runtime Gaussian, CAbb soft gate, and independent per-target saturation",
    )
    map_dir = args.outdir / f"{stem}_target_grid_maps"
    map_dir.mkdir(exist_ok=True)
    dx_paths: dict[str, pathlib.Path] = {}
    for channel in selected_channels:
        dx = map_dir / f"{stem}_{channel.label}_target_rep_original.dx"
        write_dx(grid, channel, dx, original_frame=True)
        validate_dx(grid, channel, dx)
        dx_paths[channel.label] = dx.resolve()
    reward_dx = map_dir / f"{stem}_CA_target_reward_original.dx"
    write_reward_dx(grid, reward_volume, reward_settings, reward_dx)
    validate_dx_volume(grid, reward_volume, reward_dx)

    if args.pymol_session:
        if not args.reference_peptide:
            raise ValueError("--pymol-session requires --reference-peptide")
        target_display = args.outdir / f"{stem}_target_display.pdb"
        reference_display = args.outdir / f"{stem}_bound_peptide.pdb"
        write_display_pdb(args.pdb, target_display)
        write_display_pdb(args.reference_peptide, reference_display)
        interactive = args.outdir / f"{stem}_target_grid_interactive.pml"
        render = args.outdir / f"{stem}_target_grid_render.pml"
        session = args.outdir / f"{stem}_target_grid.pse"
        first_png = args.outdir / f"{stem}_target_grid_pymol_view1.png"
        second_png = args.outdir / f"{stem}_target_grid_pymol_view2.png"
        write_interactive_pymol_script(
            grid,
            channels,
            dx_paths,
            target_display,
            reference_display,
            reward_dx.resolve(),
            interactive,
            default_channel.label,
        )
        write_render_pymol_script(interactive, render, first_png, second_png)
        build_pymol_session(interactive, session, args.pymol_executable)
        print(f"wrote {interactive}")
        print(f"wrote {render}")
        print(f"wrote {session}")

    print(f"channel={channel_index} probe={grid.probes[channel_index]} dimensions={grid.dimensions}")
    print(f"wrote {slices}")
    print(f"wrote {contours_3d}")
    print(f"wrote {reward_slices}")
    print(f"wrote {reward_contours_3d}")
    print(f"wrote {reward_dx.resolve()} (single-CA target reward; targets={len(grid.target_ca)})")
    for channel in selected_channels:
        aliases = ",".join(channel.aliases) if channel.aliases else "none"
        print(f"wrote {dx_paths[channel.label]} ({channel.label}; aliases={aliases})")


if __name__ == "__main__":
    main()
