#!/usr/bin/env python3
"""Create one complex-PDB perturbation config per high-Pnear design."""

from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path


RESIDUE_ALIASES = {"CYX": "CYS"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pnear-values", type=Path, required=True)
    parser.add_argument("--design-dir", type=Path, required=True)
    parser.add_argument("--base-config", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--threshold", type=float, default=0.3)
    parser.add_argument("--design-column", default="folder")
    parser.add_argument("--pnear-column", default="Pnear")
    parser.add_argument("--num-trajectories", type=int)
    parser.add_argument("--steps", type=int, default=10000)
    parser.add_argument("--initial-torsion-perturb", type=float, default=10.0)
    parser.add_argument("--phi-psi-k0", type=float, default=10.0)
    parser.add_argument("--rmsd-weight", type=float, default=300.0)
    parser.add_argument("--rmsd-cutoff", type=float, default=2.0)
    parser.add_argument("--mpi-ranks", type=int, default=128)
    parser.add_argument("--write-trajectory", action="store_true")
    return parser.parse_args()


def selected_designs(
    path: Path, design_column: str, pnear_column: str, threshold: float
) -> list[tuple[str, float]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if (
            reader.fieldnames is None
            or design_column not in reader.fieldnames
            or pnear_column not in reader.fieldnames
        ):
            raise ValueError(
                f"{path} must contain {design_column!r} and {pnear_column!r} columns"
            )
        selected = []
        for row in reader:
            pnear = float(row[pnear_column])
            if pnear > threshold:
                design = row[design_column]
                if design.endswith("_Pnear"):
                    design = design[: -len("_Pnear")]
                selected.append((design, pnear))
    return selected


def peptide_sequence(path: Path, chain: str) -> list[str]:
    residues: list[tuple[tuple[str, str], str]] = []
    seen: set[tuple[str, str]] = set()
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("ENDMDL"):
                break
            if not (line.startswith("ATOM  ") or line.startswith("HETATM")) or len(line) < 27:
                continue
            if line[21:22].strip() != chain:
                continue
            altloc = line[16:17]
            if altloc not in {" ", "A"}:
                continue
            key = (line[22:26], line[26:27])
            if key in seen:
                continue
            seen.add(key)
            name = line[17:20].strip().upper()
            residues.append((key, RESIDUE_ALIASES.get(name, name)))
    if not residues:
        raise ValueError(f"No residues found in chain {chain!r} of {path}")
    return [name for _, name in residues]


def config_path(path: Path, config_dir: Path) -> str:
    return os.path.relpath(path.resolve(), config_dir.resolve())


def main() -> None:
    args = parse_args()
    if args.steps < 1 or args.mpi_ranks < 1:
        raise ValueError("--steps and --mpi-ranks must be positive")

    with args.base_config.open(encoding="utf-8") as handle:
        base = json.load(handle)
    if "target_binding" not in base:
        raise ValueError("--base-config must contain target_binding")
    if "enabled" in base["target_binding"]:
        raise ValueError("target_binding.enabled is obsolete; presence enables target scoring")
    if "placement" in base["target_binding"]:
        raise ValueError("perturbation base configs must not contain target_binding.placement")
    if "target_pdb" in base["target_binding"]:
        raise ValueError(
            "perturbation target_binding.target_pdb is obsolete; "
            "chain A of perturbation.native_pdb is used"
        )
    if "native_pdb" in base:
        raise ValueError("top-level native_pdb is obsolete; use perturbation.native_pdb")

    designs = selected_designs(
        args.pnear_values, args.design_column, args.pnear_column, args.threshold
    )
    if not designs:
        raise ValueError(f"No designs have {args.pnear_column} > {args.threshold}")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.run_dir.mkdir(parents=True, exist_ok=True)
    trajectory_count = args.num_trajectories or int(base.get("num_trajectories", 10))
    if trajectory_count < 1:
        raise ValueError("--num-trajectories must be positive")

    manifest_rows = []
    commands = ["#!/bin/bash", "set -euo pipefail", ""]
    for design, pnear in designs:
        native_pdb = args.design_dir / f"{design}.pdb"
        if not native_pdb.is_file():
            raise FileNotFoundError(f"Missing design PDB: {native_pdb}")
        source_sequence = peptide_sequence(native_pdb, "B")
        sequence = list(base.get("sequence", source_sequence))
        if len(sequence) != len(source_sequence):
            raise ValueError(
                f"{native_pdb}: base sequence has {len(sequence)} residues but source has "
                f"{len(source_sequence)}"
            )
        config = json.loads(json.dumps(base))
        config["mode"] = "native_perturbation"
        config["sequence"] = sequence
        config["outdir"] = str((args.run_dir / design).resolve())
        config["num_trajectories"] = trajectory_count
        config["steps"] = args.steps
        config["write_trajectory"] = args.write_trajectory
        config.setdefault("schedule", {})["phi_psi_k0"] = args.phi_psi_k0
        config["perturbation"] = {
            "native_pdb": config_path(native_pdb, args.out_dir),
            "initial_torsion_perturb": args.initial_torsion_perturb,
            "rmsd": {"weight": args.rmsd_weight, "maximum": args.rmsd_cutoff},
        }

        output_config = args.out_dir / f"{design}.json"
        with output_config.open("w", encoding="utf-8") as handle:
            json.dump(config, handle, indent=2)
            handle.write("\n")
        commands.append(
            f'mpirun -n {args.mpi_ranks} ./build/cyclicchamp_sampler '
            f'--config "{output_config.resolve()}" --assets assets/v1'
        )
        manifest_rows.append(
            {
                "design": design,
                "pnear": format(pnear, ".17g"),
                "sequence": " ".join(sequence),
                "config": str(output_config.resolve()),
                "native_pdb": str(native_pdb.resolve()),
                "target_chain": "A",
                "design_chain": "B",
                "outdir": config["outdir"],
            }
        )

    manifest = args.out_dir / "selected_designs.tsv"
    with manifest.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=manifest_rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest_rows)
    run_script = args.out_dir / "run_all.sh"
    run_script.write_text("\n".join(commands) + "\n", encoding="utf-8")
    run_script.chmod(0o755)
    print(f"selected {len(designs)} designs with {args.pnear_column} > {args.threshold}")
    print(f"wrote configs and manifest to {args.out_dir}")


if __name__ == "__main__":
    main()
