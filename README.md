# CyclicChamp Generalized MPI

CyclicChamp samples cyclic-peptide backbones with a single full-chain Metropolis engine. Each invocation selects exactly one backbone workflow through the required top-level `mode`. Target binding is optional and is enabled by adding `target_binding`.

## Build and run

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
mpirun -n 16 ./build/cyclicchamp_sampler --config configs/thioether_example.json
```

Paths written in JSON are resolved relative to that JSON file. CLI paths such as `--outdir` and `--assets` are resolved relative to the invoking directory.

Use `--validate-config` to parse, resolve paths, validate referenced structures, and exit without trajectories. Use `--print-resolved-config` to print the canonical effective JSON and exit. The ordinary overrides `--num-trajectories`, `--steps`, `--seed`, `--outdir`, and `--assets` apply identically in every mode.

## Mode matrix

| `mode` | Native source | Initialization | Omegas | Target pose |
|---|---|---|---|---|
| `de_novo` | none | random internal torsions | bounded cis/trans proposals | optional placement when `target_binding.placement` is present |
| `native_perturbation` | native thioether or amide peptide | exact source torsions, then configured random phi/psi perturbation | exact extraction and unconstrained wrapped proposals | preserved when target-bound |
| `amide_to_thioether_perturbation` | amide source with one extra residue | mapped thioether torsions, rebuilt only by the ideal internal builder | exact mapped extraction and unconstrained wrapped proposals | preserved when target-bound |

Every mode uses the same applicable closure, repulsion, H-bond, Rama, omega, thioether, and disulfide objectives and one criteria evaluator. Perturbation does not perform rigid-body placement or rigid-body SA moves. `target_binding.placement` is therefore accepted only for target-bound `de_novo`.

## Minimal de novo example

```json
{
  "mode": "de_novo",
  "sequence": ["ALA", "PRO", "GLY", "ALA", "GLY", "CYS"],
  "cyclization": {"type": "thioether", "thioether_res": 6},
  "num_trajectories": 100,
  "steps": 10000,
  "asset_dir": "../assets/v1",
  "outdir": "run_de_novo"
}
```

For target-bound de novo, add `target_binding`. Add its `placement` object only when rigid placement should be optimized before full-chain SA.

## Minimal native perturbation example

```json
{
  "mode": "native_perturbation",
  "sequence": ["TRP", "ALA", "ALA", "ALA", "ALA", "CYS"],
  "cyclization": {"type": "thioether", "thioether_res": 6},
  "num_trajectories": 100,
  "steps": 10000,
  "schedule": {"phi_psi_k0": 10},
  "perturbation": {
    "native_pdb": "native_design.pdb",
    "initial_torsion_perturb": 10,
    "rmsd": {"weight": 300, "maximum": 2.0}
  },
  "asset_dir": "../assets/v1",
  "outdir": "run_native_perturbation"
}
```

Omit `perturbation.rmsd` to disable RMSD calculation, weighting, and acceptance filtering. The `results.csv` RMSD value is then `nan`. A calculated RMSD equal to `maximum` passes; only `rmsd > maximum` fails.

## Minimal amide-to-thioether example

```json
{
  "mode": "amide_to_thioether_perturbation",
  "sequence": ["TRP", "ALA", "ALA", "ALA", "ALA", "CYS"],
  "cyclization": {"type": "thioether", "thioether_res": 6},
  "num_trajectories": 100,
  "steps": 10000,
  "schedule": {"phi_psi_k0": 10},
  "perturbation": {
    "native_pdb": "bound_amide_complex.pdb",
    "initial_torsion_perturb": 10,
    "rmsd": {"weight": 300, "maximum": 2.0}
  },
  "target_binding": {
    "target_residues": [{"chain": "A", "residue": 35}],
    "criteria": {
      "required_contact_fraction": 0.7,
      "contact_strength_threshold": 0.7
    }
  },
  "asset_dir": "../assets/v1",
  "outdir": "run_amide_to_thioether"
}
```

For both perturbation modes, `perturbation.native_pdb` is the only structure
input. The peptide to perturb must be chain B. When `target_binding` is present,
the target must be chain A of that same PDB; only chain A is used to construct
the target grid. `target_binding.target_pdb` and `perturbation.native_chain` are
therefore invalid in perturbation configurations.

For an `N`-residue thioether model, the mapped source must contain `N+1` residues. Source residues `1..N-1` map normally; source `N/CA/C` at residue `N` map to terminal CYS `N/CA/CB`; source residue `N+1` `N/CA/C/O` map to `SG/CP2/CO/OP1`. These coordinates are used only to extract the complete starting torsion state. All candidates are rebuilt by `build_general_coordinates`. RMSD uses source residues `1..N-1` backbone `N/CA/C/O` atoms.

## Target binding

The presence of `target_binding` enables target scoring. A nonempty
`target_residues` list is always required. Target-bound `de_novo` also requires
`target_binding.target_pdb`; perturbation modes instead use chain A of
`perturbation.native_pdb`. Final contact acceptance belongs only in:

```json
"criteria": {
  "required_contact_fraction": 0.7,
  "contact_strength_threshold": 0.7
}
```

Grid and reward settings remain under `target_binding.grid` and `target_binding.reward`. For de novo placement, placement-specific contact settings use the same names under `target_binding.placement.criteria`.

## Ready-to-run 100-trajectory examples

| Example | Mode | Description |
|---|---|---|
| `configs/example_de_novo_cyclosporine.json` | `de_novo` | Cyclosporine backbone sampling without target binding |
| `configs/example_de_novo_pdl1.json` | `de_novo` | `TRP-(ALA)10-CYS` sampling with PDL1 placement and target scoring |
| `configs/example_native_perturbation_pdl1.json` | `native_perturbation` | Perturbation of the highest-Pnear design, `SA013521_best_0001` from CA8p5 |
| `configs/example_amide_to_thioether_perturbation_pdl1_boltzgen.json` | `amide_to_thioether_perturbation` | BoltzGen rank-1 amide-to-thioether perturbation in its bound PDL1 pose |

Each example uses 100 trajectories and 10,000 steps. From the repository root:

```bash
mpirun -n 16 ./build/cyclicchamp_sampler --config configs/example_de_novo_cyclosporine.json
mpirun -n 16 ./build/cyclicchamp_sampler --config configs/example_de_novo_pdl1.json
mpirun -n 16 ./build/cyclicchamp_sampler --config configs/example_native_perturbation_pdl1.json
mpirun -n 16 ./build/cyclicchamp_sampler --config configs/example_amide_to_thioether_perturbation_pdl1_boltzgen.json
```

## Outputs

Each run writes a canonical `run_manifest.json` and `results.csv`. The CSV preserves the existing score columns and appends `mode`. Inapplicable floating values are `nan`; inapplicable integer placement-stage fields are empty. Accepted de novo structures use `SA...` filenames, while both perturbation workflows use `PERT...` filenames.

The standalone grid tool uses the same config and path logic:

```bash
mpirun -n 4 ./build/cyclicchamp_target_grid --config target_config.json
```

## Tests

```bash
ctest --test-dir build --output-on-failure
```

The active examples are in `configs/`. The Pnear and BoltzGen preparation scripts emit only this canonical schema; obsolete enable flags, nested run controls, fixed Cartesian residues, and legacy RMSD fields are rejected.
