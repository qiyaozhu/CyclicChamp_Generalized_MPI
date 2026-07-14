# CyclicChamp MPI C++ Sampler

C++20/MPI cyclic or linear peptide backbone sampler.
The v1 executable distributes independent trajectories across MPI ranks with
rank-independent trajectory seeds.

## Build

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

## Run

```bash
mpirun -n 4 ./build/cyclicchamp_sampler \
  --config configs/gly_example.json \
  --assets assets/v1 \
  --outdir run_output \
  --seed 1234 \
  --num-trajectories 20 \
  --steps 10000
```

Outputs:

- `results.csv`: one row per successful trajectory
- `run_manifest.json`: reproducibility metadata
- `SA000001_best.pdb` style files for successful trajectories when `write_pdb`
  is true
- `RMSD000001_best.pdb` style files for successful perturbation trajectories
  when `perturbation.enabled` and `write_pdb` are true

## Input JSON Options

Residue positions and disulfide pairs are 1-based for compatibility with the
MATLAB input style. Most options can be omitted and will use the defaults below.
The CLI options `--outdir`, `--seed`, `--num-trajectories`, `--steps`, and
`--assets` override the JSON values.

### Sequence And Topology

| Key | Default | Description |
| --- | --- | --- |
| `sequence` | `["GLY","GLY","GLY","GLY","GLY","GLY","GLY"]` | Residue names as a string or array of 3-letter names. Use base/L residue names plus `d_positions` for D residues. |
| `d_positions` | `[]` | 1-based D-residue positions. May be one integer or an array. |
| `n_methyl_positions` | `[]` | 1-based N-methyl positions. Use `SAR` directly for N-methyl glycine. |
| `backbone_fallback` | `{}` | Mapping for noncanonical residues to canonical backbone templates, for example `{"BMT":"THR","LMA":"ALA"}`. |
| `cyclization.type` | `"amide"` | `"amide"`, `"thioether"`, or `"none"`. `"linear"` is accepted as an alias for `"none"`. |
| `cyclization.thioether_res` | `null` | 1-based thioether cysteine position. If omitted for thioether, defaults to the C-terminal residue. v1 requires the C-terminal residue to be `CYS`/`DCYS`. |
| `disulfides` | `[]` | Array of 1-based residue pairs, for example `[[2,7]]`. |

### Run Control And Output

| Key | Default | Description |
| --- | --- | --- |
| `num_trajectories` | `10` | Number of independent trajectories. |
| `steps` | `10000` | Simulated annealing steps per trajectory. |
| `outdir` | `"Backbones_generalized"` | Output directory. |
| `seed` | `null` | If omitted or `null`, rank 0 chooses a time-based seed. Each trajectory seed is derived from this global seed and trajectory id. |
| `write_pdb` | `true` | Write the best PDB for each successful trajectory. |
| `verbose` | `true` | Print trajectory progress and candidate status to stderr. |
| `native_pdb` | `""` | Optional native/reference PDB for RMSD reporting. Empty string disables native RMSD. |
| `asset_dir` | `"assets/v1"` | Runtime asset directory. The CLI flag is `--assets`. |

### Native Perturbation RMSD Search

If `perturbation.enabled` is true, the executable runs the normal energy
trajectories and then an additional RMSD-focused trajectory set. This mode
requires `native_pdb`. Initial states are made from native phi/psi torsions
with bounded random perturbations; native omegas are clamped into the current
allowed cis/trans ranges and are not randomly perturbed initially.
All JSON angle settings in this section are in degrees.

| Key | Default | Description |
| --- | --- | --- |
| `perturbation.enabled` | `false` | Enable the additional native-perturbation RMSD search. |
| `perturbation.num_trajectories` | `null` | If omitted, uses `num_trajectories`. |
| `perturbation.steps` | `10000` | SA steps per RMSD trajectory. CLI `--steps` only overrides the energy trajectory step count. |
| `perturbation.initial_torsion_perturb` | `10` | Initial random perturbation range for phi/psi in degrees. Perturbed phi/psi must remain Rama-allowed. |
| `perturbation.phi_psi_k0` | `10` | Initial phi/psi move radius in degrees for RMSD trajectories. |
| `perturbation.rmsd_weight` | `300.0` | RMSD term weight in RMSD-mode total score. |
| `perturbation.rmsd_criteria` | `1.0` | Maximum native RMSD in angstroms for RMSD-mode candidates. |

### Rama And Proposal Settings

| Key | Default | Description |
| --- | --- | --- |
| `rama_cutoff` | `12.0` | Allowed-bin energy cutoff for ordinary residues during initialization/proposals. |
| `rama_cutoff_methyl` | `4.0` | Allowed-bin energy cutoff for N-methyl alpha residues (`NALA`/`DNALA`) during initialization/proposals. |
| `ramp0` | `1.0` | Initial ramp multiplier used by ramped score terms. |

Changing `rama_cutoff` or `rama_cutoff_methyl` does not require regenerating
`assets/v1`; runtime derives active allowed maps from raw Rama scores in the
asset tables. Rama score output/criteria are separate from allowed-bin cutoffs.

### Score Weights

Score columns in `results.csv` are raw term values. These weights are applied
only to `total`. The `mode` column is `energy` for standard trajectories and
`rmsd` for native-perturbation trajectories. The `rmsd` column is the raw native
RMSD term used by RMSD-mode scoring.

| Key | Default | Description |
| --- | --- | --- |
| `weights.cyc` | `10.0` | Cyclization closure weight. Ignored when `cyclization.type` is `"none"`. Set to `0` to disable closure scoring/criteria for cyclic runs. |
| `weights.rep` | `0.55` | Repulsive energy weight. Set to `0` to disable repulsion scoring/criteria. |
| `weights.hbond` | `null` | Runtime default: `5.0` with disulfides, `15.0` for thioether, otherwise `10.0`. Set to `0` to disable hbond scoring and force `criteria.hbond_count = 0`. |
| `weights.rama` | `0.2` | RamaPrePro energy weight. Set to `0` to disable Rama scoring/criteria. |
| `weights.omega` | `0.4` | Omega torsion energy weight. |
| `weights.thioether_dihedral` | `1.0` | Thioether dihedral potential weight. Used only for thioether cyclization. |
| `weights.disulfide` | `12.0` | Disulfide geometry weight. Used only when `disulfides` is non-empty. Set to `0` to disable disulfide scoring/criteria. |

Perturbation trajectories use `weights.cyc`, `weights.rep`, `weights.omega`,
`weights.thioether_dihedral`, `weights.disulfide`, and
`perturbation.rmsd_weight`. They do not include hbond or Rama terms in
`total`.

### Annealing Schedule

All JSON angle move radii in this section are in degrees.

| Key | Default | Description |
| --- | --- | --- |
| `schedule.t0` | `null` | Runtime default: `weights.cyc*t0_coeff.cyc + weights.rep*t0_coeff.rep*n_res + weights.hbond*t0_coeff.hbond + weights.rama*t0_coeff.rama*n_res`. |
| `schedule.c` | `60.0` | Temperature decay factor. |
| `schedule.b` | `20.0` | Move-radius decay factor. |
| `schedule.phi_psi_k0` | `20` | Initial phi/psi move radius in degrees. |
| `schedule.omega_k0` | `3` | Initial omega proposal threshold in degrees. |
| `schedule.omega_nsub_k0` | `5` | Initial omega threshold in degrees for N-substituted peptide bonds. |
| `schedule.thioether_chi_k0` | `null` | Initial thioether chi move threshold in degrees. If omitted, uses `schedule.phi_psi_k0`. |
| `schedule.t0_coeff.cyc` | `2.0` | Coefficient for default `schedule.t0`. |
| `schedule.t0_coeff.rep` | `5.0` | Coefficient for default `schedule.t0`. |
| `schedule.t0_coeff.hbond` | `2.0` | Coefficient for default `schedule.t0`. |
| `schedule.t0_coeff.rama` | `3.0` | Coefficient for default `schedule.t0`. |

### Hydrogen Bond And Thioether Closure

| Key | Default | Description |
| --- | --- | --- |
| `hbond.penalty` | `2.0` | Penalty applied in the hbond score expression. |
| `hbond.reward` | `2.0` | Reward applied in the hbond score expression. |
| `thioether_closure.w_S` | `3.0` | Closure weight for thioether sulfur matching. |
| `thioether_closure.w_CP2` | `1.0` | Closure weight for thioether linker `CP2` matching. |
| `thioether_closure.w_CO` | `1.0` | Closure weight for thioether linker `CO` matching. |

### Candidate Criteria

Criteria decide whether an accepted state can be saved as a successful
candidate. Disabled score weights relax their matching criteria automatically.

| Key | Default | Description |
| --- | --- | --- |
| `criteria.cyc` | `1.0` | Maximum raw closure score. Ignored when `cyclization.type` is `"none"`. |
| `criteria.rep_factor` | `4.0` | Maximum raw repulsion is `rep_factor * n_res`. |
| `criteria.rama_factor` | `4.0` | Maximum raw Rama score is `rama_factor * n_res`. |
| `criteria.hbond_count` | `null` | Runtime default: `max(round(num_donor_h / 3) - num_disulfides, 0)`. If hbond weight is `0`, this becomes `0`. |
| `criteria.oversat` | `0.0` | Maximum hbond oversaturation. |
| `criteria.disulfide` | `null` | Runtime default: infinity without disulfides, `-6.0` with disulfides. |

## Assets

Runtime assets live under `assets/v1` and are committed with the repo. Cluster
runs only need the C++ executable, MPI, and this asset directory.

- `RamaMap`: Rama source text files, generated portable tables, and diagnostic
  plots.
- `OmegaMap`: phi/psi-dependent omega tables.
- `Residue_types`: residue params, patches, and atom metadata.
- `disulfide_thioether`: disulfide histogram/spline data and thioether
  potential data.

Regenerate Rama tables and plots with:

```bash
python3 tools/build_rama_tables.py --rama-dir assets/v1/RamaMap
```

Export a fresh portable asset tree with:

```bash
python3 tools/export_assets.py assets/v1 /tmp/cyclicchamp_assets_v1
```

Use a fresh destination directory. The exporter rebuilds Rama tables without
plots, rebuilds the disulfide spline table from histogram text files, and copies
the other committed asset files. Python asset tools use `numpy` and `scipy`;
Rama plot generation also uses `matplotlib`. The sampler runtime does not.
