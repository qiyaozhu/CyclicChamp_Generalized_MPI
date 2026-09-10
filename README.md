# CyclicChamp Generalized MPI

CyclicChamp generates cyclic-peptide backbones for both standalone sampling and target-bound design. It explores these backbones by running many independent full-chain Metropolis simulated-annealing (SA) trajectories in parallel with MPI. A state is represented by peptide `phi`, `psi`, and `omega` torsions plus any topology-specific linker torsions; every full-chain SA step perturbs the movable torsions, rebuilds Cartesian coordinates with the internal-coordinate builder, and accepts or rejects the new state from a temperature-dependent weighted objective. The objective combines cyclization closure, internal and target steric repulsion, backbone hydrogen bonding, Ramachandran energy, omega energy, thioether dihedral quality, disulfide geometry, target-contact reward, and optional native RMSD, using only the terms applicable to the run. High temperature and larger early moves promote exploration, while cooling and shrinking moves favor refinement. The objective weights guide that search; the final criteria are separate pass/fail thresholds that determine whether a trajectory produced an acceptable design.

In compact form, the objective function to minimize is `E_total = w_cyc E_cyc + w_rep (E_internal_rep + E_target_rep) + w_hbond E_hbond + w_rama E_rama + w_omega E_omega + w_thioether E_thioether + w_disulfide E_disulfide + w_target E_target_reward + w_rmsd RMSD`. Inapplicable terms are omitted.

## Residue and torsion support

The built-in residue palette accepts all 20 standard three-letter L-amino-acid names plus sarcosine (`SAR`). Use 1-based `d_positions` to request D stereochemistry and `n_methyl_positions` to request N-methylation; use `SAR` directly for N-methyl glycine. N-methyl CYS is not supported. If only its N-substituted backbone behavior is needed, use `ALA` at that position and include the position in `n_methyl_positions` as a backbone-level approximation. This approximation has no sulfur and therefore cannot replace a CYS used for thioether cyclization or a disulfide bond. Noncanonical three-letter names can be retained in output while borrowing a supported backbone model through `backbone_fallback`, as shown by `BMT -> THR` and `LMA -> ALA` in the cyclosporine example. CyclicChamp is a backbone sampler: most non-Gly side chains are represented only through their backbone and `CB`, not as full side-chain rotamers.

In `de_novo` mode, `phi/psi` values are initialized from and proposed within residue-specific allowed Ramachandran regions. Ordinary peptide-bond omegas are trans within +/-5 degrees; bonds before Pro may be cis or trans within +/-5 degrees, and bonds before N-substituted residues may be cis or trans within +/-20 degrees. Pro and N-substituted bonds start cis with probability 0.3 and otherwise start trans.

In perturbation modes, the measured source `phi/psi/omega` values are extracted, and the configured initial random perturbation is applied only to `phi/psi` and thioether torsions; source omegas are retained exactly at initialization. During SA, perturbation `phi/psi` and omega proposals are wrapped to `[-180, 180]` degrees but are not restricted to allowed Rama or cis/trans windows. The Rama and omega objective terms and final Rama criterion remain active and guide nonideal native torsions toward favorable regions.

## Workflows

- **De novo peptide generation (`de_novo`)** samples a new backbone from residue-specific torsion distributions with either head-to-tail amide or thioether cyclization. See [`configs/example_de_novo_cyclosporine.json`](configs/example_de_novo_cyclosporine.json) for an amide-cyclized, D- and N-methyl-containing peptide.

- **De novo peptide generation for target binding (`de_novo` plus `target_binding`)** requires a target-protein PDB, a list of target chain/residue identifiers, and the peptide definition. It first docks a middle-chain fragment with mixed torsion, rigid translation, and rigid rotation moves, then completes the chain and runs full-chain SA with peptide, target-repulsion, and target-reward terms active. See [`configs/example_de_novo_pdl1.json`](configs/example_de_novo_pdl1.json).

- **Native perturbation (`native_perturbation`)** starts from a native reference, meaning a supplied peptide structure and, for target-bound work, its reference bound pose. It perturbs the extracted torsions to generate nearby backbone diversity and runs ordinary full-chain SA; the supplied PDL1 top-design example enables a 2.0 Angstrom RMSD cutoff. See [`configs/example_native_perturbation_pdl1.json`](configs/example_native_perturbation_pdl1.json).

- **Amide-to-thioether perturbation (`amide_to_thioether_perturbation`)** is a specialized native perturbation for converting an existing amide-cyclized peptide connection into a thioether linker. Source atoms are mapped only to recover a complete initial thioether torsion state; every candidate is then rebuilt with the ideal internal thioether builder and sampled by full-chain SA. See the top-ranked BoltzGen PDL1 example in [`configs/example_amide_to_thioether_perturbation_pdl1_boltzgen.json`](configs/example_amide_to_thioether_perturbation_pdl1_boltzgen.json).

- **Thioether-to-amide perturbation (`thioether_to_amide_perturbation`)** performs the reverse redesign: it converts a CyclicChamp-format thioether peptide into an amide-cyclized peptide with one additional residue. The terminal CYS and linker atoms supply only the initial amide torsions; candidates are rebuilt with ideal amide geometry and then sampled by full-chain SA. See the 13-alanine PDL1 example in [`configs/example_thioether_to_amide_perturbation_pdl1.json`](configs/example_thioether_to_amide_perturbation_pdl1.json).

| Mode | Required chain-B source | Output topology and length | Target-bound initialization |
|---|---|---|---|
| `de_novo` | none | configured sequence; amide or thioether | mixed fragment docking, then full-chain SA |
| `native_perturbation` | matching native peptide | same configured length and topology | preserve the source complex pose |
| `amide_to_thioether_perturbation` | `N+1`-residue amide peptide | `N`-residue thioether peptide | preserve the source complex pose |
| `thioether_to_amide_perturbation` | `N`-residue CyclicChamp thioether peptide | `N+1`-residue amide peptide | preserve the source complex pose |

All five supplied examples use 100 trajectories and 10,000 full-chain SA steps per trajectory. To inspect an SA trajectory directly, set `write_trajectory` to `true`. CyclicChamp then writes the initialization and accepted states to one multi-model PDB file per trajectory.

## Build and run

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
mpirun -n 16 ./build/cyclicchamp_sampler --config configs/example_de_novo_cyclosporine.json
```

Run any of the other examples by changing the config path:

```bash
mpirun -n 16 ./build/cyclicchamp_sampler --config configs/example_de_novo_pdl1.json
mpirun -n 16 ./build/cyclicchamp_sampler --config configs/example_native_perturbation_pdl1.json
mpirun -n 16 ./build/cyclicchamp_sampler --config configs/example_amide_to_thioether_perturbation_pdl1_boltzgen.json
mpirun -n 16 ./build/cyclicchamp_sampler --config configs/example_thioether_to_amide_perturbation_pdl1.json
```

JSON paths are resolved relative to the JSON file. CLI paths are resolved relative to the directory from which the command is invoked. The CLI overrides `--num-trajectories`, `--steps`, `--seed`, `--outdir`, and `--assets` work identically in every mode.

Use `--validate-config` to resolve and validate a run without launching trajectories. Use `--print-resolved-config` to print the canonical resolved configuration and absolute paths, then exit. Optional mode-specific sections appear when they are configured:

```bash
./build/cyclicchamp_sampler --config configs/example_de_novo_pdl1.json --validate-config
./build/cyclicchamp_sampler --config configs/example_de_novo_pdl1.json --print-resolved-config
```

## How to tune a run

Start with the supplied example closest to the intended workflow, then tune the search budget, objective weights, and move schedule before changing acceptance criteria. As a practical diagnostic, an average full-chain SA acceptance rate near 15% is reasonable. For trajectories that reach full-chain SA, compute it as `sa_accepted_steps / steps`; a very low rate usually indicates moves that are too large or cooling that is too aggressive.

A useful trajectory success rate is roughly 10-40%, where success means `failed_criteria` is empty in `results.csv`. If substantially fewer trajectories pass, inspect the semicolon-separated `failed_criteria` field and the corresponding raw score columns before changing parameters:

| Frequent failure | First controls to inspect |
|---|---|
| `cyc` | `weights.cyc`, `schedule.phi_psi_k0`, `schedule.thioether_chi_k0`, and the closure geometry settings |
| `rep` or `rep_plus_target_rep` | `weights.rep`, move radii, target placement, and target grid placement |
| `rama` | `weights.rama`; for de novo also `rama_cutoff` or `rama_cutoff_methyl` |
| `hbond_count` or `oversat` | `weights.hbond`, and the requested H-bond count |
| `target_contact_fraction` or `placement_target_contact_fraction` | `weights.target_reward`, target reward geometry, placement settings, and selected target residues |
| `rmsd` | `perturbation.initial_torsion_perturb`, `perturbation.rmsd.weight`, and torsion proposal radii |
| `disulfide` | `weights.disulfide`, the specified CYS pair, and overall move radii |

Weights affect Metropolis sampling; criteria do not reject individual SA moves. Criteria select the lowest-energy passing state observed in each trajectory, so loosen them only if the definition of an acceptable design should change. Target reward and placement parameters are intended to be explored for new binding sites, and the perturbation amplitude and move radii are intended to be adjusted for the desired native-neighborhood breadth.

## Essential parameters

The defaults below are the built-in runtime defaults. The example configs write relevant values explicitly and often override these defaults for their systems.

### Run definition and search budget

These are normally chosen first.

| Parameter | Default | What it controls |
|---|---:|---|
| `mode` | required | Selects `de_novo`, `native_perturbation`, `amide_to_thioether_perturbation`, or `thioether_to_amide_perturbation`. |
| `sequence` | 7 GLY | Output peptide sequence as three-letter residue names. In practice, always specify it explicitly. |
| `cyclization.type` | `amide` | Backbone topology: `amide` or `thioether`; `none` is also accepted for noncyclic diagnostics. |
| `cyclization.thioether_res` | none | 1-based thioether CYS position; required for thioether runs. |
| `num_trajectories` | 10 | Number of independent MPI-distributed trajectories. Increase this to improve sampling and to estimate success rate. |
| `steps` | 10,000 | Number of full-chain Metropolis proposals per trajectory. |
| `seed` | generated at run time | Global reproducibility seed; each trajectory receives a deterministic derived seed. |
| `d_positions` | `[]` | 1-based positions using D stereochemistry. Use base/L names in `sequence`, not D residue codes. |
| `n_methyl_positions` | `[]` | 1-based N-methylated positions. Use `SAR` instead for N-methyl glycine. |
| `backbone_fallback` | `{}` | Maps a noncanonical input name to a supported backbone/scoring identity. |
| `disulfides` | `[]` | CYS residue pairs, written as 1-based pairs such as `[[3, 8]]`. |

### SA objective weights

The total objective is the sum of each raw term multiplied by its weight. Target repulsion uses `weights.rep`. Setting an applicable backbone weight to zero disables that term and, where one exists, its corresponding final backbone criterion. Setting `weights.target_reward` to zero disables the final target-contact criterion, but target-bound de novo still applies its placement criteria.

| Parameter | Default | What it controls |
|---|---:|---|
| `weights.cyc` | 10 | Strength of the amide or thioether closure-geometry objective. |
| `weights.rep` | 0.55 | Internal steric repulsion and, when target-bound, peptide-target repulsion. |
| `weights.hbond` | automatic | Backbone H-bond objective: 10 for ordinary amide runs, 15 for thioether runs, or 5 when disulfide pairs are present. Explicitly set it to override this choice. |
| `weights.rama` | 0.2 | Ramachandran energy contribution. It remains active in perturbation modes even though proposals are not confined to the allowed map. |
| `weights.omega` | 0.4 | Peptide-bond omega energy contribution. This is the sole cis/trans-restoring force for unconstrained perturbation omegas. |
| `weights.thioether_dihedral` | 1 | Thioether linker dihedral potential; applicable only to thioether topology. |
| `weights.disulfide` | 12 | Disulfide geometry contribution; applicable only when `disulfides` contains a pair. |
| `weights.target_reward` | 10 | Favorable target-contact reward; applicable only when `target_binding` is present. |
| `perturbation.rmsd.weight` | 300 | Native RMSD contribution; applicable only when the optional `perturbation.rmsd` object is present. |

### Annealing and proposal schedule

At full-chain SA step `s`, temperature follows `T(s) = T0 / (1 + c*s/steps)` and each proposal radius follows `k(s) = k0 / (1 + b*s/steps)`. Larger `T0` or smaller `c` accepts more uphill moves; larger `k0` or smaller `b` makes broader proposals. All angular settings are in degrees in JSON.

| Parameter | Default | What it controls |
|---|---:|---|
| `schedule.t0` | automatic | Initial full-chain SA temperature. When omitted or `null`, it is estimated from the active weights and `schedule.t0_coeff`. |
| `schedule.c` | 60 | Temperature cooling rate. |
| `schedule.b` | 20 | Proposal-radius shrinkage rate. |
| `schedule.phi_psi_k0` | 20 degrees | Initial joint `phi/psi` proposal radius. This is often reduced for tight native perturbation. |
| `schedule.omega_k0` | 3 degrees | Initial omega proposal radius for ordinary and Pro peptide bonds. |
| `schedule.omega_nsub_k0` | 5 degrees | Initial omega proposal radius for N-substituted peptide bonds. |
| `schedule.thioether_chi_k0` | `phi_psi_k0` | Initial proposal radius for each thioether torsion. |
| `schedule.t0_coeff` | `cyc=2`, `rep=5`, `hbond=2`, `rama=3`, `target_reward=2` | Contributions used to estimate automatic `T0`; tune these only when automatic temperature is systematically inappropriate, i.e., the SA accepted step rate is too high or too low. |
| `ramp0` | 1 | Initial softening ramp for hydrogen-bond and disulfide geometry. It decreases linearly to zero, returning both terms to their standard evaluation. |
| `rama_cutoff` | 12 | Maximum Rama-map energy included in the de novo allowed region. Lower it to constrain de novo sampling to more favorable Rama regions. |
| `rama_cutoff_methyl` | 4 | Corresponding de novo allowed-region cutoff for N-methyl residues. |

### Final backbone criteria

The criteria are evaluated on raw, unweighted metrics. Multiplying factors by peptide length makes the default repulsion and Rama limits scale with system size.

| Parameter | Default | Passing condition |
|---|---:|---|
| `criteria.cyc` | 1 | `cyc <= 1`. |
| `criteria.rep_factor` | 4 | Internal repulsion, or internal plus target repulsion, must be `<= 4 * number_of_residues`. |
| `criteria.rama_factor` | 4 | Rama score must be `<= 4 * number_of_residues`. |
| `criteria.hbond_count` | automatic | At least `round(number_of_donor_H / 3) - number_of_disulfides`, floored at zero. |
| `criteria.oversat` | 0 | H-bond oversaturation must be `<= 0`. |
| `criteria.disulfide` | -6 with a pair | Disulfide score must be `<= -6`; inapplicable when no pair is defined. |

### Target-binding parameters

Adding `target_binding` enables target-grid repulsion, target reward, and final contact criteria. For target-bound de novo, `target_binding.target_pdb` supplies the protein and `target_binding.target_residues` selects the binding-site residues. For any perturbation mode, `perturbation.native_pdb` is the only structure input: chain A is the target used to build the grid and chain B is the peptide to perturb. Perturbation skips rigid-body placement and preserves this reference target-peptide pose, so `target_binding.target_pdb` and rigid-body placement settings are invalid in perturbation configs.

The reward and placement controls are commonly tuned for a new target:

| Parameter | Default | What it controls |
|---|---:|---|
| `target_binding.target_pdb` | required for target-bound de novo | Target protein PDB. Omit it in perturbation modes. |
| `target_binding.target_residues` | required | Target chain/residue selectors used for placement, reward, and contact acceptance. |
| `target_binding.reward.radius` | 8.5 Angstrom | Preferred radial extent of peptide-CA contact reward around selected target residues. |
| `target_binding.reward.sigma` | 1.5 Angstrom | Smooth radial falloff width. |
| `target_binding.reward.saturation_scale` | 1 | Controls how quickly accumulated contacts saturate. |
| `target_binding.reward.gate_center` | 1 | Target-repulsion level below which contact reward is ungated. |
| `target_binding.reward.gate_width` | 0.5 | Smoothness of reward suppression as repulsion rises. |
| `target_binding.criteria.required_contact_fraction` | 0.7 | Final contact fraction must be strictly greater than this value. |
| `target_binding.criteria.contact_strength_threshold` | 0.7 | A final contact is counted only when its strength is strictly greater than this value. |

Target-bound de novo always performs a placement stage before full-chain SA. The `placement` object customizes that stage and is not used by perturbation:

| Parameter | Default | What it controls |
|---|---:|---|
| `target_binding.placement.steps` | 10,000 | Mixed fragment-docking proposals per attempt. |
| `target_binding.placement.temperature` | 5 | Initial placement-stage Metropolis temperature; it cools using `schedule.c`. |
| `target_binding.placement.max_attempts` | 1 | Independent placement attempts before the run fails initialization. |
| `target_binding.placement.translation_k0` | 1 Angstrom | Initial rigid-translation proposal radius. |
| `target_binding.placement.rotation_k0` | 5 degrees | Initial rigid-rotation proposal radius. |
| `target_binding.placement.move_probabilities` | torsion 0.30, translation 0.35, rotation 0.35 | Relative frequencies of the three placement move types; values must sum to 1. |
| `target_binding.placement.criteria.required_contact_fraction` | 0.7 | Placement-stage contact fraction must be strictly greater than this value. |
| `target_binding.placement.criteria.contact_strength_threshold` | 0.7 | A placement-stage contact is counted only when its strength is strictly greater than this value. |

Target-grid settings normally need little tuning:

| Parameter | Default | What it controls |
|---|---:|---|
| `target_binding.grid.spacing` | 1 Angstrom | Grid voxel spacing; smaller values increase resolution and memory use. |
| `target_binding.grid.padding` | 15 Angstrom | Automatic grid padding around the selected target site. |
| `target_binding.grid.bounds` | automatic | Optional explicit `{min, max}` grid bounds; `null` uses automatic bounds. |
| `target_binding.grid.sidechain_scale` | 0.5 | Scale applied to target side-chain repulsion. |
| `target_binding.grid.boundary_margin` | 2 Angstrom | Width of the grid-edge penalty region. |
| `target_binding.grid.boundary_edge_penalty` | 50 | Repulsive penalty at the grid boundary. |

### Perturbation parameters

All perturbation modes can run with or without target binding. They use the same applicable backbone objective terms and criteria as de novo, plus optional RMSD scoring.

| Parameter | Default | What it controls |
|---|---:|---|
| `perturbation.native_pdb` | required | Reference PDB containing the peptide to perturb in chain B. For target-bound perturbation, the same PDB must also contain the target protein in chain A. |
| `perturbation.initial_torsion_perturb` | 10 degrees | Independent initial random radius applied to every extracted `phi/psi` and thioether torsion. Source omegas are not initially perturbed or clamped. |
| `perturbation.rmsd` | omitted/disabled | Presence enables RMSD calculation, energy weighting, and final maximum filtering. Omission reports `nan` and applies no RMSD term or criterion. |
| `perturbation.rmsd.weight` | 300 | Strength of the RMSD term when the object is present. |
| `perturbation.rmsd.maximum` | 2 Angstrom | Maximum passing RMSD when RMSD is enabled. Equality passes; only a larger RMSD fails. |

For direct native perturbation, Kabsch RMSD uses `N/CA/C/O` from every peptide residue. For amide-to-thioether perturbation of an `N`-residue output, the source must contain `N+1` peptide residues. Source residues `1..N-1` map normally; source residue `N` atoms `N/CA/C` map to terminal CYS `N/CA/CB`, and source residue `N+1` atoms `N/CA/C/O` map to `SG/CP2/CO/OP1`. RMSD uses source residues `1..N-1` backbone atoms.

For thioether-to-amide perturbation of an `N`-residue source, the explicit amide output sequence must contain `N+1` residues. Source residues `1..N-1` map normally; terminal CYS `N/CA/CB` map to output residue `N` `N/CA/C`, while terminal `SG` and the first-residue linker atoms `CP2/CO/OP1` map to output residue `N+1` `N/CA/C/O`. Conversion mappings recover initial torsions and, when target-bound, the native rigid pose; mapped Cartesian coordinates are never copied into a candidate, and all candidates use the applicable ideal-coordinate builder. Reverse-conversion RMSD uses exactly the shared source residues `1..N-1` backbone atoms and excludes both newly interpreted amide residues.

For `thioether_to_amide_perturbation`, use a substantially stronger omega objective than in ordinary perturbation; `weights.omega > 2` is recommended as a starting point. The thioether-derived torsion mapped onto the new amide bond does not generally begin near a valid cis or trans amide geometry. Because perturbation omegas move without cis/trans clamping, the stronger omega term helps SA rectify this new bond while still allowing gradual Metropolis moves.

### Less-frequently tuned model and output settings

| Parameter | Default | What it controls |
|---|---:|---|
| `hbond.penalty` | 2 | Penalty for oversaturated H-bond acceptors. |
| `hbond.reward` | 2 | Reward shaping for distributed backbone H bonds. |
| `thioether_closure.w_S` | 3 | Relative weight of the sulfur closure component inside the raw `cyc` metric. |
| `thioether_closure.w_CP2` | 1 | Relative weight of the linker `CP2` closure component. |
| `thioether_closure.w_CO` | 1 | Relative weight of the linker carbonyl closure component. |
| `outdir` | `Backbones_generalized` | Output directory. |
| `write_pdb` | `true` | Writes accepted best structures. |
| `write_trajectory` | `false` | Writes accepted SA frames; useful for diagnosis but potentially large. |
| `verbose` | `true` | Enables rank-0 run summary and progress output. |
| `asset_dir` | `assets/v1` | Rama, omega, geometry, and potential asset directory. |

## Outputs

Each run writes a canonical `run_manifest.json` and one `results.csv` row per trajectory. Important diagnostic columns include `sa_accepted_steps`, `failed_criteria`, the available raw score terms, RMSD, target contact fractions, and `mode`. Inapplicable floating values are `nan`; inapplicable integer placement-stage fields are empty. Accepted de novo structures use `SA...` filenames, while all perturbation workflows use `PERT...` filenames.

The standalone target-grid tool uses the same config and path logic:

```bash
mpirun -n 4 ./build/cyclicchamp_target_grid --config target_config.json
```

## Tests

```bash
ctest --test-dir build --output-on-failure
```

The active examples are in `configs/`. Obsolete enable flags, nested run controls, fixed Cartesian residues, legacy RMSD fields, target placement in perturbation modes, and irrelevant mode-specific settings are rejected with configuration errors.
