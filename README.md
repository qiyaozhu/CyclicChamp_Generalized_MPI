# CyclicChamp MPI C++ Sampler

C++20/MPI port of the MATLAB `Backbone_SA` cyclic peptide backbone sampler.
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
  --config configs/amide_example.json \
  --assets assets/v1 \
  --outdir run_output \
  --seed 1234 \
  --num-trajectories 20 \
  --steps 10000
```

Outputs:

- `results.csv`: one row per trajectory
- `run_manifest.json`: reproducibility metadata
- `SA000001_best.pdb` style files for successful trajectories when `write_pdb`
  is true

Rama allowed-region defaults are `"rama_cutoff": 12` for ordinary residues and
`"rama_cutoff_methyl": 4` for N-methyl alpha residues (`NALA`/`DNALA`). These
JSON fields control the phi/psi bins used for initialization and proposals only;
Rama score criteria are controlled separately by `criteria.rama_factor`. Changing
these JSON cutoffs does not require regenerating `assets/v1`; runtime derives
the active maps from the raw Rama scores stored in the asset tables.

## Assets

Runtime assets live under `assets/v1`. They are plain text tables converted
from the MATLAB project, so cluster runs do not need MATLAB or `.mat` readers.

Regenerate assets from the MATLAB source project with either:

```bash
matlab -batch "tools/export_assets('/path/to/CyclicChamp_Generalized','assets/v1')"
```

or, on machines with SciPy:

```bash
python3 tools/export_assets.py /path/to/CyclicChamp_Generalized assets/v1
```
