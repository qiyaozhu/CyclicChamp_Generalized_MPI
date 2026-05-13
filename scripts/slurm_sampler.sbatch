#!/bin/bash
#SBATCH --job-name=cyclicchamp_sampler
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=cyclicchamp_%j.out
#SBATCH --error=cyclicchamp_%j.err

set -euo pipefail

# Edit these module names for the target cluster.
# module load cmake
# module load openmpi

ROOT_DIR="${ROOT_DIR:-$PWD}"
BUILD_DIR="${BUILD_DIR:-$ROOT_DIR/build}"
CONFIG="${CONFIG:-$ROOT_DIR/configs/amide_example.json}"
ASSETS="${ASSETS:-$ROOT_DIR/assets/v1}"
OUTDIR="${OUTDIR:-$ROOT_DIR/run_output/$SLURM_JOB_ID}"
TRAJECTORIES="${TRAJECTORIES:-1000}"
STEPS="${STEPS:-10000}"
SEED="${SEED:-1234}"

cmake -S "$ROOT_DIR" -B "$BUILD_DIR"
cmake --build "$BUILD_DIR" --parallel

mkdir -p "$OUTDIR"

mpirun -n "$SLURM_NTASKS" "$BUILD_DIR/cyclicchamp_sampler" \
  --config "$CONFIG" \
  --assets "$ASSETS" \
  --outdir "$OUTDIR" \
  --seed "$SEED" \
  --num-trajectories "$TRAJECTORIES" \
  --steps "$STEPS"
