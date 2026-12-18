#!/bin/bash
# Step 2 of the GHCN-Daily validation (step 1, "fetch", needs internet: run it on a login node).
#   sbatch --account=YOUR_SLURM_ACCOUNT job_station_evaluation.sh
#   Options pass through, e.g. a relaxed sensitivity run in its own folder:
#   sbatch --account=YOUR_SLURM_ACCOUNT job_station_evaluation.sh --min-baseline 0.70 --out /scratch/pma311/Heatwave_SSA/Analysis_Africa_v3/validation_ghcn_relaxed
#SBATCH --job-name=ehf_val_ghcn
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/pma311/Heatwave_SSA/Logs/ehf_val_ghcn_%j.out
#SBATCH --error=/scratch/pma311/Heatwave_SSA/Logs/ehf_val_ghcn_%j.err
set -euo pipefail
ROOT=${HEATWAVE_PROJECT:-/scratch/pma311/Heatwave_SSA}   # project root holding data and outputs
REPO=${HEATWAVE_CODE:-$ROOT/africa-heatwaves-ehf}      # checkout of this repository
PY=${EHF_PYTHON:-$ROOT/ehf_v2_env/bin/python}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$REPO/04_sensitivity_evaluation"
"$PY" 04_station_evaluation_ghcn.py run "$@"
