#!/bin/bash
#SBATCH --job-name=EHF_v2_rows
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --array=0-740%4
#SBATCH --output=EHF_v2_row_%A_%a.out
#SBATCH --error=EHF_v2_row_%A_%a.err
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ROOT=${HEATWAVE_PROJECT:?Set HEATWAVE_PROJECT to the absolute data root}
export HEATWAVE_PROJECT
CODE=${HEATWAVE_CODE:?Set HEATWAVE_CODE to the absolute repository root}
PY=${EHF_PYTHON:-python3}
cd "$CODE/04_sensitivity_evaluation/historical_baseline_1960_1990"
"$PY" 12_corrected_EHF.py row --row "$SLURM_ARRAY_TASK_ID"
