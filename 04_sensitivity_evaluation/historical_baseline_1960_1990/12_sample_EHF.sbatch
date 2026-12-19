#!/bin/bash
#SBATCH --job-name=EHF_v2_sample
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=EHF_v2_sample_%j.out
#SBATCH --error=EHF_v2_sample_%j.err
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ROOT=${HEATWAVE_PROJECT:?Set HEATWAVE_PROJECT to the absolute data root}
export HEATWAVE_PROJECT
CODE=${HEATWAVE_CODE:?Set HEATWAVE_CODE to the absolute repository root}
PY=${EHF_PYTHON:-python3}
cd "$CODE/04_sensitivity_evaluation/historical_baseline_1960_1990"
"$PY" 13_validate_corrected_EHF.py
"$PY" 12_corrected_EHF.py sample
"$PY" 13_validate_corrected_EHF.py --sample-dir "$ROOT/EHF_corrected_v2_output/sample_QC"
