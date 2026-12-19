#!/bin/bash
#SBATCH --job-name=EHF_v2_merge
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=EHF_v2_merge_%j.out
#SBATCH --error=EHF_v2_merge_%j.err
set -euo pipefail
ROOT=${HEATWAVE_PROJECT:?Set HEATWAVE_PROJECT to the absolute data root}
export HEATWAVE_PROJECT
CODE=${HEATWAVE_CODE:?Set HEATWAVE_CODE to the absolute repository root}
PY=${EHF_PYTHON:-python3}
cd "$CODE/04_sensitivity_evaluation/historical_baseline_1960_1990"
"$PY" 14_merge_annual_rows.py
