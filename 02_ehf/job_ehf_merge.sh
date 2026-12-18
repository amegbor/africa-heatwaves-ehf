#!/bin/bash
#SBATCH --job-name=ehf_v3_merge
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/pma311/Heatwave_SSA/Logs/ehf_v3_merge_%j.out
#SBATCH --error=/scratch/pma311/Heatwave_SSA/Logs/ehf_v3_merge_%j.err
set -euo pipefail
ROOT=${HEATWAVE_PROJECT:-/scratch/pma311/Heatwave_SSA}   # project root holding data and outputs
REPO=${HEATWAVE_CODE:-$ROOT/africa-heatwaves-ehf}      # checkout of this repository
PY=${EHF_PYTHON:-$ROOT/ehf_v2_env/bin/python}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$REPO/02_ehf"
"$PY" 02_merge_ehf.py
