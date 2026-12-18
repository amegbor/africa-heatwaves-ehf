#!/bin/bash
#SBATCH --job-name=ehf_v3_sample
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/pma311/Heatwave_SSA/Logs/ehf_v3_sample_%j.out
#SBATCH --error=/scratch/pma311/Heatwave_SSA/Logs/ehf_v3_sample_%j.err
set -euo pipefail
ROOT=${HEATWAVE_PROJECT:-/scratch/pma311/Heatwave_SSA}   # project root holding data and outputs
REPO=${HEATWAVE_CODE:-$ROOT/africa-heatwaves-ehf}      # checkout of this repository
PY=${EHF_PYTHON:-$ROOT/ehf_v2_env/bin/python}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$REPO/02_ehf"
"$PY" 03_validate_ehf.py
"$PY" 01_compute_ehf.py sample
"$PY" 03_validate_ehf.py --sample-dir "$ROOT/EHF_v3_output/sample_QC"
