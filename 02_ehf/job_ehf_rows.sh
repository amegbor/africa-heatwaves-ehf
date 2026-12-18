#!/bin/bash
# SLURM array job: one ERA5-Land latitude row per task (741 rows: indices 0-740).
# Adjust the account/partition/module lines to your cluster, then:
#   sbatch job_ehf_rows.sh
# Re-running is safe: finished rows with matching provenance are skipped.
# To redo only failed rows: sbatch --array=12,57,300 job_ehf_rows.sh
#SBATCH --job-name=ehf_v3
#SBATCH --array=0-740%4
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/pma311/Heatwave_SSA/Logs/ehf_v3_%A_%a.out
#SBATCH --error=/scratch/pma311/Heatwave_SSA/Logs/ehf_v3_%A_%a.err
#SBATCH --account=YOUR_SLURM_ACCOUNT
##SBATCH --partition=YOUR_PARTITION   # uncomment only if your cluster needs a partition

set -euo pipefail
# 'logs' must exist BEFORE sbatch (SLURM opens the log file before this script runs):
#   mkdir -p <log folder named in the #SBATCH lines above>
# module load python/3.11            # <- edit for your cluster
# source /path/to/venv/bin/activate   # needs numpy>=1.22 and netCDF4

ROOT=${HEATWAVE_PROJECT:-/scratch/pma311/Heatwave_SSA}   # project root holding data and outputs
REPO=${HEATWAVE_CODE:-$ROOT/africa-heatwaves-ehf}      # checkout of this repository
PY=${EHF_PYTHON:-$ROOT/ehf_v2_env/bin/python}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$PY" "$REPO/02_ehf/01_compute_ehf.py" row \
  --input "$ROOT/Data/Temperature/Africa_Temp.nc" \
  --out "$ROOT/EHF_v3_output" \
  --base-start 1971 --base-end 2000
