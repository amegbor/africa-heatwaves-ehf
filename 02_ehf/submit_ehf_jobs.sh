#!/bin/bash
# Usage: bash submit_ehf_jobs.sh YOUR_SLURM_ACCOUNT
# Logs go to $HEATWAVE_PROJECT/Logs (passed to sbatch below, overriding the #SBATCH defaults).
set -euo pipefail
ACCOUNT=${1:?Supply your authorised Slurm project account as the first argument}
ROOT=${HEATWAVE_PROJECT:-/scratch/pma311/Heatwave_SSA}   # project root holding data and outputs
REPO=${HEATWAVE_CODE:-$ROOT/africa-heatwaves-ehf}      # checkout of this repository
SCRIPTS="$REPO/02_ehf"
LOGS="$ROOT/Logs"
mkdir -p "$LOGS"
PY=${EHF_PYTHON:-$ROOT/ehf_v2_env/bin/python}
test -r "$ROOT/Data/Temperature/Africa_Temp.nc"
"$PY" -c 'import numpy, netCDF4'
sample=$(sbatch --parsable --account="$ACCOUNT" --output="$LOGS/ehf_v3_sample_%j.out" --error="$LOGS/ehf_v3_sample_%j.err" "$SCRIPTS/job_ehf_sample.sh")
sample=${sample%%;*}
rows=$(sbatch --parsable --account="$ACCOUNT" --dependency="afterok:$sample" --output="$LOGS/ehf_v3_%A_%a.out" --error="$LOGS/ehf_v3_%A_%a.err" "$SCRIPTS/job_ehf_rows.sh")
rows=${rows%%;*}
merge=$(sbatch --parsable --account="$ACCOUNT" --dependency="afterok:$rows" --output="$LOGS/ehf_v3_merge_%j.out" --error="$LOGS/ehf_v3_merge_%j.err" "$SCRIPTS/job_ehf_merge.sh")
merge=${merge%%;*}
printf 'Sample job: %s\nLatitude-array job: %s\nMerge/export job: %s\n' "$sample" "$rows" "$merge"
printf 'sample_job=%s\nrow_job=%s\nmerge_job=%s\n' "$sample" "$rows" "$merge" > "$SCRIPTS/submitted_jobs.txt"
