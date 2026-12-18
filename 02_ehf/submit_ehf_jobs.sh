#!/bin/bash
# Usage: bash 00_submit_pipeline.sh torch_pr_XXX_general
set -euo pipefail
ACCOUNT=${1:?Supply your authorised Slurm project account as the first argument}
ROOT=${HEATWAVE_PROJECT:-/scratch/pma311/Heatwave_SSA}   # project root holding data and outputs
REPO=${HEATWAVE_CODE:-$ROOT/africa-heatwaves-ehf}      # checkout of this repository
SCRIPTS="$REPO/02_ehf"
mkdir -p "$ROOT/Logs"
PY=${EHF_PYTHON:-$ROOT/ehf_v2_env/bin/python}
test -r "$ROOT/Data/Temperature/Africa_Temp.nc"
"$PY" -c 'import numpy, netCDF4'
sample=$(sbatch --parsable --account="$ACCOUNT" "$SCRIPTS/job_ehf_sample.sh")
sample=${sample%%;*}
rows=$(sbatch --parsable --account="$ACCOUNT" --dependency="afterok:$sample" "$SCRIPTS/job_ehf_rows.sh")
rows=${rows%%;*}
merge=$(sbatch --parsable --account="$ACCOUNT" --dependency="afterok:$rows" "$SCRIPTS/job_ehf_merge.sh")
merge=${merge%%;*}
printf 'Sample job: %s\nLatitude-array job: %s\nMerge/export job: %s\n' "$sample" "$rows" "$merge"
printf 'sample_job=%s\nrow_job=%s\nmerge_job=%s\n' "$sample" "$rows" "$merge" > "$SCRIPTS/submitted_jobs.txt"
