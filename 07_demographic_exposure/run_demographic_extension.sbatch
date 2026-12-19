#!/bin/bash
#SBATCH --job-name=ehf_demog
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --output=ehf_demographic_%j.out
#SBATCH --error=ehf_demographic_%j.err
set -euo pipefail
# Supply the real scripts directory: Slurm executes a spool copy of this wrapper.
scripts_dir="${1:?Supply the absolute WorldPop_demographic_extension directory}"
stage="${2:-all}"
case "$stage" in inventory|download|analysis|all) ;; *) echo "Invalid stage: $stage" >&2; exit 2;; esac
export HEATWAVE_PROJECT="${HEATWAVE_PROJECT:-/scratch/pma311/Heatwave_SSA}"
export DEMOG_SCRIPTS="$scripts_dir"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
# Use the R installation containing terra/ncdf4/data.table, as in your analysis session.
# Example in R: file.path(R.home('bin'), 'Rscript')
r_bin="${R_SCRIPT_BIN:-Rscript}"
if ! command -v "$r_bin" >/dev/null 2>&1; then
  echo "Rscript not found. Load your HPC R module or export R_SCRIPT_BIN=/absolute/path/to/Rscript before sbatch." >&2
  exit 2
fi
test -f "$scripts_dir/54_run_demographic_extension.R"
cd "$scripts_dir"
"$r_bin" --vanilla "$scripts_dir/54_run_demographic_extension.R" "$stage"
