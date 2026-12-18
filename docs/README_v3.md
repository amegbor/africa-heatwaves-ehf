# EHF v3: 1971–2000 baseline, trends from 1971

## Why v3

Previous project diagnostics identified an unusual warm feature in 1964–1967 across about 5–13° N, from the Central African Republic to Ethiopia:

- annual mean temperature was approximately 1.3–1.9 °C higher in the project comparison (not independent proof of error)
- the diurnal range is up to 1.2 °C too wide
- 53–75% of days in 1965–66 sit above the 90th percentile in the project diagnostic

v2 used a 1960–1990 baseline, so these years may influence percentile thresholds; the 14% threshold-inflation claim is not established by these scripts. v3 moves the baseline to 1971–2000 and starts all trends in 1971. Event definitions and metrics are otherwise identical to v2.

The v2 outputs and folders are left untouched. v3 writes to new folders:

| | v2 (unchanged) | v3 |
|---|---|---|
| EHF output | `EHF_corrected_v2_output/` | `EHF_v3_output/` |
| Analysis | `Analysis_Africa_corrected_v2/` | `Analysis_Africa_v3/` |
| Baseline / trend start | 1960–1990 / 1961 | 1971–2000 / 1971 |

Every R stage reads `EHF_RUN`, which defaults to `v3`. Set `EHF_RUN = 'v2'` to reproduce v2 (script 32 requires it).

## Files

Put all of these in `/scratch/pma311/Heatwave_SSA/New_Figures_Code/`. They replace the earlier copies of 00, 16, 18, 19, 25–31.

| File | Role |
|---|---|
| `12_EHF_v3.py` | EHF per latitude row. Baseline set by `--base-start`/`--base-end`; also writes annual Tmean and diurnal range for QC |
| `run_ehf_v3_array.sh` | SLURM array job, rows 0–740. Edit the account, partition and module lines |
| `13_merge_EHF_v3.py` | Merges rows into `EHF_yearly_calendar.nc`, `EHF_yearly_summer.nc` and `EHF_annual_QC.nc` |
| `34_temperature_artefact_scan.R` | Scans every cell and year for artefacts like 1964–67, as a diagnostic screen, without certifying that the baseline is error-free |
| `17b_setup_v3_analysis.R` | Creates `Analysis_Africa_v3`, copying the unchanged spatial files, population caches and urbanisation legend |
| `16_config_helpers.R`, `18_…`, `19_…` | Trend and summary stages, now version-aware (years from `EHF_TREND_START`) |
| `25_…`, `26_…`, `28_…` | Exposure stages, now version-aware |
| `00_figure_theme.R`, `27_…`, `29_…`, `31_…`, `30_…` | Figures, checks and collector, now version-aware |
| `32_early_period_diagnostics.R` | v2 diagnostic only |

## Run order

### 1. EHF rows

Run from a login node, after editing the `#SBATCH` and module lines:

```bash
cd /scratch/pma311/Heatwave_SSA/New_Figures_Code
mkdir -p /scratch/pma311/Heatwave_SSA/Logs
bash 00_submit_v3.sh torch_pr_785_general
```

Each row needs about the same time and memory as the v2 runs. Check that all 741 `EHF_v3_output/rows/row_*.nc` files exist before continuing.

### 2. Merge (automatically scheduled by 00_submit_v3.sh)

Do not submit the merge twice. For manual execution, use the provided merge batch script with 4 GB of memory:

```bash
sbatch --account=torch_pr_785_general run_ehf_v3_merge.sh
```

### 3. Everything else

Run in an allocated R session:

```r
setwd('/scratch/pma311/Heatwave_SSA/New_Figures_Code/')
Sys.setenv(EHF_RUN = 'v3',
           EHF_TREND_SCRIPTS = '/scratch/pma311/Heatwave_SSA/New_Figures_Code',
           FIG_SCRIPTS = '/scratch/pma311/Heatwave_SSA/New_Figures_Code',
           FIG_JOURNAL = 'nature_climate_change',
           EHF_METRICS = 'HWF_EHF,HWN_EHF,HWD_EHF,HWM_EHF,HWA_EHF,HWN_start_EHF',
           EHF_WINDOWS = 'calendar,summer')

source('17b_setup_v3_analysis.R')
source('34_temperature_artefact_scan.R')     # Review flags as diagnostics, not automatic errors
source('18_gridcell_trends.R')               # long: all metrics x 2 windows x 2 periods
source('19_climate_country_summaries.R')
source('25_population_heatwave_exposure.R')  # reuses the copied caches; only heat changes
source('26_final_exposure_results.R')
source('28_exposure_decomposition.R')
source('27_hazard_figures.R')
source('29_zone_exposure_figures.R')
source('31_manuscript_checks.R')
source('30_collect_for_manuscript.R')        # upload Analysis_Africa_v3/manuscript_inputs.zip
```

## What to send back

- `Analysis_Africa_v3/qc_artefact_scan/ARTEFACT_SCAN_SUMMARY.txt`: diagnostic flags warrant interpretation; they are not automatic exclusions.
- `Analysis_Africa_v3/manuscript_inputs.zip`, at the end. I will update every number, table and legend in the draft from it.

## Checks built in

- `12_EHF_v3.py` stops if the baseline years are incomplete or span fewer than 20 years. Its provenance records the version (`africa-ehf-v3.0`) and the baseline.
- `13_merge_EHF_v3.py` stops if any row is missing, if provenance differs between rows, or if row latitudes or longitudes do not match the input.
- `17b` stops unless the v3 grid matches the copied template and axes exactly.
- Script 27 still stops unless the trend estimator reproduces the stage-19 Africa HWF trend.

This reviewed bundle was checked with synthetic Python data and static R review. Full continental execution and rendering have not been performed locally. See REVIEW.md.
