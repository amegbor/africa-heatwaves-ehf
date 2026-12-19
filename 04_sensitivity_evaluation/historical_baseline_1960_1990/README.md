# Historical corrected EHF v2 for Supplementary Fig. S8 and Table S14

Use this implementation only for the historical sensitivity analysis. It uses 1960–1990 inclusive (31 years), the calendar-day 90th percentile, a circular ±7-day window and R type 8 quantiles. Historical trends begin in 1961. The principal v3 implementation in `02_ehf/` uses 1971–2000 and trends from 1971. Both trend periods end in 2023.

## Setup and checks

Run commands from the repository root. Choose a separate writable data root with the original `Data/Temperature/Africa_Temp.nc` (1960–2024). Set both absolute paths before submission. Slurm copies job scripts to a spool directory, so the wrappers locate the source via HEATWAVE_CODE. Logs go to the submission directory unless overridden by sbatch options.

```bash
export HEATWAVE_CODE="$(pwd -P)"
export HEATWAVE_PROJECT=/absolute/path/to/data-root
H="$HEATWAVE_CODE/04_sensitivity_evaluation/historical_baseline_1960_1990"
python3 -m venv "$HEATWAVE_PROJECT/ehf_v2_env"
export EHF_PYTHON="$HEATWAVE_PROJECT/ehf_v2_env/bin/python"
"$EHF_PYTHON" -m pip install -r "$H/requirements.txt"
(cd "$H" && sha256sum -c SHA256SUMS.txt)
"$EHF_PYTHON" "$H/13_validate_corrected_EHF.py"
"$EHF_PYTHON" "$H/check_synthetic_merge.py" --check-r
```

Python 3.12 was tested with NumPy >=1.22 and netCDF4 >=1.6. The optional cross-language check and independent audit require R with `ncdf4` (`install.packages("ncdf4")`). Omit `--check-r` for Python alone. The downstream scripts also use data.table, terra, sf, ggplot2, patchwork, scales, ragg, systemfonts, RColorBrewer and viridisLite. See the repository environment records for versions.

## Production sequence for a fresh historical run

Skip production steps when using existing complete v2 outputs. Use a fresh output root for regeneration. The portable Python default now reads HEATWAVE_PROJECT (current directory if unset). This changes the implementation SHA-256 recorded by the original code. Never mix archived and regenerated shards. The original input path, size, timestamp and implementation hash must agree at merge. Direct Python commands accept --input and --out.

1. Submit `sbatch "$H/12_sample_EHF.sbatch"`. Inspect the eight sample sites in `EHF_corrected_v2_output/sample_QC/`, including sample_metrics.csv and the daily NPZ files. Review missing values, durations and seasonal patterns before proceeding.
2. Submit `sbatch "$H/12_full_EHF.sbatch"` once. The array covers native rows 0–740 with four concurrent tasks. Wait for all rows to succeed.
3. Submit `sbatch "$H/14_merge_EHF.sbatch"`. It refuses to overwrite completed annual files. Retain the row files for the thresholds.
4. After merging, run `Rscript "$H/15_validate_corrected_outputs.R"` in a compute allocation. The audit writes timestamped reports under `EHF_corrected_v2_output/QC_independent_R/`. The archived local_validation.txt records the original tests only.

## Downstream workflow

Use a separate R session from the principal analysis. From the repository root, with HEATWAVE_PROJECT exported, use the following steps only when regenerating diagnostics. Prepare the domain inputs described in the root README first.

```r
Sys.unsetenv(c("EHF_INPUT_DIR", "EHF_ANALYSIS_DIR", "EHF_TREND_START", "EHF_TEMP_INPUT"))
Sys.setenv(EHF_RUN="v2", EHF_WINDOWS="calendar",
           EHF_METRICS="HWF_EHF,HWN_EHF,HWD_EHF,HWM_EHF,HWA_EHF")
source("00_shared/00_set_paths.R")
# Skip the next two lines if the matching v2 spatial files and summaries exist.
source("01_inputs/04_prepare_africa_domain.R")
source("03_main_analysis/03_zone_country_summaries.R")
source("04_sensitivity_evaluation/02_early_period_diagnostics.R")
```

The diagnostic reads raw temperatures and `EHF_corrected_v2_output/rows/row_%04d.nc` (zero-based native latitude). Its `t90pct(day,lon)` has 365 days. R reads longitude first and the diagnostic transposes the threshold. The merger writes `EHF_corrected_yearly_calendar.nc` and `EHF_corrected_yearly_summer.nc` under the same output root. The calendar file supplies HWF_EHF and HWD_EHF for panel d. Both files have year(time) for 1960–2024, descending lat, ascending lon and metrics (time,lat,lon), seen as (lon,lat,time) by ncdf4. The R summaries use all five heatwave metrics. The historical diagnostic also writes EARLY_PERIOD_SUMMARY.txt for Table S14.

For the final figure, open a fresh R session with the same data root and existing v3 spatial outputs. The legacy plotting filename S7 corresponds to published S8. Panels a, b and d use A_daily_tmean_T90.csv, B_annual_anomalies_rows.csv and E_change_maps_data.csv in `Analysis_Africa_corrected_v2/manuscript_checks/early_period/`. Panel c uses `Analysis_Africa_v3/qc_artefact_scan/z_by_cell_1964_1967.csv` from `04_sensitivity_evaluation/01_temperature_screen.R` and the principal v3 annual QC data.

```r
Sys.unsetenv(c("EHF_INPUT_DIR", "EHF_ANALYSIS_DIR", "EHF_TREND_START", "EHF_WINDOWS", "EHF_METRICS"))
Sys.setenv(EHF_RUN="v3")
source("00_shared/00_set_paths.R")
source("05_figures/03_figure_S7.R")
```

The synthetic check tests actual row and annual writers on six cells and optionally exercises the shared R readers. It does not validate continental values or render the figure. Original archive hashes are recorded in docs/SOURCE_MANIFEST.csv. SHA256SUMS.txt covers the portable files.

## Scientific conventions

- Input: `Data/Temperature/Africa_Temp.nc`, Kelvin tmin/tmax, Gregorian daily
  dates, native dimensions (time,lat,lon). Native latitude remains 38 to -36.
- Tmean=(Tmin+Tmax)/2, converted to Celsius. All input values of a row are checked
  for Tmin>Tmax. Daily date continuity, complete calendar years, units and
  monotonic coordinates are checked. Empty `valid_time` is ignored.
- Remove February 29 before threshold and EHF calculations, matching the earlier
  package's 365-day approach. Thus 365-day exposure totals omit leap days; do not
  label them actual Gregorian-year person-days without a leap-day sensitivity.
- Baseline: 1960-1990 inclusive. T90 is a day-of-year threshold from a circular
  15-day window (+/-7), with Climpact/R type 8 (`median_unbiased`) quantiles.
  Require at least 90% of the 465 window samples at each cell. This threshold is
  a declared data-completeness choice, not an upstream default. No in-base
  bootstrap correction is applied.
- EHF uses the trailing three-day mean and the preceding 30-day mean; every one
  of the 33 temperatures must be finite. EHF=max(0,(mean3-T90)*max(1,mean3-mean30)).
  Significance differences <1e-8 degrees C are set to zero solely to suppress
  floating-point cancellation. First 32 EHF days remain unknown, not zero.
- Event: finite EHF>0 for >=3 consecutive retained days. Detection runs across
  year and season boundaries, before aggregation. Missing data break observed
  runs. Short positive runs bordering missing data or record edges have unknown
  event membership; they are not forced to zero. Long observed runs qualify but
  their true full durations can be censored at record/missing-data edges.
- The `ends` field stores observed duration at a known event start; missing if
  its start is unknown. It is diagnostic and may be right-censored; use the
  daily event field for exposure sums. Aggregations do not use `ends`.
- Primary window: calendar year. Secondary: NH May-Sep; SH/equator Nov-Mar,
  labelled by season start year. No extra 14-day tail. SH summer 2024/25 is missing
  because input ends December 2024. There is no HWT timing index in this version.
- HWN: number of globally identified events overlapping the window, counted as
  within-window fragments. A cross-year event may count in both years.
  HWN_start: known event starts in the window; if a relevant start is unknown,
  this metric is missing. Do not pool overlapping HWN counts as unique events.
- HWF: event days within the window. HWD: longest within-window fragment.
  Fragments can be shorter than 3 days when a valid global event crosses a boundary.
- HWM: equal-weight mean of within-window fragment means. HWA: peak EHF of the
  fragment with highest mean EHF (first fragment wins exact ties). This retains
  the hottest-mean-event amplitude concept, but clips to the reporting window.
- No-event HWN/HWF/HWD/HWN_start=0; no-event HWM/HWA=missing.
- Require known EHF and event membership for every reporting-window day; else
  all six metrics are missing. `valid_days` records support. All calendar 1960
  metrics are consequently missing. The primary calendar trend period should
  start in 1961; check 2024 boundary completeness per cell. Partial-season
  intensity and event counts must not be interpreted as complete values.
- These choices differ from the original summer routine. Compare sample EHF
  values and event sequences, not an expectation that the old yearly metrics
  will match. Old output EHF itself is not assumed valid without independent checks.

## Verification

Run `python 13_validate_corrected_EHF.py` for synthetic regression tests including
initial NaNs, missing-data adjacency, record edges, cross-year event clipping,
independent EHF arithmetic, Climpact interpolation, native latitude association
and masked NetCDF round-trip. Optional `--sample-dir PATH` checks the real sample
indicators, but is internal consistency rather than independent validation.
There has been no execution against the actual HPC temperature file here.
