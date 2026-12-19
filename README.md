# Analysis code for: Heatwave days have increased sevenfold across Africa since the 1970s, fastest in the humid tropics

This repository holds the code behind the manuscript "Heatwave days have increased sevenfold across Africa since the 1970s, fastest in the humid tropics" (citation to be added on publication). It covers the Excess Heat Factor (EHF) calculation, trend analysis, population exposure, including by age, sex and pregnancy, sensitivity analyses, the station evaluation, and every figure and table. `docs/MANUSCRIPT_OUTPUT_MAP.md` lists each figure and table of the manuscript with the script that produces it.

- **Dataset (EHF output):** https://doi.org/10.58153/x59zh-1cm85 (NYU UltraViolet, CC BY 4.0)
- **Code archive:** https://doi.org/10.5281/zenodo.25399253 (Zenodo; this DOI covers all versions)
- **Code licence:** MIT (see `LICENSE`)
- **Contact:** Prince Michael Amegbor, New York University

> **Status.** The initial scripts were collected from the NYU Torch cluster on 12 November 2026 and then reorganised into the folders below with new file names. `docs/SOURCE_MANIFEST.csv` gives each script's original name, source path, date and SHA-256 checksum. References between scripts were updated for the new names and folders. After the reorganisation, the station-figure scripts (Supplementary Fig. S4) and the assembly script were run from this layout on Torch against the saved outputs (12 November 2026); the other scripts have not been rerun. See "Known gaps".

## Start here: two ways to use this code

1. **Reproduce the analysis and figures from the published EHF dataset (recommended).** Download the dataset from the DOI above and run folders 03 to 06. This avoids recomputing EHF from ERA5-Land, which needs about 65 years of daily temperature at 0.1° and a cluster.
2. **Recompute EHF from ERA5-Land.** Run folder 02 first, after downloading the temperature input described under "Temperature input".

In every R session, set the paths first:

```r
Sys.setenv(HEATWAVE_PROJECT = "/path/to/project")   # folder holding the data and output folders
source("00_shared/00_set_paths.R")                  # run from the repository root
```

## Temperature input

Daily minimum and maximum 2 m air temperatures for 1960–2024 were obtained from the Copernicus Climate Data Store's ERA5-Land post-processed daily statistics product (catalogue ID `derived-era5-land-daily-statistics`, https://doi.org/10.24381/cds.e9c9c792) on its 0.1° grid.

| Setting | Value |
|---|---|
| Variable and statistics | `2m_temperature`; `daily_minimum` and `daily_maximum`, stored as `tmin` and `tmax` in the merged input file (`Africa_Temp.nc`) |
| Area | 18° W–53° E, 36° S–38° N (the analysis uses the supported African land domain within this rectangle) |
| Period | 1960–2024 (trends use 1971–2023; thresholds use 1971–2000) |
| Sampling and day boundary | Six-hourly sampling; UTC calendar days |

`01_inputs/01_download_era5land_temperature.py` downloads the product with these settings, one file per year and statistic. `01_inputs/06_merge_temperature.py` merges the yearly files into `Africa_Temp.nc` (variables `tmin` and `tmax` in kelvin, dimensions `(time, lat, lon)`, 23,742 consecutive days for 1960–2024) and checks the dates, grid and `tmin <= tmax`; `02_ehf/01_compute_ehf.py` repeats the date, unit and grid checks when it opens the file.

```bash
python 01_inputs/01_download_era5land_temperature.py --out <project>/Data/Temperature/raw
python 01_inputs/06_merge_temperature.py --raw <project>/Data/Temperature/raw --out <project>/Data/Temperature/Africa_Temp.nc
```

## Layout

Folders are numbered in the order they are run, and scripts are numbered within each folder.

| Folder | Purpose | Scripts |
|---|---|---|
| `00_shared/` | Path settings and helpers used by other scripts | `00_set_paths.R`, `01_config_helpers.R`, `02_figure_theme.R` |
| `01_inputs/` | Temperature download, population download, spatial preparation | `01_download_era5land_temperature.py`, `02_download_worldpop.R`, `03_complete_africa_worldpop.R`, `04_prepare_africa_domain.R`, `05_prepare_spatial_layers_legacy.R`, `06_merge_temperature.py` |
| `02_ehf/` | EHF calculation, merge and tests; Slurm jobs | `01_compute_ehf.py`, `02_merge_ehf.py`, `03_validate_ehf.py`, `job_ehf_*.sh`, `submit_ehf_jobs.sh` |
| `03_main_analysis/` | Trends, zone summaries, exposure, decomposition | `01_setup_analysis.R` to `06_exposure_decomposition.R` |
| `04_sensitivity_evaluation/` | Temperature screen, early-period diagnostics, summer comparison, station evaluation, reported checks; scripts of the earlier 1960–1990 baseline run | `01_temperature_screen.R` to `05_manuscript_checks.R`, `job_station_evaluation.sh`; `historical_baseline_1960_1990/` |
| `05_figures/` | All figures | `01_hazard_figures.R` to `05_figure_S8_both_runs.R` |
| `06_tables_assembly/` | Collecting outputs, assembling display items, Methods audit | `01_collect_outputs.R`, `02_assemble_manuscript_items.R`, `03_methods_signoff.py` |
| `07_demographic_exposure/` | Exposure by age, sex and pregnancy (WorldPop demographic estimates) | `50_demographic_helpers.R` to `54_run_demographic_extension.R`, `run_demographic_extension.sbatch`, `tests_demographic_pipeline.R`; own `README.md` |
| `inputs/` | Small input table (`urbanisation_L1_legend.csv`) | |
| `environment/` | Python version and packages; R session record and the script that writes it | |
| `docs/` | Map of manuscript items to scripts, original run notes, source manifest, list of hard-coded paths | `MANUSCRIPT_OUTPUT_MAP.md` |

## Settings

| Variable | Meaning |
|---|---|
| `HEATWAVE_PROJECT` | Project root that holds the data and output folders. Default: the Torch path `/scratch/pma311/Heatwave_SSA` |
| `HEATWAVE_CODE` | Location of this repository. Set by `00_set_paths.R`; the `.sh` jobs default to `$HEATWAVE_PROJECT/africa-heatwaves-ehf` |
| `EHF_TREND_SCRIPTS`, `FIG_SCRIPTS` | Folder holding the shared helpers. Set by `00_set_paths.R` |
| `EHF_RUN` | `v3` for the analysis in the manuscript (1971–2000 baseline). Set by `00_set_paths.R` |
| `FIG_JOURNAL` | Figure size profile, for example `nature_climate_change` |
| `EHF_PYTHON` | Python interpreter used by the job scripts |
| `EHF_ZONE_MAP` | Köppen–Geiger map for the summer comparison (default `1961_1990`) |

The `.sh` files are Slurm job scripts written for Torch. Replace `YOUR_SLURM_ACCOUNT`. Their `#SBATCH` lines write logs to the folder you submit from, because `#SBATCH` lines cannot read environment variables; `02_ehf/submit_ehf_jobs.sh` sends the EHF logs to `$HEATWAVE_PROJECT/Logs`. `docs/PATHS_TO_GENERALISE.txt` lists every remaining line with a Torch path; most are defaults that the settings above override.

## Workflow

| Step | Script | What it does | Needs |
|---|---|---|---|
| Inputs | `01_inputs/01_download_era5land_temperature.py` | Downloads ERA5-Land daily minimum and maximum 2 m temperature (settings under "Temperature input") | CDS account and API key |
| | `01_inputs/06_merge_temperature.py` | Merges the yearly files into `Africa_Temp.nc` and checks dates, grid and units | Yearly ERA5-Land files |
| | `01_inputs/02_download_worldpop.R`, `03_complete_africa_worldpop.R` | Inventory and download WorldPop Global1 and Global2 for 52 countries and territories | Internet access |
| | `01_inputs/04_prepare_africa_domain.R` | Analysis domain, fractional cell areas, country weights, Köppen–Geiger zones on the heatwave grid | ADM1 boundaries; Köppen–Geiger maps (Beck et al. 2023); an annual EHF file |
| | `01_inputs/05_prepare_spatial_layers_legacy.R` | Earlier spatial preparation (writes the older `Analysis_Africa_v1` layout); kept for provenance | |
| EHF | `02_ehf/01_compute_ehf.py`, `02_merge_ehf.py`, job scripts | Daily EHF, heatwave days and annual metrics (calendar year and hemispheric summer), one latitude row per task, then merged | ERA5-Land daily Tmin and Tmax |
| | `02_ehf/03_validate_ehf.py` | Synthetic tests of thresholds, EHF, event detection and missing-data handling | None |
| Main analysis | `03_main_analysis/01_setup_analysis.R` | Sets up the v3 analysis folder (copies the prepared spatial files from the earlier analysis folder) | Inputs step |
| | `02_gridcell_trends.R` | Grid-cell trends: OLS with HAC errors (lags 1, 3, 5), Sen slopes, BH and BY adjustment | Annual EHF metrics |
| | `03_zone_country_summaries.R` | Area-weighted Africa, zone and country series and their trends | Annual EHF metrics |
| | `04_population_exposure.R`, `05_exposure_results.R` | Residential exposure and population-weighted heatwave days | WorldPop; trend outputs |
| | `06_exposure_decomposition.R` | Hazard, population and interaction terms for six window comparisons | Exposure outputs |
| Sensitivity and evaluation | `04_sensitivity_evaluation/01_temperature_screen.R` | Screen of annual mean temperature and diurnal range, 1960–2024 | Annual temperature diagnostics |
| | `historical_baseline_1960_1990/` (`12_corrected_EHF.py`, `14_merge_annual_rows.py`, Slurm jobs, tests) | Earlier EHF run with a 1960–1990 baseline (version `africa-ehf-v2.0`), written to `EHF_corrected_v2_output/`; run the zone summaries with `EHF_RUN = 'v2'` (trends from 1961) | ERA5-Land temperature input |
| | `02_early_period_diagnostics.R` | Diagnostics of the 1964–1967 inhomogeneity | Outputs of the earlier 1960–1990 baseline run (run with `EHF_RUN = 'v2'`) |
| | `03_summer_vs_calendar.R` | Summer against calendar-year trends | Trend scripts run for both windows |
| | `04_station_evaluation_ghcn.py`, `job_station_evaluation.sh` | Comparison with GHCN-Daily stations (African countries only) | GHCN-Daily; ERA5-Land temperature; EHF row files |
| | `05_manuscript_checks.R` | Between-zone trend tests and other checks reported in the text | Main analysis outputs |
| Figures | `05_figures/01_hazard_figures.R` | Figs 1–2, Supplementary Figs S1–S3 | Main analysis outputs |
| | `02_zone_exposure_figures.R` | Figs 3–5, Supplementary Figs S5–S7 (saved as `FigS4`–`FigS6`) | Main analysis outputs; urbanisation legend |
| | `03_figure_S7.R` | Supplementary Fig. S8 (saved as `FigS7`) | Temperature screen and early-period outputs |
| | `04_figure_S8.R`, `05_figure_S8_both_runs.R` | Supplementary Fig. S4 and Table S5 (saved as `FigS8` and `Table_S14`) | Station evaluation outputs |
| Demographic exposure | `07_demographic_exposure/54_run_demographic_extension.R` (runs 51–53) | WorldPop age-sex and pregnancy download, exposure by population group, Supplementary Figs S9–S12 and Tables S15–S17 | Annual EHF metrics; WorldPop demographic estimates |
| Tables and assembly | `06_tables_assembly/01_collect_outputs.R`, `02_assemble_manuscript_items.R` | Collect outputs and assemble figures and tables by display item, under the earlier supplementary numbering (read-only) | All of the above |
| | `03_methods_signoff.py` | Read-only audit of saved outputs against statements in the Methods | Saved outputs |

Table 1 and the supplementary trend tables come from `03_main_analysis/02_gridcell_trends.R` and `03_zone_country_summaries.R`; the exposure and decomposition tables from scripts 04 to 06 in the same folder; the summer table (Table S4) from `04_sensitivity_evaluation/03_summer_vs_calendar.R`; the demographic tables (Tables S15–S17) from `07_demographic_exposure/`. The supplementary items were renumbered after these scripts were written, so outputs keep the earlier numbers; `docs/MANUSCRIPT_OUTPUT_MAP.md` gives the published number of every item.

## Notes on specific analyses

- **Baseline and periods.** Thresholds use 1971–2000. Trends are for 1971–2023 and 1991–2023. The input record is 1960–2024.
- **Summer sensitivity (Table S4).** The zone rows use the fixed 1961–1990 Köppen–Geiger map, as in Table 1. The Africa-wide rows were taken from an earlier run of the same script made with the 1991–2020 map setting; Africa-wide values do not depend on the zone map.
- **Station evaluation.** The primary run requires 85% of 1971–2000 days (19 of 233 candidate stations); the sensitivity run requires 70% (52 stations). Both fill gaps of up to three days and require 80% of days known in both sources per year. Stations outside Africa are excluded.
  ```bash
  cd 04_sensitivity_evaluation
  python 04_station_evaluation_ghcn.py fetch                       # needs internet
  python 04_station_evaluation_ghcn.py run --min-baseline 0.85 --min-year 0.80 --fill-gaps 3 --out <analysis>/validation_ghcn
  python 04_station_evaluation_ghcn.py run --min-baseline 0.70 --min-year 0.80 --fill-gaps 3 --out <analysis>/validation_ghcn_relaxed
  ```
  The script loads `02_ehf/01_compute_ehf.py`; pass `--scripts` if it is elsewhere. Redrawing Supplementary Fig. S4 and Table S5 needs only the saved `station_summary.csv` and `station_annual.csv`. Rerunning the comparison also needs the ERA5-Land temperature input, the EHF row files and the GHCN-Daily files.
- **Degree of urbanisation.** `inputs/urbanisation_L1_legend.csv` gives the class labels (1 rural, 2 urban cluster, 3 urban centre). Copy it to `<analysis>/population_exposure/` before running `05_figures/02_zone_exposure_figures.R`.
- **Output file names.** Some outputs keep the original stage numbers in their names (for example `Colour_limits_27.csv`), and comments inside the scripts may refer to stages by their original numbers. The table at the end of this file maps old names to new ones.

## Historical sensitivity analysis

The principal v3 baseline is 1971–2000. Supplementary Fig. S8 and Table S14 instead use the [corrected v2 workflow](04_sensitivity_evaluation/historical_baseline_1960_1990/README.md), with an inclusive 1960–1990 baseline and trends from 1961; that folder's README gives its Slurm and R steps. Keep the daily row files, because the diagnostics read the temperature thresholds from them. The figure combines these historical diagnostics with the v3 temperature screen. Synthetic checks of the row and annual writers and of the R readers passed on a six-cell test grid; the continental calculation was not repeated.

The row files of the run used in the manuscript record `implementation_sha256` = `13c33ba3aae89c4c138238e83270858eac7f512145f029814d27a8dcd32bdf6e`, the checksum of the original `12_corrected_EHF.py` (checked on Torch, 18 December 2026). The version in this repository differs from that file only in line 18, where the default project folder now reads `HEATWAVE_PROJECT`; setting that line back to `DEFAULT_ROOT = '/scratch/pma311/Heatwave_SSA'` reproduces the original byte for byte. Because the checksum changes with that line, rows written by the repository version cannot be mixed with the archived rows. The historical section of `docs/SOURCE_MANIFEST.csv` records the ten original archive members (UTC modification times; archive SHA-256 `09fe11ba10687cf50873e01ab4aa1c8324b3dec12a6cf661f79a783c77e9694d`), and the folder's `SHA256SUMS.txt` records the portable versions. The original validation log is unchanged.

## Known gaps

- **Partly tested after reorganisation.** The scripts ran on Torch from a single folder under their original names. File names, folders and the references between scripts were then changed for this repository. From the new layout, `00_shared/00_set_paths.R`, `05_figures/05_figure_S8_both_runs.R` (with `04_figure_S8.R` and the shared figure theme) and `06_tables_assembly/02_assemble_manuscript_items.R` ran on Torch against the saved outputs: the station figure (Supplementary Fig. S4) was redrawn for both station sets (19 and 52 stations) and all display items were found. This tests rendering and assembly from saved outputs, not an end-to-end rerun. The remaining scripts have not been rerun in this layout; Python and shell files pass a syntax check.
- **Demographic exposure.** `07_demographic_exposure/` is the WorldPop demographic extension package dated 2 December 2026 (checksums in its `SHA256SUMS.txt`), which was run on Torch for Supplementary Figs S9–S12 and Tables S15–S17. Its synthetic tests are in `tests_demographic_pipeline.R` and its validation record in `VALIDATION.txt`.
- **Temperature merge.** `01_inputs/06_merge_temperature.py` was written after the analysis to document how `Africa_Temp.nc` is assembled from the yearly downloads. It has been tested on synthetic files, and `02_ehf/01_compute_ehf.py` accepts its output, but it has not been rerun on the full record.
- **Original run notes.** `docs/README_v3.md` and `docs/README_figures.md` use the original script names and Torch folders.

## Software

Python 3.12 with `numpy`, `netCDF4` and `cftime` (`environment/requirements.txt`; the environment on Torch was named `ehf_v2_env` and was also used for the v3 analysis). The ERA5-Land download also needs `cdsapi` (`environment/requirements_download.txt`). R versions are recorded in `environment/R_sessionInfo.txt` and `environment/R_packages.csv` (written by `environment/save_R_session.R`). R with `data.table`, `terra`, `sf`, `ncdf4`, `ggplot2`, `patchwork` and `ragg`, plus `curl` and `jsonlite` for the WorldPop download.

## Credits

- The EHF method follows Nairn and Fawcett (2015), https://doi.org/10.3390/ijerph120100227, with calendar-day 90th-percentile thresholds; the heatwave metrics follow Perkins and Alexander (2013), https://doi.org/10.1175/JCLI-D-12-00383.1.
- Initial calculations used the `ehfheatwaves` package by Tammas Loughran (version 1.2, https://doi.org/10.5281/zenodo.5637520). The principal EHF results come from the study-specific implementation in `02_ehf/01_compute_ehf.py`.
- ERA5-Land: Muñoz-Sabater et al. (2021), https://doi.org/10.5194/essd-13-4349-2021; daily statistics product, https://doi.org/10.24381/cds.e9c9c792. Contains modified Copernicus Climate Change Service information.
- Köppen–Geiger maps: Beck et al. (2023), https://doi.org/10.1038/s41597-023-02549-6.
- Population: WorldPop Global1 and Global2 (R2025A, https://doi.org/10.5258/SOTON/WP00879).
- Station data: GHCN-Daily, Menne et al. (2012), https://doi.org/10.1175/JTECH-D-11-00103.1.

## How to cite

See `CITATION.cff`. Please cite the related article, the dataset and this code.

## Original and new script names

| Original name (on Torch) | Name in this repository |
|---|---|
| `16_config_helpers.R` | `00_shared/01_config_helpers.R` |
| `00_figure_theme.R` | `00_shared/02_figure_theme.R` |
| `06_inventory_download_worldpop.R` | `01_inputs/02_download_worldpop.R` |
| `24_complete_Africa_WorldPop.R` | `01_inputs/03_complete_africa_worldpop.R` |
| `17_prepare_Africa_domain.R` | `01_inputs/04_prepare_africa_domain.R` |
| `01_prepare_spatial_layers.R` | `01_inputs/05_prepare_spatial_layers_legacy.R` |
| `12_EHF_v3.py` | `02_ehf/01_compute_ehf.py` |
| `13_merge_EHF_v3.py` | `02_ehf/02_merge_ehf.py` |
| `35_validate_v3.py` | `02_ehf/03_validate_ehf.py` |
| `run_ehf_v3_merge.sh` | `02_ehf/job_ehf_merge.sh` |
| `run_ehf_v3_array.sh` | `02_ehf/job_ehf_rows.sh` |
| `run_ehf_v3_sample.sh` | `02_ehf/job_ehf_sample.sh` |
| `00_submit_v3.sh` | `02_ehf/submit_ehf_jobs.sh` |
| `17b_setup_v3_analysis.R` | `03_main_analysis/01_setup_analysis.R` |
| `18_gridcell_trends.R` | `03_main_analysis/02_gridcell_trends.R` |
| `19_climate_country_summaries.R` | `03_main_analysis/03_zone_country_summaries.R` |
| `25_population_heatwave_exposure.R` | `03_main_analysis/04_population_exposure.R` |
| `26_final_exposure_results.R` | `03_main_analysis/05_exposure_results.R` |
| `28_exposure_decomposition.R` | `03_main_analysis/06_exposure_decomposition.R` |
| `34_temperature_artefact_scan.R` | `04_sensitivity_evaluation/01_temperature_screen.R` |
| `32_early_period_diagnostics.R` | `04_sensitivity_evaluation/02_early_period_diagnostics.R` |
| `41_summer_vs_calendar.R` | `04_sensitivity_evaluation/03_summer_vs_calendar.R` |
| `44_validation_ghcn.py` | `04_sensitivity_evaluation/04_station_evaluation_ghcn.py` |
| `31_manuscript_checks.R` | `04_sensitivity_evaluation/05_manuscript_checks.R` |
| `run_validation_ghcn.sh` | `04_sensitivity_evaluation/job_station_evaluation.sh` |
| `27_hazard_figures.R` | `05_figures/01_hazard_figures.R` |
| `29_zone_exposure_figures.R` | `05_figures/02_zone_exposure_figures.R` |
| `43_figure_S7.R` | `05_figures/03_figure_S7.R` |
| `45_figure_S8.R` | `05_figures/04_figure_S8.R` |
| `run_figure_S8_both.R` | `05_figures/05_figure_S8_both_runs.R` |
| `30_collect_for_manuscript.R` | `06_tables_assembly/01_collect_outputs.R` |
| `42_assemble_manuscript_items.R` | `06_tables_assembly/02_assemble_manuscript_items.R` |
| `46_manuscript_methods_signoff.py` | `06_tables_assembly/03_methods_signoff.py` |
| `12_corrected_EHF.py` (historical v2) | `04_sensitivity_evaluation/historical_baseline_1960_1990/12_corrected_EHF.py` |
| `12_full_EHF.sbatch` (historical v2) | `04_sensitivity_evaluation/historical_baseline_1960_1990/12_full_EHF.sbatch` |
| `12_sample_EHF.sbatch` (historical v2) | `04_sensitivity_evaluation/historical_baseline_1960_1990/12_sample_EHF.sbatch` |
| `13_validate_corrected_EHF.py` (historical v2) | `04_sensitivity_evaluation/historical_baseline_1960_1990/13_validate_corrected_EHF.py` |
| `14_merge_EHF.sbatch` (historical v2) | `04_sensitivity_evaluation/historical_baseline_1960_1990/14_merge_EHF.sbatch` |
| `14_merge_annual_rows.py` (historical v2) | `04_sensitivity_evaluation/historical_baseline_1960_1990/14_merge_annual_rows.py` |
| `15_validate_corrected_outputs.R` (historical v2) | `04_sensitivity_evaluation/historical_baseline_1960_1990/15_validate_corrected_outputs.R` |
