# Manuscript display items and the scripts that produce them

The Supplementary Information was renumbered after the figure and assembly scripts were written. The scripts and their output files keep the earlier numbers; this table gives the published number of each item, the output it comes from and the script that writes that output. Paths in the "Output" column are relative to the analysis folder (`Analysis_Africa_v3/` on Torch) unless stated.

## Main text

| Published item | Content | Output (internal name) | Script |
|---|---|---|---|
| Fig. 1 | Heatwave change across Africa, 1971–2023 | `Fig1_hazard_change_and_series` | `05_figures/01_hazard_figures.R` |
| Fig. 2 | Trends in heatwave days and the area with significant change | `Fig2_HWF_trend_significance` | `05_figures/01_hazard_figures.R` |
| Fig. 3 | Heatwave change by climatic zone | `Fig3_climatic_zone_contrasts` | `05_figures/02_zone_exposure_figures.R` |
| Fig. 4 | Residential heatwave exposure | `Fig4_population_exposure` | `05_figures/02_zone_exposure_figures.R` |
| Fig. 5 | Contributions to the change in exposure | `Fig5_exposure_drivers` | `05_figures/02_zone_exposure_figures.R` |
| Table 1 | HWF trends by climatic zone | `summaries/calendar_HWF_EHF_climate_rankings.csv` (earlier "Table 2") | `03_main_analysis/03_zone_country_summaries.R` |

## Supplementary figures

| Published item | Content | Output (internal name) | Script |
|---|---|---|---|
| Fig. S1a, S1b | Five-index atlas | `FigS1a_atlas_HWF_HWN_HWD`, `FigS1b_atlas_HWM_HWA` | `05_figures/01_hazard_figures.R` |
| Fig. S2 | Cell-level significance of trends | `FigS2_cell_significance` | `05_figures/01_hazard_figures.R` |
| Fig. S3 | Sensitivity of HWM and HWA to where heatwaves occur | `FigS3_intensity_composition` | `05_figures/01_hazard_figures.R` |
| Fig. S4 | Evaluation against GHCN-Daily stations | `FigS8_validation_GHCN` | `05_figures/04_figure_S8.R`, `05_figure_S8_both_runs.R` (data: `04_sensitivity_evaluation/04_station_evaluation_ghcn.py`) |
| Fig. S5 | Köppen–Geiger climatic zones | `FigS4_Koppen_classes` | `05_figures/02_zone_exposure_figures.R` |
| Fig. S6 | Zone trends in mean event magnitude and peak amplitude | `FigS5_zone_trends_HWM_HWA` | `05_figures/02_zone_exposure_figures.R` |
| Fig. S7 | Population release comparison | `FigS6_population_release_overlap` | `05_figures/02_zone_exposure_figures.R` |
| Fig. S8 | The 1964–1967 temperature inhomogeneity in ERA5-Land | `FigS7_ERA5Land_1964_1967` | `05_figures/03_figure_S7.R` (inputs: `04_sensitivity_evaluation/historical_baseline_1960_1990/`, v2 zone summaries and spatial inputs, `02_early_period_diagnostics.R`, v3 temperature screen) |
| Fig. S9 | Heatwave days by population group, 2015–2023 | `Fig_demographic_exposure_time_series` | `07_demographic_exposure/53_demographic_tables_figures.R` |
| Fig. S10 | Population-group differences by climatic zone, 2023 | `Fig_demographic_zone_contrasts_1961_1990` | `07_demographic_exposure/53_demographic_tables_figures.R` |
| Fig. S11 | Females and males within age groups | `Fig_age_specific_sex_comparison` | `07_demographic_exposure/53_demographic_tables_figures.R` |
| Fig. S12 | Pregnancy-weighted heatwave days by climatic zone | `Fig_pregnancy_weighted_HWF_1961_1990` | `07_demographic_exposure/53_demographic_tables_figures.R` |

## Supplementary tables

| Published item | Content | Output (internal name; earlier number) | Script |
|---|---|---|---|
| Table S1 | Africa-wide trends, all indices | `final_synthesis/Table_combined_heatwave_trends.csv` (S1) | `03_main_analysis/05_exposure_results.R` |
| Table S2 | Share of tested area with significant trends | `Table_significant_area.csv` (S2) | `05_figures/01_hazard_figures.R` |
| Table S3 | HWM and HWA trends on different cell sets | `Table_Africa_series_trends.csv`, `Table_HWM_HWA_fixed_cell_sensitivity.csv` (S6) | `05_figures/01_hazard_figures.R` |
| Table S4 | Calendar year against hemispheric summer | `summer_sensitivity/comparison/Table_S13_summer_vs_calendar.csv` (S13) | `04_sensitivity_evaluation/03_summer_vs_calendar.R` |
| Table S5 | Validation against GHCN-Daily stations | `Table_S14_validation_stations.csv` (S14) | `05_figures/04_figure_S8.R`, `05_figure_S8_both_runs.R` |
| Table S6 | Zone trends in heatwave number and longest duration | `Table_zone_trends_Fig3.csv` (S3) | `05_figures/02_zone_exposure_figures.R` |
| Table S7 | Zone trends in magnitude and amplitude | `Table_zone_trends_FigS5.csv` (S4) | `05_figures/02_zone_exposure_figures.R` |
| Table S8 | Differences in trend between main climate groups | `manuscript_checks/Check1_between_zone_trend_differences.csv` (S5) | `04_sensitivity_evaluation/05_manuscript_checks.R` |
| Table S9 | Population of the analysed countries inside the supported domain | `final_synthesis/Table_population_coverage.csv` (S12) | `03_main_analysis/05_exposure_results.R` |
| Table S10 | Mean annual exposure by climatic zone, 2015–2023 | `final_synthesis/Table_climate_exposure_2015_2023.csv` (S9) | `03_main_analysis/05_exposure_results.R` |
| Table S11 | Decomposition of the change in exposure, covered Africa | `exposure_decomposition/Table_exposure_decomposition.csv` (S7) | `03_main_analysis/06_exposure_decomposition.R` |
| Table S12 | Decomposition by climatic zone | `exposure_decomposition/Table_exposure_decomposition.csv` (S8) | `03_main_analysis/06_exposure_decomposition.R` |
| Table S13 | Years flagged by the annual temperature screen | `qc_artefact_scan/flagged_area_by_year.csv` (S10) | `04_sensitivity_evaluation/01_temperature_screen.R` |
| Table S14 | Sensitivity of trends to baseline and start year | `EARLY_PERIOD_SUMMARY.txt` of the 1960–1990 baseline run, with `Table_combined_heatwave_trends.csv` (S11) | `04_sensitivity_evaluation/02_early_period_diagnostics.R` (1960–1990 baseline run: `04_sensitivity_evaluation/historical_baseline_1960_1990/`, v2 zone summaries and spatial inputs) |
| Table S15 | Population-weighted heatwave days by population group | `Source_data_age_sex_all_years.csv` | `07_demographic_exposure/53_demographic_tables_figures.R` |
| Table S16 | Population, heatwave days and group shares by climatic zone, 2023 | `Table_age_sex_exposure_2023_1961_1990.csv` | `07_demographic_exposure/53_demographic_tables_figures.R` |
| Table S17 | Pregnancy-weighted heatwave days and estimated pregnancies by zone | `Table_pregnancy_weighted_exposure.csv` | `07_demographic_exposure/53_demographic_tables_figures.R` |

`06_tables_assembly/02_assemble_manuscript_items.R` collects these outputs under the earlier numbers (Figs S1–S8, Tables S1–S14). The demographic items (Figs S9–S12, Tables S15–S17) are written by `07_demographic_exposure/` and are not collected by the assembly script.

Source data for Figs 1–5 are assembled by `06_tables_assembly/02_assemble_manuscript_items.R`. The workbooks submitted with the manuscript were rebuilt from those outputs with identical values, because the workbooks written by the script referred to internal drawing files that they did not contain.
