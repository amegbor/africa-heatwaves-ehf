# WorldPop demographic extension for the Africa EHF manuscript

This addition uses the **existing EHF v3 calendar-year heatwave outputs**. It does not rerun EHF, change the main manuscript results, modify the curated data deposit, or overwrite the earlier WorldPop inventory.

## Contents

| Script | Purpose |
|---|---|
| `50_demographic_helpers.R` | Shared configuration, age-band definitions, count validation and summary functions |
| `51_download_worldpop_demographics.R` | Inventory, validate and download the exact WorldPop age-sex, all-age benchmark and pregnancy GeoTIFFs |
| `52_demographic_heatwave_exposure.R` | Aggregate counts to the existing supported heat grid; calculate age-sex and pregnancy-weighted exposure |
| `53_demographic_tables_figures.R` | Supplementary source tables and four figures; TIFF at 600 dpi, PNG previews, and optional PDFs |
| `54_run_demographic_extension.R` | Runner for inventory, download, analysis or all stages |
| `run_demographic_extension.sbatch` | Optional Slurm wrapper; account supplied at submission |
| `tests_demographic_pipeline.R` | Synthetic integration tests; no WorldPop downloads or changes to project inputs |

## Inputs already on Torch

Root defaults to `/scratch/pma311/Heatwave_SSA`.

- `EHF_v3_output/EHF_yearly_calendar.nc`: `HWF_EHF[lon,lat,time]`, year coordinate, HWF in days.
- `Analysis_Africa_v3/spatial/Africa_cells.csv`: `cell`, `kg_1961_1990`, `kg_1991_2020`.
- `Analysis_Africa_v3/spatial/template.tif`: the existing heat-grid template, with native longitude and latitude orientation.
- `Data/WorldPop/Inventory/worldpop_manifest_Africa.csv`: existing selected Global2 country scope and paths to reusable all-age population rasters.
- For figures: `Analysis_Africa_v3/summaries/calendar_HWF_EHF_climate_rankings.csv`, including `climate_period`, `group_name`, `support_screen`. The existing stage-19 support screen is reused; no new zone-support definition is invented.

These scripts deliberately **ignore `EHF_ANALYSIS_DIR`** so a previous summer-sensitivity setting cannot redirect this extension. `DEMOG_REFERENCE_MANIFEST` can explicitly replace the old-manifest input. The defaults use the Africa manifest, not the earlier SSA-only manifest.

R packages: `data.table`, `terra`, `ncdf4`, `curl`, `jsonlite`, `ggplot2`. No new Python installation is needed. TIFF export needs a working R bitmap device, as used for the existing figures. PDF export uses Cairo; disable with `DEMOG_PDF='false'` if Cairo PDF is unavailable.

## Install and run in RStudio

Unzip this folder into:

`/scratch/pma311/Heatwave_SSA/New_Figures_Code/WorldPop_demographic_extension/`

Keep all scripts together. `source()` resolves helpers next to the script; setting the working directory is unnecessary.

```r
scripts <- '/scratch/pma311/Heatwave_SSA/New_Figures_Code/WorldPop_demographic_extension'
Sys.setenv(HEATWAVE_PROJECT = '/scratch/pma311/Heatwave_SSA')
Sys.unsetenv(c('DEMOG_ISO3', 'DEMOG_MAX_FILES'))

# 1. Build the catalogue. Does not download rasters.
Sys.setenv(DEMOG_MODE = 'inventory')
source(file.path(scripts, '51_download_worldpop_demographics.R'))

# 2. Download all inventoried, available files; safe to resume.
Sys.setenv(DEMOG_MODE = 'download')
source(file.path(scripts, '51_download_worldpop_demographics.R'))

# 3. Calculate the exposure extension and make tables/TIFF figures.
source(file.path(scripts, '52_demographic_heatwave_exposure.R'))
source(file.path(scripts, '53_demographic_tables_figures.R'))
```

For a single-command run after installation:

```r
Sys.setenv(DEMOG_STAGE = 'all')
source(file.path(scripts, '54_run_demographic_extension.R'))
```

Run substantial downloads and aggregation in an allocated session or a batch job, rather than a login node. Downloading all age bands may involve tens of thousands of files; inventory prints the exact count. There is no validated one-day runtime estimate.

## Optional Slurm execution

The wrapper does not guess an R module. In your existing RStudio session obtain the Rscript path:

```r
file.path(R.home('bin'), 'Rscript')
```

In a Torch shell set `R_SCRIPT_BIN` to the returned path, or load the same R module if `Rscript` is already available. Then:

```bash
scripts=/scratch/pma311/Heatwave_SSA/New_Figures_Code/WorldPop_demographic_extension
mkdir -p /scratch/pma311/Heatwave_SSA/Logs
sbatch --account=torch_pr_785_general \
  --output=/scratch/pma311/Heatwave_SSA/Logs/ehf_demographic_%j.out \
  --error=/scratch/pma311/Heatwave_SSA/Logs/ehf_demographic_%j.err \
  "$scripts/run_demographic_extension.sbatch" "$scripts" all
```

The final argument can be `inventory`, `download`, `analysis`, or `all`. Use `download` only after an inventory exists. To resume an interrupted all-stage job, use `all` again; cached catalogue responses and validated existing downloads are retained. Increase the requested time or select your usual partition if required by your account/queue. The script directory is supplied explicitly to avoid Slurm spool-path problems.

## Download scope and products

- **Age-sex:** Global2 R2025A v1, constrained **UN-adjusted** 1-km country rasters, 2015–2023. Catalogue alias `G2_CN_Age_R25A_1km`; DOI `10.5258/SOTON/WP00842`. Only `_R2025A_UA_v1.tif` files are accepted. All 20 age bands for females and males are selected: `00` (<1 year), `01` (1–4), `05`, `10`, …, `90` (90+). The inventory does not also download both-sex age files, which would duplicate counts.
- **All-age benchmark:** corresponding Global2 R2025A v1 UN-adjusted constrained country population, DOI `10.5258/SOTON/WP00840`, same years. The existing manifest's local files are reused when filenames match this exact variant; otherwise explicit catalogue links are downloaded.
- **Pregnancies:** WorldPop version 3, DOI `10.5258/SOTON/WP00719`, direct 1-km GeoTIFFs for **2015, 2017 and 2020** by default. This avoids continental ZIP/7z downloads. Reference years 2000, 2005 and 2010 can be added explicitly. This is a separate product and is not spliced into Global2 population totals.

Official sources:

- https://hub.worldpop.org/project/categories?id=8
- https://hub.worldpop.org/geodata/listing?id=139
- https://data.worldpop.org/repo/prj/Global_2015_2030/R2025A/doc/Global2_Release_Statement_R2025A_v1.pdf
- https://data.worldpop.org/GIS/Pregnancies/Malaria_project/v3/readme.pdf
- https://data.worldpop.org/GIS/Pregnancies/Malaria_project/v3/

New rasters and their catalogue are saved under `Data/WorldPop/Demographic_extension/`. Source JSON/HTML responses are cached, links and DOIs are saved in the manifest, and validated downloads are logged with MD5 hashes. Each new raster is scanned for readable pixels and non-negative counts, WGS84 longitude/latitude coordinates, and 30 arc-second resolution. A failed request stops or is logged as a failure; it is not interpreted as an unavailable country. API pagination is rejected rather than silently truncated. An existing corrupt file fails visibly; replace/quarantine it before rerunning. `.partial` files are retried from the beginning, not assumed complete.

## Analysis and interpretation

The new results go to **`Analysis_Africa_v3/demographic_exposure/`**.

1. Assign each valid source population pixel centre to its containing native heat cell and sum counts, matching stage 25. Do not bilinearly resample counts, multiply by administrative fractions, or redistribute people outside the supported domain.
2. Use fixed country scope across all requested years, separately for age-sex and pregnancies. A country lacking any required catalogue entry is excluded across that product's full requested period and listed explicitly. Available-but-undownloaded files stop the analysis; they never silently shrink the scope. Pregnancy coverage is likely smaller than Global2 and must not be described as complete Africa.
3. Preserve missing heat separately from zero-event heat. Calculate each denominator from population in cells with valid HWF.
4. Aggregate females, males and both sexes into four disjoint categories: **0–4, 5–14, 15–64 and ≥65**, plus all ages. **Women 15–49** is an additional overlapping group; never add it to the four age-category totals. It is not a pregnancy proxy.
5. For residents calculate counts in cells with HWF>0, person-days `sum(N × HWF)`, and population-weighted HWF `sum(N × HWF)/sum(N)`. Results include country, covered-Africa and climatic-zone summaries. Country attribution follows WorldPop national rasters, as in stage 25.
6. Compare the sum of all age-sex bands with the matching all-age raster; report national and zone differences without rescaling. The analysis stops if a national assigned-population discrepancy exceeds **0.5%**, configurable with `DEMOG_TOTAL_TOLERANCE`. This is a data-reconciliation tolerance, not a claim about population-estimate accuracy. Use the total-population raster as the benchmark for group exposure contrasts.
7. Report group HWF differences/ratios against all ages. The zone representation ratio is the group's share of a zone's population divided by its share of the covered national/Africa population. Thus a value above 1 indicates demographic overrepresentation in that zone, not greater biological susceptibility.
8. Use **fixed 1961–1990 Köppen zones** for the main extension and fixed 1991–2020 zones as a separate sensitivity; do not switch membership through time. All classes and unclassified cells remain in tables; figures apply the existing stage-19 support screen.
9. Pregnancy-weighted annual HWF is `sum(Q × HWF)/sum(Q)` at each reference year. `Q` represents estimated annual pregnancies, not women pregnant on each heatwave day. It is a geographical weighting indicator, not exposure during gestation. Pregnancy `person_days` is deliberately missing. The weighting numerator is called `pregnancy_weighting_sum`, never pregnant-woman person-days. No fetal, trimester-specific or health-outcome interpretation is justified.
10. No short-series significance testing, 1971–2023 demographic back-extrapolation, new hazard decomposition, outdoor-work inference or health-impact estimation is added. Endpoint differences are descriptive and may reflect the particular years' weather. Use the existing long-term hazard findings for the manuscript's trend conclusions.

The analyses allocate the same gridded outdoor hazard to residents in a heat cell. Differences between demographic groups arise from where modelled populations live. They do not establish differences in personal exposure, vulnerability or health outcomes. Demographic estimates are modelled; no uncertainty intervals are manufactured from raster spatial spread.

## Main outputs

| Output | Meaning |
|---|---|
| `age_sex_exposure_annual.csv` | Country, covered-Africa and zone results, all groups/sexes/years; both climate maps |
| `pregnancy_weighted_exposure_snapshots.csv` | Separate pregnancy-weighted indicators, if supported countries are available |
| `country_year_scope.csv` | Exactly which product/countries/years are represented |
| `excluded_country_years.csv` | Catalogue incompleteness and excluded countries |
| `missing_downloads.csv` | Available inputs that still need downloading; must be empty to proceed |
| `age_sum_vs_total_population_audit.csv` | Band-total versus all-age reconciliation, including exposure differences |
| `METHODS_demographic_exposure.txt`, `R_sessionInfo.txt` | Analysis details and R environment |
| `RUN_COMPLETE.json` | Successful-run inputs, countries, years and hashes; absence means the latest run did not finish |
| `manuscript_items/` | CSV tables/source data, TIFFs, previews, optional PDFs, draft caption notes |

Column notes: `count_assigned` is count inside the supported heat domain; `count_with_valid_heat` is the exposure denominator; `weighted_HWF` is days per resident or pregnancy-weighted annual days; `group_share_of_population` is a fraction, not a percentage; `zone_representation_ratio` is dimensionless. `source_count` and `count_outside_domain` apply to national/Africa rows and are intentionally missing in zone rows.

The primary tables/figures are named descriptively, not assigned new manuscript Figure S numbers. Cite their actual scope and product years in captions. Pregnancy outputs should not be combined with age-sex outputs to form one total because the groups and products overlap.

## Useful settings

All lists are **comma-separated**, not R ranges (e.g. `2015,2016,2017`, not `2015:2017`).

| Variable | Default / use |
|---|---|
| `HEATWAVE_PROJECT` | `/scratch/pma311/Heatwave_SSA` |
| `DEMOG_MAIN_ANALYSIS` | `<root>/Analysis_Africa_v3` |
| `DEMOG_REFERENCE_MANIFEST` | Existing Africa WorldPop manifest |
| `DEMOG_HEAT_FILE` | Existing v3 calendar NetCDF; can explicitly point at the curated static copy |
| `DEMOG_MODE` | `inventory`; also `download`, `both` |
| `DEMOG_AGE_YEARS` | Every year 2015–2023 |
| `DEMOG_PREG_YEARS` | `2015,2017,2020` |
| `DEMOG_PREGNANCY` | `true`; set `false` for age-sex only |
| `DEMOG_ISO3` | All countries present in the existing selected Global2 Africa manifest; optional test subset |
| `DEMOG_MAX_FILES` | No cap; optional downloader-only trial cap. Unset before the full download |
| `DEMOG_REFRESH` | `false`; set `true` to refresh catalogue responses |
| `DEMOG_OUT` | `<main>/demographic_exposure` |
| `DEMOG_CLIMATE_PERIOD` | `1961_1990` for figures; `1991_2020` for an alternative zone view |
| `DEMOG_DPI`, `DEMOG_PDF`, `DEMOG_FONT` | `600`, `true`, `sans` |
| `R_SCRIPT_BIN` | Optional exact Rscript path for Slurm |

For the alternative climate-map figures, use a separate output copy or save/rename the main figure set first: figure names for the timeline and sex comparisons are shared because they do not depend on the zone map. Raw exposure tables already contain both maps and do not need recomputing.

## Validation performed for this delivery

The synthetic test exercises actual R/terra/ncdf4 processing, not a replica in another language: pixel-centre assignment, count conservation, no-event zeros versus missing heat, fixed national scope, age memberships, all-age benchmarking, pregnancy labelling, four TIFF exports, cached restart equivalence and a missing-download failure. The catalogue adapter was checked against the live Ghana Global2 age-sex and total-population API metadata and the pregnancy directory listing. See `VALIDATION.txt` for the final live-download test result. Full continental inputs are on your HPC and have not been processed here.

Run the synthetic test if desired with `Rscript tests_demographic_pipeline.R /absolute/path/to/WorldPop_demographic_extension` from an allocated R environment. It creates only a temporary project. Normal use does not require running tests first.

The new scripts and documentation were prepared with AI assistance and executed on synthetic inputs; authors should review the resulting HPC scope, reconciliation audit and substantive outputs before reporting them in the manuscript. Preserve the source WorldPop attribution and applicable dataset terms. These scripts are new analysis-extension code; they do not copy Loughran's EHF implementation.
