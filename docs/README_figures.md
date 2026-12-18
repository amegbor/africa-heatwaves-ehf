# Manuscript figure scripts

Put all four `.R` files in one folder on the HPC, for example `Heatwave_Africa_scripts/`. If you use a different folder, set `FIG_SCRIPTS` to its path. Run the scripts in this order:

```r
Sys.setenv(FIG_JOURNAL = 'nature_climate_change')  # also: nature_communications, npj, pnas, earths_future, erl
source('28_exposure_decomposition.R')   # once; writes tables only (journal-independent)
source('27_hazard_figures.R')           # Figs 1-2, S1-S3
source('29_zone_exposure_figures.R')    # Figs 3-5, S4-S6
```

Outputs go to `Analysis_Africa_corrected_v2/manuscript_figures/<journal>/`. Each figure is written as:

- a vector PDF, for submission
- a TIFF at the journal's resolution
- a 150 dpi preview PNG

Each journal gets its own folder, so changing `FIG_JOURNAL` and re-running never overwrites another journal's figures.

## Main figures

| Figure | Content | Source |
|---|---|---|
| 1 | Five-index decade-change maps, with stage-19 Africa-wide annual series and OLS–HAC slopes | 27 |
| 2 | HWF trend maps (1961–2023 and 1991–2023); dots mark non-significant blocks in every panel; plus % of tested area significant | 27 |
| 3 | HWF anomaly matrix by climatic zone, plus OLS–HAC forest plots (HWF, HWN, HWD) | 29 |
| 4 | Exposure per resident and person-days (Global1 and Global2 kept separate), urbanisation classes, exposure map, residents by HWF trend | 29 |
| 5 | Hazard, population and interaction contributions by zone; window sensitivity, release comparison on identical windows, and Global2 recent period | 28 + 29 |

## Supplementary figures

| Figure | Content |
|---|---|
| S1a, S1b | Five-index atlas: 2014–2023 mean and trends for both periods |
| S2 | Exact cell-level significance |
| S3 | HWM/HWA sensitivity: stage-19 series against fixed-cell sets |
| S4 | Köppen–Geiger map and class cross-tabulation |
| S5 | Zone trends for HWM and HWA |
| S6 | Global1 and Global2 values in the overlap years |

## Before the first run of script 29: urbanisation legend

The class names come from the product documentation. They are never inferred from the data. Your exposure tables contain L1 codes 1, 2 and 3, plus NA for unclassified residents. Look up what 1, 2 and 3 mean in the README or legend shipped with the WorldPop degree-of-urbanisation files (doi:10.5258/SOTON/WP00879). Then create `Analysis_Africa_corrected_v2/population_exposure/urbanisation_L1_legend.csv`:

```
code,label,source
1,<Rural | Urban cluster | Urban centre>,<document and page you read it from>
2,...
3,...
```

If the file is missing, script 29 stops and writes `Urbanisation_legend_lookup.txt`. That file lists the manifest record and any documentation files it found, to help you locate the legend.

## Checks that stop the run

- The recomputed Africa series must match stage 19 for every index. This validates cell order, area weights and years.
- The trend estimator must reproduce the stage-19 Africa HWF slope and standard error. The scripts use your `16_config_helpers.R` `trend()` when it can be sourced; otherwise they fall back to a replica of the script-26 estimator.
- The decomposition identity must hold to 1e-6.
- Country/territory coverage must be identical across all years of both windows.
- Population caches must exist for every country-year in scope.
- The urbanisation legend must be supplied from the product documentation (see below), and every observed code must appear in it.

## Files to review after each run

| File | What it tells you |
|---|---|
| `Figure_size_audit.csv` | Each figure's height against the journal maximum, and TIFF size against any file-size limit |
| `Colour_limits_27.csv`, `Colour_limits_29.csv` | Display limits for every colour scale and how many cells fall outside them |
| `Figure_legends_draft_27.md`, `Figure_legends_draft_29.md` | Draft legends with the computed numbers filled in |
| `FIGURE_METHODS_27.txt`, `FIGURE_METHODS_29.txt`, `exposure_decomposition/METHODS_decomposition.txt` | Methods notes |

## Settings you may change

| Setting | Default | Effect |
|---|---|---|
| `FIX_MIN_FRAC` | `1,0.8` | Fixed-cell sets for the HWM/HWA sensitivity in Fig. S3 only: cells with values in these shares of years. |
| `STIPPLE` | `nonsig` | `nonsig`: dots mark non-significant blocks in every map. `none`: no dots; significance shown in Fig. S2 and Fig. 2c. |
| `FIG2_SCALE` | `shared` | `shared`: Fig. 2a,b use one colour scale and one colour bar. `separate`: each panel has its own bins. |
| `FIG2_BINS` | `10` | Number of positive colour steps in Fig. 2a,b; the negative side uses the same step and only as many bins as the negative trends need. |
| `FIG_DPI` | `600` | TIFF resolution (LZW compression) for every journal. |
| `FIG_FONT` | Arial if installed, otherwise Liberation Sans | Overrides the font. |
| `FIG_JOURNAL` | `nature_climate_change` | Selects the journal profile. |

Journal profiles are defined in `00_figure_theme.R`:

- **Nature portfolio:** 183 mm wide, 170 mm maximum height for main figures, 5–7 pt text, 10 MB file limit. TIFFs are written at 600 dpi; Nature's guide asks for at most 300 dpi, so the size audit flags files over 10 MB, and the vector PDF should be the submitted file.
- **PNAS:** 178 mm wide, 225 mm maximum height.
- **AGU and IOP:** conservative working values.

Confirm the values against the chosen journal's current instructions before submission.

`26_final_exposure_results.R` is still needed for its tables. Its base-R figures are superseded by script 29. The figure part of the old `27_manuscript_spatial_figures.R` is replaced by the new script 27.
