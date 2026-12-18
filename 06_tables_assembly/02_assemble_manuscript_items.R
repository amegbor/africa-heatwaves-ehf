# 02_assemble_manuscript_items.R
# Read-only. Collects every figure and table used in the manuscript and the Supplementary
# Information into one folder, organised by display item, and writes a checklist of what was
# found, what is missing and what may be out of date. Changes no data.
#
# Run on the HPC after scripts 27, 29, 31, 34 and 41:
#   setwd('/scratch/pma311/Heatwave_SSA/New_Figures_Code/')
#   Sys.setenv(FIG_JOURNAL = 'nature_climate_change')
#   source('02_assemble_manuscript_items.R')
#
# Output: Analysis_Africa_v3/manuscript_items/<journal>/   (rebuilt on every run)
#   01_Main_figures/            Fig1-Fig5: .pdf (vector), .tiff (print), _preview.png
#   02_Main_tables/             source CSVs for Tables 1 and 2
#   03_Supplementary_figures/   Figs S1-S8 (S7 from 43, S8 from 44-45)
#   04_Supplementary_tables/    source CSVs for Tables S1-S14 (+ Supplementary_Tables_sources.xlsx if openxlsx is installed)
#   05_Source_data/             per-figure data behind the non-map panels (check journal rules)
#   06_Legends_and_audits/      draft legends, figure methods, colour limits, size audit, session info, check summaries
#   07_Submission/              upload-ready names: Fig1-5 and Supplementary_Fig_S1a-S8 (.pdf, .tiff),
#                               Source_Data_Fig1-5 (.xlsx), Supplementary_Data_1 (stations), SUBMISSION_FILES.csv (with MD5)
# Copies are verified by size; the folder is rebuilt on each run (analysis outputs are never modified).
# Do not set EHF_ANALYSIS_DIR for this script unless needed: it persists in the R session and redirects later scripts.
#   CHECKLIST.csv, CHECKLIST.txt
# Optional zips (in Analysis_Africa_v3/manuscript_items/):
#   Sys.setenv(MS_SUBMISSION_ZIP = 'true')  -> submission_<journal>.zip: 07_Submission without TIFFs (add MS_SUBMISSION_TIFF = 'true' to include main and supplementary TIFFs)
#   Sys.setenv(MS_ITEMS_ZIP = 'true')       -> manuscript_items_<journal>.zip: previews, CSVs and text only

local({
  suppressPackageStartupMessages(library(data.table))
  root    <- Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA')
  an      <- Sys.getenv('EHF_ANALYSIS_DIR', file.path(root, 'Analysis_Africa_v3'))
  v2      <- file.path(root, 'Analysis_Africa_corrected_v2')
  journal <- Sys.getenv('FIG_JOURNAL', 'nature_climate_change')
  fig     <- file.path('manuscript_figures', journal)
  out     <- file.path(an, 'manuscript_items', journal)
  if (!dir.exists(an)) stop('Analysis folder not found: ', an)
  if (dir.exists(out)) unlink(out, recursive = TRUE)
  dir.create(out, recursive = TRUE)

  A  <- function(...) file.path(an, ...)          # v3 analysis paths
  F  <- function(x) A(fig, x)                     # figure-script outputs
  V2 <- function(...) file.path(v2, ...)          # v2 early-period diagnostics (Fig. S7, Table S11)

  # ------------------------------------------------------------------ item list
  # depends: the result files an item is drawn from (a vector); the item is flagged if it is older than the
  # NEWEST of them. This covers each figure's main inputs; it does not prove the figure used the latest run.
  figs <- function(stem) c(F(paste0(stem, '.pdf')), F(paste0(stem, '.tiff')), F(paste0(stem, '_preview.png')))
  lf   <- function(dir, pattern) list.files(dir, pattern = pattern, full.names = TRUE)
  AGG  <- A('summaries', 'calendar_HWF_EHF_aggregate_trends.csv')
  HAZ  <- c(lf(A('trends'), '^calendar_.*[.]csv$'), lf(A('summaries'), '^calendar_.*[.]csv$'))
  EXPO <- lf(A('population_exposure'), '[.]csv$')
  DEC  <- lf(A('exposure_decomposition'), '[.]csv$')
  items <- list(
    # main figures
    list('Fig. 1', '01_Main_figures', figs('Fig1_hazard_change_and_series'), HAZ),
    list('Fig. 2', '01_Main_figures', figs('Fig2_HWF_trend_significance'), HAZ),
    list('Fig. 3', '01_Main_figures', figs('Fig3_climatic_zone_contrasts'), HAZ),
    list('Fig. 4', '01_Main_figures', figs('Fig4_population_exposure'), c(EXPO, HAZ)),
    list('Fig. 5', '01_Main_figures', figs('Fig5_exposure_drivers'), DEC),
    # main tables
    list('Table 1', '02_Main_tables', c(A('final_synthesis', 'Table_combined_heatwave_trends.csv'),
      A('final_synthesis', 'Table_endpoint_changes.csv'), F('Table_significant_area.csv')), NA),
    list('Table 2', '02_Main_tables', c(AGG, A('summaries', 'calendar_HWF_EHF_climate_rankings.csv')), NA),
    # supplementary figures
    list('Fig. S1a', '03_Supplementary_figures', figs('FigS1a_atlas_HWF_HWN_HWD'), HAZ),
    list('Fig. S1b', '03_Supplementary_figures', figs('FigS1b_atlas_HWM_HWA'), HAZ),
    list('Fig. S2', '03_Supplementary_figures', figs('FigS2_cell_significance'), HAZ),
    list('Fig. S3', '03_Supplementary_figures', figs('FigS3_intensity_composition'), HAZ),
    list('Fig. S4', '03_Supplementary_figures', figs('FigS4_Koppen_classes'), NA),
    list('Fig. S5', '03_Supplementary_figures', figs('FigS5_zone_trends_HWM_HWA'), HAZ),
    list('Fig. S6', '03_Supplementary_figures', figs('FigS6_population_release_overlap'), EXPO),
    list('Fig. S7', '03_Supplementary_figures', c(figs('FigS7_ERA5Land_1964_1967'), F('FigS7_notes.txt')),
      c(A('qc_artefact_scan', 'z_by_cell_1964_1967.csv'), V2('manuscript_checks', 'early_period', c('A_daily_tmean_T90.csv',
        'B_annual_anomalies_rows.csv', 'E_change_maps_data.csv')))),
    list('Fig. S8', '03_Supplementary_figures', figs('FigS8_validation_GHCN'), lf(A('validation_ghcn'), '[.]csv$')),
    # supplementary tables
    list('Table S1',  '04_Supplementary_tables', A('final_synthesis', 'Table_combined_heatwave_trends.csv'), NA),
    list('Table S2',  '04_Supplementary_tables', F('Table_significant_area.csv'), NA),
    list('Table S3',  '04_Supplementary_tables', F('Table_zone_trends_Fig3.csv'), NA),
    list('Table S4',  '04_Supplementary_tables', F('Table_zone_trends_FigS5.csv'), NA),
    list('Table S5',  '04_Supplementary_tables', A('manuscript_checks', 'Check1_between_zone_trend_differences.csv'), NA),
    list('Table S6',  '04_Supplementary_tables', c(F('Table_Africa_series_trends.csv'), F('Table_HWM_HWA_fixed_cell_sensitivity.csv')), NA),
    list('Table S7',  '04_Supplementary_tables', A('exposure_decomposition', 'Table_exposure_decomposition.csv'), NA),
    list('Table S8',  '04_Supplementary_tables', A('exposure_decomposition', 'Table_exposure_decomposition.csv'), NA),
    list('Table S9',  '04_Supplementary_tables', A('final_synthesis', 'Table_climate_exposure_2015_2023.csv'), NA),
    list('Table S10', '04_Supplementary_tables', A('qc_artefact_scan', 'flagged_area_by_year.csv'), NA),
    list('Table S11', '04_Supplementary_tables', c(V2('manuscript_checks', 'early_period', 'EARLY_PERIOD_SUMMARY.txt'),
      A('final_synthesis', 'Table_combined_heatwave_trends.csv')), NA),
    list('Table S12', '04_Supplementary_tables', A('final_synthesis', 'Table_population_coverage.csv'), NA),
    list('Table S13', '04_Supplementary_tables', c(A('summer_sensitivity', 'comparison', 'Table_S13_summer_vs_calendar.csv'),
      A('summer_sensitivity', 'comparison', 'grid_agreement_summer_vs_calendar.csv'),
      A('summer_sensitivity', 'comparison', 'SUMMER_VS_CALENDAR_SUMMARY.txt')), NA),
    list('Table S14', '04_Supplementary_tables', c(F('Table_S14_validation_stations.csv'),
      A('validation_ghcn', 'VALIDATION_SUMMARY.txt'), A('validation_ghcn_relaxed', 'VALIDATION_SUMMARY.txt')), NA),
    # source data for non-map panels (gridded map data are in the data release, not here)
    list('Source data Fig. 1', '05_Source_data', c(F('Table_Africa_annual_series.csv'), F('Table_Africa_series_trends.csv'),
      A('final_synthesis', 'Table_endpoint_changes.csv')), NA),
    list('Source data Fig. 2', '05_Source_data', F('Table_significant_area.csv'), NA),
    list('Source data Fig. 3', '05_Source_data', c(A('summaries', 'calendar_HWF_EHF_annual_series.csv'), F('Table_zone_trends_Fig3.csv')), NA),
    list('Source data Fig. 4', '05_Source_data', c(A('population_exposure', 'exposure_covered_Africa.csv'),
      A('population_exposure', 'exposure_urbanisation_covered_Africa.csv'), F('Table_population_by_HWF_trend.csv'),
      A('final_synthesis', 'Table_population_release_overlap.csv')), NA),
    list('Source data Fig. 5', '05_Source_data', A('exposure_decomposition', 'Table_exposure_decomposition.csv'), NA),
    # legends, audits and checks
    list('Legends and audits', '06_Legends_and_audits', c(F('Figure_legends_draft_27.md'), F('Figure_legends_draft_29.md'),
      F('FIGURE_METHODS_27.txt'), F('FIGURE_METHODS_29.txt'), F('Colour_limits_27.csv'), F('Colour_limits_29.csv'),
      F('Figure_size_audit.csv'), F('sessionInfo_27.txt'), F('sessionInfo_29.txt'),
      A('manuscript_checks', 'CHECKS_SUMMARY.txt'), A('qc_artefact_scan', 'ARTEFACT_SCAN_SUMMARY.txt'),
      A('final_synthesis', 'METHODS_final.txt'), A('exposure_decomposition', 'METHODS_decomposition.txt')), NA)
  )

  # ------------------------------------------------------------------ copy
  slug <- function(x) gsub('[^A-Za-z0-9]+', '', x)
  log <- list()
  for (it in items) {
    label <- it[[1]]; subdir <- it[[2]]; files <- it[[3]]; dep <- it[[4]]
    dest_dir <- file.path(out, subdir); dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
    # Table and source-data copies get the item as a prefix, so one CSV used by two items is not confused.
    prefix <- if (grepl('^(02|04|05)_', subdir)) paste0(slug(label), '__') else ''
    dep <- as.character(dep[!is.na(dep)])            # drop NA first: file.exists() rejects a logical NA
    dep <- dep[file.exists(dep)]
    dep_time <- if (length(dep)) max(file.info(dep)$mtime) else as.POSIXct(NA)
    dep_newest <- if (length(dep)) basename(dep[which.max(file.info(dep)$mtime)]) else NA_character_
    for (f in files) {
      ok <- file.exists(f)
      dest <- file.path(dest_dir, paste0(prefix, basename(f)))
      copied <- ok && isTRUE(file.copy(f, dest, overwrite = TRUE, copy.date = TRUE)) && file.info(dest)$size == file.info(f)$size
      mt <- if (ok) file.info(f)$mtime else as.POSIXct(NA)
      stale <- ok && !is.na(dep_time) && mt < dep_time
      log[[length(log) + 1L]] <- data.table(item = label, folder = subdir, file = basename(f), found = ok,
        size_MB = if (ok) round(file.info(f)$size / 2^20, 2) else NA_real_,
        modified = if (ok) format(mt, '%Y-%m-%d %H:%M') else NA_character_,
        copied_ok = copied, older_than_results = stale, newest_input = dep_newest, source = f)
    }
  }
  chk <- rbindlist(log)
  fwrite(chk, file.path(out, 'CHECKLIST.csv'))

  # ------------------------------------------------------------------ workbook of supplementary table sources
  xlsx_note <- 'openxlsx not installed: workbook skipped (CSV files are complete).'
  if (requireNamespace('openxlsx', quietly = TRUE)) {
    wb <- openxlsx::createWorkbook()
    used <- character()
    for (it in items) if (it[[2]] %in% c('02_Main_tables', '04_Supplementary_tables')) {
      csvs <- it[[3]][grepl('[.]csv$', it[[3]]) & file.exists(it[[3]])]
      for (k in seq_along(csvs)) {
        nm <- substr(paste0(sub('^Table ', 'T', it[[1]]), if (length(csvs) > 1) letters[k] else '', ' ',
                            sub('[.]csv$', '', basename(csvs[k]))), 1, 31)
        nm <- make.unique(c(used, nm))[length(used) + 1L]; used <- c(used, nm)
        openxlsx::addWorksheet(wb, nm)
        openxlsx::writeData(wb, nm, fread(csvs[k]))
      }
    }
    openxlsx::saveWorkbook(wb, file.path(out, '04_Supplementary_tables', 'Supplementary_Tables_sources.xlsx'), overwrite = TRUE)
    xlsx_note <- 'Supplementary_Tables_sources.xlsx: one sheet per source CSV for Tables 1-2 and S1-S14.'
  }

  # ------------------------------------------------------------------ report
  per_item <- chk[, .(files = .N, found = sum(found & copied_ok), missing = sum(!found | !copied_ok), older = sum(older_than_results, na.rm = TRUE)), by = item]
  miss <- chk[found == FALSE | copied_ok == FALSE]
  old  <- chk[older_than_results == TRUE]
  lines <- c(
    paste('Manuscript items collected', format(Sys.time(), '%Y-%m-%d %H:%M')),
    paste('Analysis:', an, '| journal profile:', journal), paste('Output:', out), '',
    sprintf('%-22s %5s %5s %7s %5s', 'Item', 'Files', 'Found', 'Missing', 'Older'),
    per_item[, sprintf('%-22s %5d %5d %7d %5d', item, files, found, missing, older)], '',
    if (nrow(miss)) c('MISSING OR NOT COPIED (rerun the script that makes them, or check the path):', paste0('  ', miss$item, ': ', miss$source))
    else 'Nothing missing.', '',
    if (nrow(old)) c('OLDER THAN THEIR NEWEST INPUT (consider rerunning the figure script):', unique(old[, paste0('  ', item, ' (newest input: ', newest_input, ')')]))
    else 'No item is older than its newest listed input (a check of main inputs, not proof that every figure used the latest run).', '',
    'Figs S7 and S8 and Table S14 come from scripts 43, 44 and 45; if listed as missing, run those.',
    '', xlsx_note,
    'Submit the .pdf (vector) or .tiff files; _preview.png files are for drafts only.',
    '05_Source_data covers the non-map panels. Gridded data behind the maps are in the data release.')
  writeLines(lines, file.path(out, 'CHECKLIST.txt'))
  cat(lines, sep = '\n')

  # ------------------------------------------------------------------ 07_Submission: files named for upload
  sub_dir <- file.path(out, '07_Submission'); dir.create(sub_dir, showWarnings = FALSE)
  main_figs <- c(Fig1 = 'Fig1_hazard_change_and_series', Fig2 = 'Fig2_HWF_trend_significance',
    Fig3 = 'Fig3_climatic_zone_contrasts', Fig4 = 'Fig4_population_exposure', Fig5 = 'Fig5_exposure_drivers')
  supp_figs <- c(Supplementary_Fig_S1a = 'FigS1a_atlas_HWF_HWN_HWD', Supplementary_Fig_S1b = 'FigS1b_atlas_HWM_HWA',
    Supplementary_Fig_S2 = 'FigS2_cell_significance', Supplementary_Fig_S3 = 'FigS3_intensity_composition',
    Supplementary_Fig_S4 = 'FigS4_Koppen_classes', Supplementary_Fig_S5 = 'FigS5_zone_trends_HWM_HWA',
    Supplementary_Fig_S6 = 'FigS6_population_release_overlap', Supplementary_Fig_S7 = 'FigS7_ERA5Land_1964_1967',
    Supplementary_Fig_S8 = 'FigS8_validation_GHCN')
  sub_log <- list()
  put <- function(src, dest) {
    ok <- file.exists(src); d <- file.path(sub_dir, dest)
    cp <- ok && isTRUE(file.copy(src, d, overwrite = TRUE, copy.date = TRUE)) && file.info(d)$size == file.info(src)$size
    sub_log[[length(sub_log) + 1L]] <<- data.table(submission_file = dest, found = ok, copied_ok = cp,
      md5 = if (cp) unname(tools::md5sum(d)) else NA_character_, source = src)
  }
  for (k in names(main_figs)) for (ext in c('pdf', 'tiff')) put(F(paste0(main_figs[[k]], '.', ext)), paste0(k, '.', ext))
  for (k in names(supp_figs)) for (ext in c('pdf', 'tiff')) put(F(paste0(supp_figs[[k]], '.', ext)), paste0(k, '.', ext))
  put(F('Table_S14_validation_stations.csv'), 'Supplementary_Data_1_validation_stations.csv')
  # Source data: one workbook per main figure (one sheet per CSV), or CSV copies if openxlsx is missing.
  for (k in 1:5) {
    it <- Filter(function(x) x[[1]] == paste('Source data Fig.', k), items)[[1]]
    # One log row per expected input, so a partly missing source workbook is reported, not marked complete.
    for (f in it[[3]]) sub_log[[length(sub_log) + 1L]] <- data.table(submission_file = sprintf('Source_Data_Fig%d [%s]', k, basename(f)),
      found = file.exists(f), copied_ok = file.exists(f), md5 = NA_character_, source = f)
    csvs <- it[[3]][file.exists(it[[3]])]
    if (!length(csvs)) next
    if (requireNamespace('openxlsx', quietly = TRUE)) {
      wb <- openxlsx::createWorkbook()
      for (f in csvs) { nm <- substr(sub('[.]csv$', '', basename(f)), 1, 31); openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, fread(f)) }
      openxlsx::saveWorkbook(wb, file.path(sub_dir, sprintf('Source_Data_Fig%d.xlsx', k)), overwrite = TRUE)
    } else for (f in csvs) file.copy(f, file.path(sub_dir, sprintf('Source_Data_Fig%d__%s', k, basename(f))), overwrite = TRUE)
  }
  wbx <- file.path(out, '04_Supplementary_tables', 'Supplementary_Tables_sources.xlsx')
  if (file.exists(wbx)) file.copy(wbx, file.path(sub_dir, 'Supplementary_Tables_sources.xlsx'), overwrite = TRUE)
  sl <- rbindlist(sub_log, fill = TRUE); fwrite(sl, file.path(sub_dir, 'SUBMISSION_FILES.csv'))
  bad <- sl[found == FALSE | copied_ok == FALSE]
  cat(sprintf('\n07_Submission: %d of %d expected files found and copied%s\n', nrow(sl) - nrow(bad), nrow(sl),
      if (nrow(bad)) paste0('\n  NOT READY: ', paste(bad$submission_file, collapse = ', ')) else ' (complete)'))
  cat('Word files (manuscript, Supplementary Information) are kept on your computer and are not collected here.\n')
  if (tolower(Sys.getenv('MS_SUBMISSION_ZIP', 'false')) %in% c('true', '1')) {
    zf <- file.path(an, 'manuscript_items', paste0('submission_', journal, '.zip'))
    unlink(zf)
    keep <- list.files(sub_dir, full.names = TRUE)
    if (!tolower(Sys.getenv('MS_SUBMISSION_TIFF', 'false')) %in% c('true', '1')) keep <- keep[!grepl('[.]tiff$', keep)]
    old_wd2 <- setwd(sub_dir); on.exit(setwd(old_wd2), add = TRUE)
    utils::zip(zf, basename(keep), flags = '-q9')
    setwd(old_wd2)
    message('Submission zip: ', zf, ' (', round(file.info(zf)$size / 2^20, 1), ' MB)')
  }

  if (tolower(Sys.getenv('MS_ITEMS_ZIP', 'false')) %in% c('true', '1')) {
    zipfile <- file.path(an, 'manuscript_items', paste0('manuscript_items_', journal, '.zip'))
    unlink(zipfile)
    old_wd <- setwd(file.path(an, 'manuscript_items')); on.exit(setwd(old_wd), add = TRUE)
    small <- list.files(journal, recursive = TRUE, full.names = TRUE)
    small <- small[!grepl('[.](tiff|pdf)$', small)]
    utils::zip(zipfile, small, flags = '-q9')
    message('Zip (previews, CSVs and text only): ', zipfile, ' (', round(file.info(zipfile)$size / 2^20, 1), ' MB)')
  }
})
