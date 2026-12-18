# 01_collect_outputs.R
# Read-only: copies the result tables, draft legends, methods notes and preview figures needed
# to draft the manuscript into one zip file. Changes no data. Run on the HPC:
#   setwd('/scratch/pma311/Heatwave_SSA/New_Figures_Code/')
#   Sys.setenv(FIG_JOURNAL = 'nature_climate_change')
#   source('01_collect_outputs.R')
# Then upload: Analysis_Africa_corrected_v2/manuscript_inputs.zip
local({
  root <- Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA')
  run <- Sys.getenv('EHF_RUN', 'v3')
  an <- Sys.getenv('EHF_ANALYSIS_DIR', file.path(root, if (run == 'v3') 'Analysis_Africa_v3' else 'Analysis_Africa_corrected_v2'))
  journal <- Sys.getenv('FIG_JOURNAL', 'nature_climate_change')
  out <- file.path(an, 'manuscript_inputs')
  unlink(out, recursive = TRUE); dir.create(out, recursive = TRUE)
  grab <- function(dir, pattern, sub, max_mb = 5) {
    f <- list.files(file.path(an, dir), pattern = pattern, full.names = TRUE)
    f <- f[file.info(f)$size <= max_mb * 2^20]
    if (!length(f)) return(character())
    d <- file.path(out, sub); dir.create(d, recursive = TRUE, showWarnings = FALSE)
    file.copy(f, d, overwrite = TRUE); basename(f)
  }
  got <- list(
    temperature_screen = grab('qc_artefact_scan', '[.](csv|txt)$', 'qc_artefact_scan', max_mb = 20),
    figures      = grab(file.path('manuscript_figures', journal), '(_preview[.]png|[.]csv|[.]md|[.]txt)$', 'figures'),
    decomposition = grab('exposure_decomposition', '[.](csv|txt)$', 'decomposition'),
    synthesis    = grab('final_synthesis', '[.](csv|txt)$', 'final_synthesis'),
    exposure     = grab('population_exposure', '^(exposure_.*covered_Africa|population_coverage|METHODS|urbanisation_L1_legend).*[.](csv|txt)$', 'population_exposure'),
    summaries    = grab('summaries', '(aggregate_trends|climate_rankings|country|decad).*[.]csv$', 'summaries'),
    spatial      = grab('spatial', '^(Koppen_legend)[.]csv$', 'spatial'),
    old_figs     = grab('manuscript_spatial_figures', '^(Table_.*[.]csv|FIGURE_METHODS[.]txt)$', 'manuscript_spatial_figures'),
    checks       = grab('manuscript_checks', '[.](csv|txt|png)$', 'manuscript_checks'))
  # Methods/README text from the processing scripts, if present (helps describe EHF and trends).
  for (d in c('New_Figures_Code', 'Heatwave_Africa_scripts', 'Africa_corrected_trends_v2', 'EHF_corrected_v2_output')) {
    f <- list.files(file.path(root, d), pattern = '(?i)(readme|methods).*[.](txt|md)$', full.names = TRUE)
    if (length(f)) { dd <- file.path(out, 'project_notes', d); dir.create(dd, recursive = TRUE, showWarnings = FALSE); file.copy(f, dd) }
  }
  writeLines(c(paste('Collected', format(Sys.time())), paste('EHF run:', run, '|', an), paste('Journal profile:', journal),
    unlist(lapply(names(got), function(k) c(paste0('[', k, '] ', length(got[[k]]), ' files'), paste0('  ', got[[k]]))))),
    file.path(out, 'MANIFEST.txt'))
  zipfile <- file.path(an, 'manuscript_inputs.zip')
  unlink(zipfile)
  old <- setwd(an); on.exit(setwd(old), add = TRUE)
  utils::zip(zipfile, 'manuscript_inputs', flags = '-rq9')
  message('Upload this file: ', zipfile, ' (', round(file.info(zipfile)$size / 2^20, 1), ' MB)')
})
