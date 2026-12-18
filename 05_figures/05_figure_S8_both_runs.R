# 05_figure_S8_both_runs.R
# Draws Supplementary Fig. S8 for the main (85%) and relaxed (70%) GHCN-Daily station sets, one after the other.
# Run after both validation jobs (job_station_evaluation.sh) have finished:
#   source('00_shared/00_set_paths.R'); source('05_figures/05_figure_S8_both_runs.R')
# Writes to /scratch/pma311/Heatwave_SSA/Analysis_Africa_v3/manuscript_figures/nature_climate_change/:
#   main:    FigS8_validation_GHCN.{pdf,tiff}, FigS8_validation_GHCN_preview.png, FigS8_validation_GHCN_notes.txt,
#            Table_S14_validation_stations.csv
#   relaxed: FigS8_validation_GHCN_relaxed.{pdf,tiff}, _preview.png, _notes.txt, Table_FigS8_validation_GHCN_relaxed.csv
local({
  root <- Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA')
  code <- file.path(Sys.getenv('HEATWAVE_CODE', file.path(root, 'africa-heatwaves-ehf')), '05_figures')   # folder holding 04_figure_S8.R
  if (!file.exists(file.path(code, '04_figure_S8.R'))) stop('Cannot find 04_figure_S8.R in ', code, '; source 00_shared/00_set_paths.R first or set HEATWAVE_CODE.')
  val  <- file.path(root, 'Analysis_Africa_v3')
  runs <- list(
    main    = list(dir = file.path(val, 'validation_ghcn'),         name = 'FigS8_validation_GHCN'),
    relaxed = list(dir = file.path(val, 'validation_ghcn_relaxed'), name = 'FigS8_validation_GHCN_relaxed'))
  old <- getwd(); on.exit({ setwd(old); Sys.unsetenv(c('VALIDATION_DIR', 'FIG_S8_NAME')) }, add = TRUE)
  setwd(code)
  Sys.unsetenv('EHF_ANALYSIS_DIR')
  for (k in names(runs)) {
    r <- runs[[k]]
    f <- file.path(r$dir, 'station_summary.csv')
    if (!file.exists(f)) stop('Missing ', f, ': has the ', k, ' validation job finished?')
    if (any(grepl('TARIFA', toupper(readLines(f)), fixed = TRUE))) stop(k, ' run still contains Tarifa: rerun it with the patched 04_station_evaluation_ghcn.py')
    message('\n=== Fig. S8, ', k, ' station set (station results dated ', format(file.mtime(f), '%Y-%m-%d %H:%M'), ') ===')
    Sys.setenv(EHF_RUN = 'v3', FIG_JOURNAL = 'nature_climate_change', VALIDATION_DIR = r$dir, FIG_S8_NAME = r$name)
    source(file.path(code, '04_figure_S8.R'))
  }
  message('\nDone. Copy FigS8_validation_GHCN_preview.png and FigS8_validation_GHCN_notes.txt to your PC.')
})
