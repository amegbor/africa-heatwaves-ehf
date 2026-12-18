# 01_setup_analysis.R
# Prepares Analysis_Africa_v3 after the v3 EHF files are merged (02_merge_ehf.py).
# The grid, domain, Koppen zones and population aggregation do not depend on the EHF baseline,
# so they are copied from the v2 analysis instead of being recomputed:
#   spatial/                                -> unchanged domain, template, axes, weights, zones
#   population_exposure/cell_population_cache_v1/  -> stage-25 caches (heat is re-applied by 25)
#   population_exposure/urbanisation_L1_legend.csv  -> documented legend used by script 29
# Nothing in the v2 folders is modified.
#   Sys.setenv(EHF_RUN = 'v3'); source('01_setup_analysis.R')
local({
  for (p in c('ncdf4', 'terra', 'data.table')) if (!requireNamespace(p, quietly = TRUE)) stop('Install R package: ', p)
  root <- Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA')
  v2 <- file.path(root, 'Analysis_Africa_corrected_v2')
  v3 <- Sys.getenv('EHF_ANALYSIS_DIR', file.path(root, 'Analysis_Africa_v3'))
  ehf <- Sys.getenv('EHF_INPUT_DIR', file.path(root, 'EHF_v3_output'))
  for (f in c('EHF_yearly_calendar.nc', 'EHF_yearly_summer.nc'))
    if (!file.exists(file.path(ehf, f))) stop('Missing ', file.path(ehf, f), '; run 02_merge_ehf.py first')
  dir.create(v3, showWarnings = FALSE)
  copy_dir <- function(from, to) {
    if (!dir.exists(from)) stop('Missing ', from)
    dir.create(to, recursive = TRUE, showWarnings = FALSE)
    f <- list.files(from, full.names = TRUE, recursive = TRUE)
    rel <- substring(f, nchar(from) + 2L)
    for (d in unique(dirname(file.path(to, rel)))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    ok <- file.copy(f, file.path(to, rel), overwrite = FALSE, copy.date = TRUE)
    message('Copied ', sum(ok), ' new files to ', to, ' (', sum(!ok), ' already present)')
  }
  copy_dir(file.path(v2, 'spatial'), file.path(v3, 'spatial'))
  copy_dir(file.path(v2, 'population_exposure', 'cell_population_cache_v1'),
           file.path(v3, 'population_exposure', 'cell_population_cache_v1'))
  lg <- file.path(v2, 'population_exposure', 'urbanisation_L1_legend.csv')
  if (file.exists(lg)) file.copy(lg, file.path(v3, 'population_exposure'), overwrite = FALSE)
  # Confirm the v3 grid matches the copied template and axes exactly.
  template <- terra::rast(file.path(v3, 'spatial', 'template.tif'))
  expected <- readRDS(file.path(v3, 'spatial', 'axes.rds'))
  for (f in c('EHF_yearly_calendar.nc', 'EHF_yearly_summer.nc')) {
    nc <- ncdf4::nc_open(file.path(ehf, f))
    a <- tryCatch({
      x <- lapply(c('lon', 'lat', 'year'), function(v) ncdf4::ncvar_get(nc, v)); names(x) <- c('lon', 'lat', 'years'); x
    }, finally = ncdf4::nc_close(nc))
    stopifnot(identical(as.integer(a$years), 1960:2024), all(diff(a$lat) < 0),
      length(a$lon) == ncol(template), length(a$lat) == nrow(template),
      max(abs(terra::xFromCol(template, seq_along(a$lon)) - a$lon)) < 1e-5,
      max(abs(terra::yFromRow(template, seq_along(a$lat)) - a$lat)) < 1e-5,
      isTRUE(all.equal(a, expected)))
  }
  writeLines(c(paste('Created', format(Sys.time())), paste('EHF input:', ehf),
    'spatial/ and population caches copied unchanged from Analysis_Africa_corrected_v2.',
    'EHF v3: thresholds from 1971-2000; trends from 1971 (EHF_TREND_START).'), file.path(v3, 'RUN_INFO.txt'))
  message('v3 analysis folder ready: ', v3)
})
