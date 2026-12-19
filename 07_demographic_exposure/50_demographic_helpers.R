# Shared functions; source-safe and independent of the original figure configuration.
wpd_need <- function(pkgs) for (p in pkgs)
  if (!requireNamespace(p, quietly = TRUE)) stop('Install R package: ', p)
wpd_csv_env <- function(name, default) {
  z <- trimws(strsplit(Sys.getenv(name, default), ',', fixed = TRUE)[[1]])
  unique(z[nzchar(z)])
}
wpd_years <- function(name, default) {
  x <- wpd_csv_env(name, default)
  y <- suppressWarnings(as.integer(x))
  if (!length(y) || anyNA(y)) stop(name, ' must be comma-separated years, not a range')
  sort(y)
}
wpd_config <- function() {
  root <- Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA')
  # Deliberately ignore EHF_ANALYSIS_DIR: it may still point at summer_sensitivity.
  main <- Sys.getenv('DEMOG_MAIN_ANALYSIS', file.path(root, 'Analysis_Africa_v3'))
  base <- file.path(root, 'Data', 'WorldPop', 'Demographic_extension')
  list(root = root, main = main, base = base,
       meta = file.path(base, 'Inventory'),
       manifest = file.path(base, 'Inventory', 'demographic_manifest.csv'),
       out = Sys.getenv('DEMOG_OUT', file.path(main, 'demographic_exposure')),
       spatial = file.path(main, 'spatial'),
       heat = Sys.getenv('DEMOG_HEAT_FILE', file.path(root, 'EHF_v3_output', 'EHF_yearly_calendar.nc')),
       old_manifest = Sys.getenv('DEMOG_REFERENCE_MANIFEST', file.path(root, 'Data', 'WorldPop', 'Inventory', 'worldpop_manifest_Africa.csv')),
       age_years = wpd_years('DEMOG_AGE_YEARS', paste(2015:2023, collapse = ',')),
       pregnancy_years = wpd_years('DEMOG_PREG_YEARS', '2015,2017,2020'),
       include_pregnancy = tolower(Sys.getenv('DEMOG_PREGNANCY', 'true')) == 'true')
}
wpd_helpers <- function() {
  # Resolve next to the sourced script; works from RStudio or Rscript.
  frames <- sys.frames()
  of <- unlist(lapply(frames, function(f) if (!is.null(f$ofile)) f$ofile else NULL))
  if (length(of)) return(dirname(normalizePath(tail(of, 1), mustWork = TRUE)))
  Sys.getenv('DEMOG_SCRIPTS', getwd())
}
wpd_write <- function(x, p) {
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(p, '.tmp.', Sys.getpid())
  data.table::fwrite(x, tmp, na = '')
  if (!file.rename(tmp, p)) stop('Could not replace ', p)
}
wpd_selected <- function(x) tolower(as.character(x)) %in% c('true','1','yes')
wpd_scope <- function(cfg) {
  if (!file.exists(cfg$old_manifest)) stop('Existing Africa population manifest not found: ', cfg$old_manifest)
  m <- data.table::fread(cfg$old_manifest)
  stopifnot(all(c('product','iso3','year','selected','local_path') %in% names(m)))
  m <- m[wpd_selected(selected) & product == 'Population_Global2_R2025A_1km']
  iso <- sort(unique(m$iso3))
  pick <- wpd_csv_env('DEMOG_ISO3', '')
  if (length(pick)) {
    pick <- toupper(pick)
    if (length(setdiff(pick, iso))) stop('DEMOG_ISO3 must be in the existing Global2 Africa manifest: ', paste(setdiff(pick,iso),collapse=','))
    iso <- intersect(iso, pick)
  }
  if (!length(iso)) stop('No Global2 countries in existing manifest')
  list(iso = iso, old = m)
}
wpd_age_codes <- c('00','01',sprintf('%02d',seq(5,90,5)))
wpd_parse_age <- function(url) {
  filename <- basename(sub('[?#].*$', '', url))
  # Require the UN-adjusted variant already used by this project; no silent release substitution.
  pat <- '^([a-z]{3})_([fm])_([0-9]{2})_([0-9]{4})_CN_1km_R2025A_UA_v1[.]tif$'
  z <- regmatches(tolower(filename), regexec(tolower(pat), tolower(filename)))[[1]]
  if (!length(z)) return(NULL)
  list(iso3 = toupper(z[2]), sex = z[3], age = z[4], year = as.integer(z[5]))
}
wpd_groups <- function() {
  ages <- list(under5 = c('00','01'), age5_14 = c('05','10'),
               age15_64 = sprintf('%02d',seq(15,60,5)), age65plus = sprintf('%02d',seq(65,90,5)),
               all_ages = wpd_age_codes)
  rows <- list()
  for (g in names(ages)) for (s in c('female','male','both')) {
    sexcodes <- switch(s, female='f', male='m', both=c('f','m'))
    rows[[length(rows)+1L]] <- data.table::CJ(group = g, sex = s,
                                             band_sex = sexcodes, age = ages[[g]])
  }
  rows[[length(rows)+1L]] <- data.table::CJ(group='women15_49',sex='female',band_sex='f',
                                          age=sprintf('%02d',seq(15,45,5)))
  data.table::rbindlist(rows)
}
wpd_ratios <- function(d, pregnancy = FALSE) {
  d[, weighted_HWF := ifelse(count_with_valid_heat > 0, weighted_day_sum/count_with_valid_heat, NA_real_)]
  d[, residential_exposed_pct := ifelse(count_with_valid_heat > 0, 100*count_in_heatwave_cells/count_with_valid_heat, NA_real_)]
  d[, heat_coverage_pct := ifelse(count_assigned > 0, 100*count_with_valid_heat/count_assigned, NA_real_)]
  if (pregnancy) d[, person_days := NA_real_] else d[, person_days := weighted_day_sum]
  d
}
wpd_sumcols <- c('source_count','count_assigned','count_outside_domain','count_with_valid_heat',
                 'count_without_valid_heat','count_in_heatwave_cells','weighted_day_sum')
wpd_sum <- function(d, by) {
  d[, lapply(.SD, sum), by = by, .SDcols = wpd_sumcols]
}
wpd_validate_raster <- function(path, scan = TRUE) {
  r <- terra::rast(path)
  if (terra::nlyr(r) != 1L || !terra::is.lonlat(r)) stop('Expected one lon/lat raster: ',path)
  if (max(abs(terra::res(r) - 1/120)) > 1e-6) stop('Expected 30 arc-second raster: ',path)
  if (!grepl('WGS ?84|WGS_1984|WGS 1984|WGS_84', terra::crs(r), ignore.case=TRUE))
    stop('Expected WGS84 raster: ',path)
  seen <- 0
  if (scan) {
    terra::readStart(r)
    tryCatch({for (row in seq.int(1L,nrow(r),by=128L)) {
      v <- as.numeric(terra::readValues(r,row=row,nrows=min(128L,nrow(r)-row+1L)))
      if (any(is.infinite(v)) || any(v[is.finite(v)] < 0)) stop('Invalid population values: ',path)
      seen <- seen + sum(is.finite(v))
    }}, finally=terra::readStop(r))
    if (!seen) stop('Raster has no valid pixels: ',path)
  }
  invisible(r)
}
