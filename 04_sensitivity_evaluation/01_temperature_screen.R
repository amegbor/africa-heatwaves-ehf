# 01_temperature_screen.R
# Scans every cell and year (1960-2024) for abrupt temperature anomalies like the 1964-1967
# ERA5-Land artefact, using EHF_annual_QC.nc written by the v3 row jobs (02_merge_ehf.py).
# For each cell, annual mean Tmean and diurnal range are detrended (OLS) and scaled by a
# robust spread (1.4826 x MAD). A cell-year is flagged when |z| > 4 for Tmean or DTR.
#   Sys.setenv(EHF_RUN = 'v3'); source('01_temperature_screen.R')
# Outputs in <analysis>/qc_artefact_scan/: per-year flagged area, flagged cells table,
# maps for every year with more than 1% of the domain flagged, and a summary.
local({
  cand <- c(Sys.getenv('FIG_SCRIPTS', ''), getwd(),
    file.path(Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA'), 'New_Figures_Code'))
  cand <- file.path(cand[nzchar(cand)], '02_figure_theme.R'); hit <- cand[file.exists(cand)]
  if (!length(hit)) stop('Cannot find 02_figure_theme.R; set FIG_SCRIPTS to its folder.')
  source(hit[1], local = TRUE)
  qcf <- file.path(EHF_DIR, 'EHF_annual_QC.nc')
  if (!file.exists(qcf)) stop('Missing ', qcf, ' (written by 02_merge_ehf.py)')
  out <- file.path(ANALYSIS, 'qc_artefact_scan'); dir.create(out, showWarnings = FALSE)
  M <- make_mapper(20000); B <- load_borders()
  cells <- M$cells; w <- cells$Africa_km2; nc_cells <- terra::ncell(M$template)

  nc <- ncdf4::nc_open(qcf)
  qc <- tryCatch({
    yrs <- as.integer(ncdf4::ncvar_get(nc, 'year'))
    lat <- ncdf4::ncvar_get(nc, 'lat'); lon <- ncdf4::ncvar_get(nc, 'lon')
    stopifnot(length(lon) == ncol(M$template), length(lat) == nrow(M$template),
      max(abs(terra::yFromRow(M$template, seq_along(lat)) - lat)) < 1e-5)
    read_q <- function(v) { x <- ncdf4::ncvar_get(nc, v, collapse_degen = FALSE)
      matrix(x, nrow = nc_cells, ncol = length(yrs))[cells$cell, , drop = FALSE] }
    list(years = yrs, tmean = read_q('tmean_annual'), dtr = read_q('dtr_annual'))
  }, finally = ncdf4::nc_close(nc))

  robust_z <- function(X, yrs) {
    tc <- yrs - mean(yrs)
    Z <- matrix(NA_real_, nrow(X), ncol(X))
    ok <- rowSums(is.finite(X)) >= 30
    for (i in which(ok)) {
      y <- X[i, ]; f <- is.finite(y)
      x <- tc[f] - mean(tc[f])
      b <- sum(x * (y[f] - mean(y[f]))) / sum(x^2)
      r <- y - mean(y[f]) - b * (tc - mean(tc[f]))
      s <- 1.4826 * stats::median(abs(r[f] - stats::median(r[f])))
      if (is.finite(s) && s > 0) Z[i, ] <- r / s
    }
    Z
  }
  message('Scoring ', nrow(qc$tmean), ' cells')
  Zt <- robust_z(qc$tmean, qc$years); Zd <- robust_z(qc$dtr, qc$years)
  flag <- (is.finite(Zt) & abs(Zt) > 4) | (is.finite(Zd) & abs(Zd) > 4)
  by_year <- data.table(year = qc$years,
    flagged_area_pct = 100 * colSums(flag * w) / sum(w),
    tmean_flagged_pct = 100 * colSums((is.finite(Zt) & abs(Zt) > 4) * w) / sum(w),
    dtr_flagged_pct = 100 * colSums((is.finite(Zd) & abs(Zd) > 4) * w) / sum(w),
    mean_signed_z_tmean = colSums(ifelse(is.finite(Zt), Zt, 0) * w) / colSums(is.finite(Zt) * w))
  fwrite(by_year, file.path(out, 'flagged_area_by_year.csv'))
  ii <- which(flag, arr.ind = TRUE)
  fwrite(data.table(cell = cells$cell[ii[, 1]], year = qc$years[ii[, 2]],
    z_tmean = Zt[ii], z_dtr = Zd[ii]), file.path(out, 'flagged_cell_years.csv'))
  # z-scores for 1964-1967 at every cell, for Supplementary Fig. S7c (script 43)
  k6 <- which(qc$years %in% 1964:1967)
  fwrite(data.table(cell = rep(cells$cell, length(k6)), year = rep(qc$years[k6], each = nrow(cells)),
    z_tmean = as.vector(Zt[, k6]), z_dtr = as.vector(Zd[, k6]), flagged_area_pct = rep(by_year$flagged_area_pct[k6], each = nrow(cells))),
    file.path(out, 'z_by_cell_1964_1967.csv'))
  bad <- by_year[flagged_area_pct > 1]
  for (y in bad$year) {
    k <- which(qc$years == y)
    bins <- sym_bins(Zt[, k], paste('z Tmean', y), k = 4)
    p <- map_panel(M, B, grid_df(M, Zt[, k]), fill_div(bins, 'robust z'), title = paste('Annual Tmean anomaly,', y),
      subtitle = sprintf('Detrended, robust z; %.1f%% of domain with |z| > 4', bad[year == y, flagged_area_pct]))
    ggplot2::ggsave(file.path(out, sprintf('z_tmean_%d.png', y)), p, device = ragg::agg_png, width = 110,
      height = 110 * diff(M$ylim) / diff(M$xlim) + 15, units = 'mm', dpi = 180, bg = 'white')
  }
  base_bad <- bad[year %in% BASELINE]
  writeLines(c(paste('Artefact scan', format(Sys.time()), '| EHF run', EHF_RUN, '| baseline', yr_lab(BASELINE)),
    'Flag: |robust z| > 4 for detrended annual mean Tmean or diurnal range (diagnostic screening criterion; not a calibrated spatial significance test).',
    '', 'Years with more than 1% of the domain flagged:',
    if (nrow(bad)) sprintf('  %d: %.1f%% (Tmean %.1f%%, DTR %.1f%%; mean z %+.2f)', bad$year, bad$flagged_area_pct,
      bad$tmean_flagged_pct, bad$dtr_flagged_pct, bad$mean_signed_z_tmean) else '  none',
    '', sprintf('Flagged years inside the EHF baseline (%s): %s', yr_lab(BASELINE),
      if (nrow(base_bad)) paste(base_bad$year, collapse = ', ') else 'none'),
    'Flags identify unusual annual values, not proven errors. Unflagged years are not certified error-free. A flag alone does not establish percentile-threshold bias.'),
    file.path(out, 'ARTEFACT_SCAN_SUMMARY.txt'))
  message('34 complete: ', out)
})
