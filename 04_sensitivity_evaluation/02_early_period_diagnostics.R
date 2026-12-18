# 02_early_period_diagnostics.R
# Diagnoses the 1965-1966 long-duration "heatwaves" found by check 6 of script 31
# (HWD anomalies of +100 to +200 days across ~5-13 N, Central African Republic to Ethiopia),
# and measures how much they affect the reported trends. Reads existing inputs only.
#   setwd('/scratch/pma311/Heatwave_SSA/New_Figures_Code/')
#   Sys.setenv(FIG_JOURNAL = 'nature_climate_change')
#   source('02_early_period_diagnostics.R')
# Outputs: Analysis_Africa_corrected_v2/manuscript_checks/early_period/
#   A. Daily Tmean against the T90 threshold at three cells in the anomaly, 1963-1968.
#   B. Annual Tmean and diurnal-range anomalies along three latitude rows, 1961-1990
#      (a step or plateau in 1964-1967 that is absent elsewhere points to a reanalysis artefact).
#   C. Africa and zone trends for 1971-2023 and 1979-2023 beside 1961-2023.
#   D. Africa trends with the affected cells excluded.
#   E. HWF and HWD change maps against 1971-1980 instead of 1961-1970.
# Upload EARLY_PERIOD_SUMMARY.txt and the three PNG files.
# Also writes A_daily_tmean_T90.csv and E_change_maps_data.csv, used by 03_figure_S7.R.
local({
  cand <- c(Sys.getenv('FIG_SCRIPTS', ''), getwd(),
    file.path(Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA'),
      c('New_Figures_Code', 'Heatwave_Africa_scripts', 'Africa_corrected_trends_v2')))
  cand <- file.path(cand[nzchar(cand)], '02_figure_theme.R'); hit <- cand[file.exists(cand)]
  if (!length(hit)) stop('Cannot find 02_figure_theme.R; set FIG_SCRIPTS to its folder.')
  source(hit[1], local = TRUE)
  if (EHF_RUN != 'v2') stop("32 diagnoses the v2 (1960-1990 baseline) outputs: run with Sys.setenv(EHF_RUN = 'v2')")
  if (basename(ANALYSIS) != 'Analysis_Africa_corrected_v2' || basename(EHF_DIR) != 'EHF_corrected_v2_output')
    stop('32 must read and write the v2 folders, but EHF_ANALYSIS_DIR/EHF_INPUT_DIR point to ', ANALYSIS, ' and ', EHF_DIR,
         '.\n  Run: Sys.unsetenv(c("EHF_ANALYSIS_DIR", "EHF_INPUT_DIR", "EHF_TREND_START", "EHF_WINDOWS", "EHF_METRICS")) and source 32 again.')

  out <- file.path(ANALYSIS, 'manuscript_checks', 'early_period'); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  TEMP <- Sys.getenv('EHF_TEMP_INPUT', file.path(ROOT, 'Data', 'Temperature', 'Africa_Temp.nc'))
  ROWS <- file.path(ROOT, 'EHF_corrected_v2_output', 'rows')
  sm <- file.path(ANALYSIS, 'summaries')
  TR <- load_trend_fun()
  lines <- c(paste('Early-period diagnostics', format(Sys.time())), paste('Trend estimator:', TR$source), '')
  say <- function(...) lines <<- c(lines, paste0(...))
  section <- function(title, expr) { say('== ', title)
    tryCatch(expr, error = function(e) say('FAILED: ', conditionMessage(e))); say('') }
  png_out <- function(p, name, w, h) ggplot2::ggsave(file.path(out, name), p, device = ragg::agg_png,
    width = w, height = h, units = 'mm', dpi = 200, bg = 'white')
  points <- data.table(name = c('CAR', 'South Sudan', 'Ethiopia'), lon = c(24.9, 30.0, 37.5), lat = c(7.2, 8.0, 11.5))
  box_lon <- c(20, 40)

  # ------------------------------------------------------------ read raw temperature rows
  decode_time <- function(v, units) {
    m <- regmatches(units, regexec('^\\s*(\\w+)\\s+since\\s+(\\d{4}-\\d{1,2}-\\d{1,2})(?:[ T](\\d{1,2}:\\d{2}(?::\\d{2})?))?', units))[[1]]
    if (!length(m)) stop('Cannot parse time units: ', units)
    mult <- switch(tolower(m[2]), days = 86400, day = 86400, hours = 3600, hour = 3600, minutes = 60, seconds = 1,
      stop('Unsupported time unit: ', m[2]))
    origin <- as.POSIXct(paste(m[3], if (nzchar(m[4])) m[4] else '00:00:00'), tz = 'UTC')
    as.Date(origin + as.numeric(v) * mult)
  }
  nc <- ncdf4::nc_open(TEMP)
  rows <- tryCatch({
    lon_g <- as.numeric(ncdf4::ncvar_get(nc, 'lon')); lat_g <- as.numeric(ncdf4::ncvar_get(nc, 'lat'))
    dates <- decode_time(ncdf4::ncvar_get(nc, 'time'), nc$dim$time$units)
    for (v in c('tmin', 'tmax')) {
      dn <- vapply(nc$var[[v]]$dim, function(d) d$name, '')
      if (!identical(unname(dn), c('lon', 'lat', 'time'))) stop(v, ' dimensions are ', paste(dn, collapse = ','), '; expected lon,lat,time')
      if (!identical(nc$var[[v]]$units, 'K')) stop(v, ' units are not K')
    }
    k <- which(format(dates, '%Y') %in% as.character(1961:1990))
    stopifnot(all(diff(k) == 1))
    # Grid indices computed outside points[...] so 'lon'/'lat' columns cannot mask the grid axes.
    jj_idx <- vapply(points$lat, function(y) which.min(abs(lat_g - y)), 1L)
    ii_idx <- vapply(points$lon, function(x) which.min(abs(lon_g - x)), 1L)
    points[, `:=`(j = jj_idx, i = ii_idx)]
    res <- list()
    for (jj in unique(points$j)) {
      message('Reading temperature row at ', round(lat_g[jj], 2), ' N, 1961-1990')
      tn <- ncdf4::ncvar_get(nc, 'tmin', start = c(1, jj, k[1]), count = c(-1, 1, length(k)))
      tx <- ncdf4::ncvar_get(nc, 'tmax', start = c(1, jj, k[1]), count = c(-1, 1, length(k)))
      res[[as.character(jj)]] <- list(j = jj, lat = lat_g[jj], tmean = (tn + tx) / 2 - 273.15, dtr = tx - tn)
      rm(tn, tx); gc(verbose = FALSE)
    }
    list(res = res, lon = lon_g, dates = dates[k])
  }, finally = ncdf4::nc_close(nc))

  # ------------------------------------------------------------ A. daily Tmean vs T90
  section('A. Daily Tmean against the 1960-1990 T90 threshold, 1963-1968', {
    noleap <- function(d) { y <- as.integer(format(d, '%j')); leap <- as.integer(format(d, '%Y')) %% 4 == 0
      feb29 <- format(d, '%m-%d') == '02-29'; y[leap & y > 59] <- y[leap & y > 59] - 1L; y[feb29] <- NA; y }
    dd <- list()
    for (p in seq_len(nrow(points))) {
      r <- rows$res[[as.character(points$j[p])]]
      rf <- file.path(ROWS, sprintf('row_%04d.nc', points$j[p] - 1L))
      th <- ncdf4::nc_open(rf)
      t90 <- tryCatch({
        if (abs(ncdf4::ncatt_get(th, 0, 'latitude')$value - r$lat) > 1e-4) stop('Row file latitude mismatch: ', rf)
        x <- ncdf4::ncvar_get(th, 't90pct'); if (nrow(x) != 365) x <- t(x); x[, points$i[p]] },
        finally = ncdf4::nc_close(th))
      use <- format(rows$dates, '%Y') %in% as.character(1963:1968)
      d <- data.table(cell = sprintf('%s (%.1f E, %.1f N)', points$name[p], rows$lon[points$i[p]], r$lat),
        date = rows$dates[use], tmean = r$tmean[points$i[p], use])
      d[, t90 := t90[noleap(date)]]
      d[, above := tmean > t90]
      say(sprintf('%s: share of days with Tmean > T90 by year: %s', d$cell[1],
        paste(d[, .(s = 100 * mean(above, na.rm = TRUE)), by = .(y = format(date, '%Y'))][, sprintf('%s %.0f%%', y, s)], collapse = '; ')))
      dd[[p]] <- d
    }
    dd <- rbindlist(dd)
    fwrite(dd, file.path(out, 'A_daily_tmean_T90.csv'))   # data for Supplementary Fig. S7a (script 43)
    p <- ggplot2::ggplot(dd, ggplot2::aes(date)) +
      ggplot2::geom_line(ggplot2::aes(y = tmean), linewidth = .2, colour = '#2E4A62') +
      ggplot2::geom_line(ggplot2::aes(y = t90), linewidth = .3, colour = '#B2182B') +
      ggplot2::facet_wrap(~cell, ncol = 1, scales = 'free_y') +
      ggplot2::labs(x = NULL, y = 'Daily mean temperature (°C)',
        subtitle = 'Blue: ERA5-Land daily Tmean. Red: 1960–1990 90th percentile (T90). Expected share above T90 is about 10%.') +
      theme_pub()
    png_out(p, 'A_daily_tmean_vs_T90_1963_1968.png', 180, 150)
  })

  # ------------------------------------------------------------ B. annual anomalies along the rows
  section('B. Annual Tmean and diurnal-range anomalies along the affected rows (20-40 E), 1961-1990', {
    yr <- as.integer(format(rows$dates, '%Y'))
    cols <- which(rows$lon >= box_lon[1] & rows$lon <= box_lon[2])
    bb <- list()
    for (r in rows$res) {
      for (v in c('tmean', 'dtr')) {
        x <- r[[v]][cols, , drop = FALSE]
        ann <- sapply(split(seq_along(yr), yr), function(ii) rowMeans(x[, ii, drop = FALSE], na.rm = TRUE))
        an <- ann - rowMeans(ann, na.rm = TRUE)
        bb[[length(bb) + 1L]] <- data.table(row = sprintf('%.1f N', r$lat), variable = v,
          year = as.integer(colnames(ann)), anomaly = colMeans(an, na.rm = TRUE))
      }
    }
    bb <- rbindlist(bb); fwrite(bb, file.path(out, 'B_annual_anomalies_rows.csv'))
    for (v in c('tmean', 'dtr')) {
      z <- bb[variable == v]
      say(sprintf('%s anomaly (deg C) 1964-1967 vs other years, by row: %s', toupper(v),
        paste(z[, .(a = mean(anomaly[year %in% 1964:1967]), o = stats::sd(anomaly[!year %in% 1964:1967])), by = row][
          , sprintf('%s %+.2f (sd of other years %.2f)', row, a, o)], collapse = '; ')))
    }
    bb[, variable := factor(variable, levels = c('tmean', 'dtr'), labels = c('Daily mean temperature', 'Diurnal range (Tmax − Tmin)'))]
    p <- ggplot2::ggplot(bb, ggplot2::aes(year, anomaly, colour = row)) +
      ggplot2::annotate('rect', xmin = 1963.5, xmax = 1967.5, ymin = -Inf, ymax = Inf, fill = '#F2E3E3') +
      ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = '#9e9e9e') +
      ggplot2::geom_line(linewidth = .4) + ggplot2::geom_point(size = .6) +
      ggplot2::facet_wrap(~variable, ncol = 1, scales = 'free_y') +
      ggplot2::scale_colour_manual(values = c('#2E4A62', '#D1603D', '#5E8C4A'), name = 'Latitude row') +
      ggplot2::labs(x = NULL, y = 'Anomaly from 1961–1990 mean (°C)', subtitle = '20–40° E. Shaded: 1964–1967') +
      theme_pub() + ggplot2::theme(legend.position = 'top')
    png_out(p, 'B_annual_anomalies_1961_1990.png', 150, 110)
  })

  # ------------------------------------------------------------ C. later start years
  section('C. Trends with later start years (stage-19 area-weighted series)', {
    res <- list()
    for (m in METRICS$metric) {
      s <- fread(file.path(sm, paste0('calendar_', m, '_annual_series.csv')))[window == 'calendar' &
        (group_type == 'Africa' | (group_type == 'climate' & climate_period == '1961_1990'))]
      for (st in c(1961L, 1971L, 1979L)) {
        yrs <- st:2023
        res[[length(res) + 1L]] <- s[year %in% yrs, trend_row(TR$fun, mean, year), by = .(group_type, group_name)][
          , `:=`(metric = m, start = st)]
      }
    }
    res <- rbindlist(res); fwrite(res, file.path(out, 'C_trends_by_start_year.csv'))
    a <- res[group_type == 'Africa']
    for (m in METRICS$metric) say(sprintf('Africa %s per decade: %s', mi(m, 'short'),
      paste(a[metric == m, sprintf('%d-2023 %s [%s, %s]', start, fmt_signed(ols_decade, 2),
        fmt(ols_decade - 1.96 * se3, 2), fmt(ols_decade + 1.96 * se3, 2))], collapse = '; ')))
  })

  # ------------------------------------------------------------ D. excluding affected cells; E. maps
  section('D. Africa trends excluding cells with 1965-66 HWD anomalies above 60 days', {
    cells <- fread(file.path(ANALYSIS, 'spatial', 'Africa_cells.csv'))
    template <- terra::rast(file.path(ANALYSIS, 'spatial', 'template.tif'))
    ncy <- open_calendar()
    on_close <- function() ncdf4::nc_close(ncy)
    tryCatch({
      check_grid(ncy, template)
      D <- read_metric_matrix(ncy, 'HWD_EHF', YEARS, cells$cell, terra::ncell(template))
      Hf <- read_metric_matrix(ncy, 'HWF_EHF', YEARS, cells$cell, terra::ncell(template))
    }, finally = on_close())
    ref <- YEARS %in% 1961:1990 & !(YEARS %in% 1965:1966)
    med <- apply(D[, ref, drop = FALSE], 1, stats::median, na.rm = TRUE)
    flag <- (D[, YEARS == 1965] - med > 60) | (D[, YEARS == 1966] - med > 60)
    flag[is.na(flag)] <- FALSE
    w <- cells$Africa_km2
    say(sprintf('Flagged cells: %d (%.1f%% of the domain)', sum(flag), 100 * sum(w[flag]) / sum(w)))
    fwrite(data.table(cell = cells$cell[flag]), file.path(out, 'D_flagged_cells_1965_1966.csv'))
    for (nm in c('HWF', 'HWD')) {
      Y <- if (nm == 'HWF') Hf else D
      all_s <- area_series(Y, w)$mean; ex_s <- area_series(Y[!flag, , drop = FALSE], w[!flag])$mean
      for (st in c(1961L, 1991L)) {
        u <- YEARS >= st
        a <- trend_row(TR$fun, all_s[u], YEARS[u]); b <- trend_row(TR$fun, ex_s[u], YEARS[u])
        say(sprintf('%s %d-2023: all cells %s [%s, %s]; excluding flagged %s [%s, %s] per decade', nm, st,
          fmt_signed(a$ols_decade, 2), fmt(a$ols_decade - 1.96 * a$se3, 2), fmt(a$ols_decade + 1.96 * a$se3, 2),
          fmt_signed(b$ols_decade, 2), fmt(b$ols_decade - 1.96 * b$se3, 2), fmt(b$ols_decade + 1.96 * b$se3, 2)))
      }
    }
    # E. change maps against 1971-1980
    M <- make_mapper(20000); B <- load_borders()
    dec <- function(Y, a, b) { x <- Y[, YEARS %in% a:b, drop = FALSE]; n <- rowSums(is.finite(x)); m <- rowMeans(x, na.rm = TRUE); m[n < 8] <- NA; m }
    panels <- list(); ech <- list()
    for (nm in c('HWF', 'HWD')) {
      Y <- if (nm == 'HWF') Hf else D
      for (base in list(c(1961, 1970), c(1971, 1980))) {
        ch <- dec(Y, 2014, 2023) - dec(Y, base[1], base[2])
        ech[[sprintf('%s_vs_%d_%d', nm, base[1], base[2])]] <- ch
        bins <- sym_bins(ch, paste('E', nm, base[1]))
        panels[[length(panels) + 1L]] <- map_panel(M, B, grid_df(M, ch), fill_div(bins, 'days', len = 30),
          title = paste(nm, 'change'), subtitle = sprintf('2014–2023 minus %d–%d', base[1], base[2]))
      }
      say(sprintf('%s: area with lower 2014-2023 values than baseline: %.1f%% vs 1961-1970; %.1f%% vs 1971-1980', nm,
        100 * sum(w[which(dec(Y, 2014, 2023) < dec(Y, 1961, 1970))]) / sum(w),
        100 * sum(w[which(dec(Y, 2014, 2023) < dec(Y, 1971, 1980))]) / sum(w)))
    }
    # data for Supplementary Fig. S7d (script 43): change 2014-2023 minus each reference decade, per cell
    fwrite(data.table(cell = M$cells$cell, as.data.table(ech)), file.path(out, 'E_change_maps_data.csv'))
    png_out(patchwork::wrap_plots(panels, ncol = 2) + fig_tags(), 'E_change_maps_baseline_1961_vs_1971.png', 180,
      2 * (90 - 3) * diff(M$ylim) / diff(M$xlim) + 30)
  })

  writeLines(lines, file.path(out, 'EARLY_PERIOD_SUMMARY.txt'))
  message('32 complete: ', out)
})
