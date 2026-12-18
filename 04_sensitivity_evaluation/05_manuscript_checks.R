# 05_manuscript_checks.R
# Analyses requested by the "Note to author" and [check] items in the Paper 2 draft.
# Reads existing outputs only (stages 17-19, 25, the calendar NetCDF); writes tables and two
# figures to Analysis_Africa_corrected_v2/manuscript_checks/. Run on the HPC:
#   setwd('/scratch/pma311/Heatwave_SSA/New_Figures_Code/')
#   Sys.setenv(FIG_JOURNAL = 'nature_climate_change')
#   source('05_manuscript_checks.R')
# Then upload manuscript_checks/CHECKS_SUMMARY.txt (and the PNG previews).
#
#  1. Between-zone trend tests: HAC test of the trend in the DIFFERENCE between two zone series
#     (pairwise classes and main climate groups), BH-adjusted.          -> Results, zone section
#  2. Zone ordering under the 1991-2020 Koppen map (rank correlation).  -> Results, zone section
#  3. Largest HWF trends: area above 40/60 days per decade and where.    -> Results, Fig. 2 text
#  4. Location of the small Dsb class.                                  -> Table 2 footnote
#  5. Western Sahara (ESH) in the population inputs.                     -> Limitations
#  6. 1965-1966 long-duration events: where they occur, with maps.       -> Limitations
local({
  cand <- c(Sys.getenv('FIG_SCRIPTS', ''), getwd(),
    file.path(Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA'),
      c('New_Figures_Code', 'Heatwave_Africa_scripts', 'Africa_corrected_trends_v2')))
  cand <- file.path(cand[nzchar(cand)], '02_figure_theme.R'); hit <- cand[file.exists(cand)]
  if (!length(hit)) stop('Cannot find 02_figure_theme.R; set FIG_SCRIPTS to its folder.')
  source(hit[1], local = TRUE)

  out <- file.path(ANALYSIS, 'manuscript_checks'); dir.create(out, showWarnings = FALSE)
  sm <- file.path(ANALYSIS, 'summaries')
  TR <- load_trend_fun(); message('Trend estimator: ', TR$source)
  summary_lines <- c(paste('Manuscript checks', format(Sys.time())), paste('Trend estimator:', TR$source), '')
  say <- function(...) summary_lines <<- c(summary_lines, paste0(...))
  section <- function(title, expr) {
    say('== ', title)
    tryCatch(expr, error = function(e) say('FAILED: ', conditionMessage(e)))
    say('')
  }
  supported <- function(metric, map) {
    r <- fread(file.path(sm, paste0('calendar_', metric, '_climate_rankings.csv')))
    r <- r[window == 'calendar' & climate_period == map & tolower(as.character(support_screen)) %in% c('true', '1')]
    r[, .(code = as.integer(group_id), class = group_name, area_km2)]
  }
  zone_series <- function(metric, map) {
    s <- fread(file.path(sm, paste0('calendar_', metric, '_annual_series.csv')))
    s <- s[window == 'calendar' & group_type == 'climate' & climate_period == map & year %in% YEARS]
    s[, code := suppressWarnings(as.integer(as.character(group_id)))]
    keep_codes <- supported(metric, map)$code   # evaluated outside s[...]: s has its own 'metric' column
    s[code %in% keep_codes, .(code, class = group_name, year, mean, valid_km2)]
  }
  diff_test <- function(a, b, yrs) {   # trend of (a - b) over the same years
    d <- merge(a, b, by = 'year', suffixes = c('_a', '_b'))[year %in% yrs]
    trend_row(TR$fun, d$mean_a - d$mean_b, d$year)
  }

  # ------------------------------------------------------------ 1. between-zone tests
  section('1. Between-zone differences in HWF, HWN and HWD trends (1961-1990 zones)', {
    groups <- c(A = 'Tropical (Af, Am, Aw)', B = 'Arid (BWh, BWk, BSh, BSk)', C = 'Temperate (Cs, Cw, Cf)')
    res <- list()
    for (m in c('HWF_EHF', 'HWN_EHF', 'HWD_EHF')) {
      s <- zone_series(m, '1961_1990')
      # Main-group series: area-weighted (valid km2) combination of the class series.
      s[, grp := substr(class, 1, 1)]
      g <- s[grp %in% names(groups), .(mean = sum(mean * valid_km2) / sum(valid_km2)), by = .(grp, year)]
      for (pd in names(PERIOD_LABEL)) {
        yrs <- if (pd == 'full') YEARS else 1991:2023
        for (pair in list(c('A', 'B'), c('A', 'C'), c('B', 'C'))) {
          r <- diff_test(g[grp == pair[1]], g[grp == pair[2]], yrs)
          res[[length(res) + 1L]] <- data.table(metric = m, period = pd, level = 'main group',
            zone_a = groups[[pair[1]]], zone_b = groups[[pair[2]]], r)
        }
        cls <- unique(s$class)
        for (i in seq_along(cls)) for (j in seq_along(cls)) if (i < j) {
          r <- diff_test(s[class == cls[i]], s[class == cls[j]], yrs)
          res[[length(res) + 1L]] <- data.table(metric = m, period = pd, level = 'class pair',
            zone_a = cls[i], zone_b = cls[j], r)
        }
      }
    }
    res <- rbindlist(res)
    setnames(res, c('ols_decade', 'se3', 'p3'), c('diff_trend_decade', 'diff_se3', 'diff_p3'))
    res[, `:=`(ci_low = diff_trend_decade - 1.96 * diff_se3, ci_high = diff_trend_decade + 1.96 * diff_se3)]
    res[, qBH3 := p.adjust(diff_p3, 'BH'), by = .(metric, period, level)]
    fwrite(res, file.path(out, 'Check1_between_zone_trend_differences.csv'))
    mg <- res[level == 'main group']
    for (k in seq_len(nrow(mg))) with(mg[k], say(sprintf('%s %s: %s minus %s = %s per decade [%s, %s], q = %.3g',
      metric, PERIOD_LABEL[[period]], zone_a, zone_b, fmt_signed(diff_trend_decade, 2), fmt(ci_low, 2), fmt(ci_high, 2), qBH3)))
    cp <- res[level == 'class pair' & metric == 'HWF_EHF']
    say(cp[, sprintf('HWF class pairs with q < 0.05: %d of %d (%s)', sum(qBH3 < .05), .N, PERIOD_LABEL[period]), by = period]$V1)
    say('Interpretation: a significant difference trend means the two zone HWF/HWN/HWD series changed at different rates; this is not a temperature or causal-attribution test.')
  })

  # ------------------------------------------------------------ 2. ordering under the 1991-2020 map
  section('2. Zone ordering: 1961-1990 versus 1991-2020 Koppen maps (HWF trends)', {
    tr <- fread(file.path(sm, 'calendar_HWF_EHF_aggregate_trends.csv'))[group_type == 'climate' & window == 'calendar']
    tr[, code := suppressWarnings(as.integer(as.character(group_id)))]
    both <- list()
    for (map in c('1961_1990', '1991_2020')) {
      sup <- supported('HWF_EHF', map)
      both[[map]] <- tr[climate_period == map & code %in% sup$code, .(class = group_name, period, ols_decade, se3)][, map := map]
    }
    both <- rbindlist(both)
    w <- dcast(both, class + period ~ map, value.var = 'ols_decade')
    setnames(w, c('1961_1990', '1991_2020'), c('trend_map1961', 'trend_map1991'))
    fwrite(w, file.path(out, 'Check2_zone_trends_two_maps.csv'))
    for (pd in names(PERIOD_LABEL)) {
      x <- w[period == pd & is.finite(trend_map1961) & is.finite(trend_map1991)]
      rho <- suppressWarnings(stats::cor(x$trend_map1961, x$trend_map1991, method = 'spearman'))
      top <- function(v) paste(head(x$class[order(-v)], 3), collapse = ', ')
      say(sprintf('%s: %d classes in both maps; Spearman rho = %.2f; top 3 (1961-1990 map) %s; top 3 (1991-2020 map) %s',
        PERIOD_LABEL[[pd]], nrow(x), rho, top(x$trend_map1961), top(x$trend_map1991)))
    }
    say('Classes supported in only one map: ', paste(w[!is.finite(trend_map1961) | !is.finite(trend_map1991), unique(class)], collapse = ', '))
  })

  # ------------------------------------------------------------ 3. largest HWF trends
  cells <- fread(file.path(ANALYSIS, 'spatial', 'Africa_cells.csv'))
  template <- terra::rast(file.path(ANALYSIS, 'spatial', 'template.tif'))
  xy <- terra::xyFromCell(template, cells$cell)
  cells[, `:=`(x = xy[, 1], y = xy[, 2])]
  section('3. Largest HWF trends (for the Fig. 2 description)', {
    rows <- list()
    for (pd in names(PERIOD_LABEL)) {
      z <- merge(read_grid_trends('HWF_EHF', pd)[tested == TRUE], cells[, .(cell, x, y)], by = 'cell')
      q <- stats::quantile(z$ols_decade, c(.5, .9, .99, 1))
      for (thr in c(20, 40, 60)) {
        h <- z[ols_decade > thr]
        rows[[length(rows) + 1L]] <- data.table(period = pd, threshold = thr, area_km2 = sum(h$Africa_km2),
          area_pct = 100 * sum(h$Africa_km2) / sum(z$Africa_km2),
          lon_min = if (nrow(h)) min(h$x) else NA, lon_max = if (nrow(h)) max(h$x) else NA,
          lat_min = if (nrow(h)) min(h$y) else NA, lat_max = if (nrow(h)) max(h$y) else NA,
          lon_median = if (nrow(h)) stats::median(h$x) else NA, lat_median = if (nrow(h)) stats::median(h$y) else NA)
      }
      say(sprintf('%s: median %.1f, 90th pct %.1f, 99th pct %.1f, max %.1f days per decade', PERIOD_LABEL[[pd]], q[1], q[2], q[3], q[4]))
    }
    rows <- rbindlist(rows); fwrite(rows, file.path(out, 'Check3_largest_HWF_trends.csv'))
    for (k in seq_len(nrow(rows))) with(rows[k], say(sprintf('%s > %d days/decade: %.1f%% of area; lon %.1f to %.1f, lat %.1f to %.1f (median %.1f E, %.1f N)',
      PERIOD_LABEL[[period]], threshold, area_pct, lon_min, lon_max, lat_min, lat_max, lon_median, lat_median)))
    # Country attribution of the >40 days/decade area (1991-2023), if the stage-17 weights exist.
    wpath <- file.path(ANALYSIS, 'spatial', 'country_cell_weights.csv')
    if (file.exists(wpath)) {
      wt <- fread(wpath)
      z <- read_grid_trends('HWF_EHF', 'recent')[tested == TRUE & ols_decade > 40, .(cell)]
      cc <- merge(wt, z, by = 'cell')[, .(km2 = sum(weight_km2)), by = country_name][order(-km2)]
      fwrite(cc, file.path(out, 'Check3_countries_HWF_trend_above40_recent.csv'))
      say('Countries with most area above 40 days/decade (1991-2023): ', paste(head(sprintf('%s (%.0f km2)', cc$country_name, cc$km2), 8), collapse = '; '))
    }
  })

  # ------------------------------------------------------------ 4. Dsb location
  section('4. Location of each supported class with under 0.1 million km2', {
    leg <- fread(file.path(ANALYSIS, 'spatial', 'Koppen_legend.csv'))
    sup <- supported('HWF_EHF', '1961_1990')[area_km2 < 1e5]
    for (k in seq_len(nrow(sup))) {
      z <- cells[!is.na(kg_1961_1990) & kg_1961_1990 == sup$code[k]]
      say(sprintf('%s: %d cells, %.0f km2; lon %.1f to %.1f, lat %.1f to %.1f (median %.2f E, %.2f N)',
        sup$class[k], nrow(z), sum(z$Africa_km2), min(z$x), max(z$x), min(z$y), max(z$y), stats::median(z$x), stats::median(z$y)))
      wpath <- file.path(ANALYSIS, 'spatial', 'country_cell_weights.csv')
      if (file.exists(wpath)) {
        cc <- merge(fread(wpath), z[, .(cell)], by = 'cell')[, .(km2 = sum(weight_km2)), by = country_name][order(-km2)]
        say('   countries: ', paste(sprintf('%s (%.0f km2)', cc$country_name, cc$km2), collapse = '; '))
      }
    }
  })

  # ------------------------------------------------------------ 5. Western Sahara
  section('5. Western Sahara (ESH) in the population inputs', {
    pe <- file.path(ANALYSIS, 'population_exposure')
    scope <- fread(file.path(pe, 'population_scope.csv'))
    cov <- fread(file.path(pe, 'population_coverage.csv'))
    say('ESH rows in population_scope.csv: ', nrow(scope[iso3 == 'ESH']),
        ' (products: ', paste(unique(scope[iso3 == 'ESH', product]), collapse = ', '), ')')
    e <- cov[iso3 == 'ESH']
    if (nrow(e)) say(sprintf('ESH assigned population: %s to %s; outside domain: %s',
      format(round(min(e$assigned_population)), big.mark = ','), format(round(max(e$assigned_population)), big.mark = ','),
      format(round(max(e$outside_domain_population)), big.mark = ',')))
    else say('ESH has no population raster in the analysis; residents there are not counted.')
    say('Countries/territories per product-year: ', paste(unique(cov[, .N, by = .(product, year)]$N), collapse = ', '))
  })

  # ------------------------------------------------------------ 6. 1965-1966 long events
  section('6. Long-duration events in 1965-1966 (possible reanalysis artefact)', {
    nc <- open_calendar()
    yrs <- 1961:1990
    say(paste('Historical diagnostic uses', EHF_RUN, 'thresholds; interpret separately from v2 diagnostics.'))
    D <- tryCatch({ check_grid(nc, template)
      read_metric_matrix(nc, 'HWD_EHF', yrs, cells$cell, terra::ncell(template)) },
      finally = ncdf4::nc_close(nc))
    base <- apply(D[, !(yrs %in% 1965:1966), drop = FALSE], 1, stats::median, na.rm = TRUE)
    w <- cells$Africa_km2
    rows <- list()
    for (y in 1963:1968) {
      v <- D[, yrs == y]
      long <- is.finite(v) & v >= 30
      rows[[length(rows) + 1L]] <- data.table(year = y, africa_mean_HWD = sum(v * w, na.rm = TRUE) / sum(w[is.finite(v)]),
        area_pct_HWD_ge_30 = 100 * sum(w[long]) / sum(w[is.finite(v)]),
        lon_median_long = if (any(long)) stats::median(cells$x[long]) else NA,
        lat_median_long = if (any(long)) stats::median(cells$y[long]) else NA)
    }
    rows <- rbindlist(rows); fwrite(rows, file.path(out, 'Check6_HWD_1963_1968.csv'))
    for (k in seq_len(nrow(rows))) with(rows[k], say(sprintf('%d: mean HWD %.1f days; %.1f%% of area with HWD >= 30 days (median location %.1f E, %.1f N)',
      year, africa_mean_HWD, area_pct_HWD_ge_30, lon_median_long, lat_median_long)))
    # Latitude-band contribution of the 1965-66 anomaly.
    an <- rowMeans(D[, yrs %in% 1965:1966, drop = FALSE]) - base
    band <- cut(cells$y, breaks = seq(-40, 40, by = 10))
    bt <- data.table(band, an, w)[is.finite(an), .(mean_anomaly_days = sum(an * w) / sum(w), area_km2 = sum(w)), by = band][order(band)]
    fwrite(bt, file.path(out, 'Check6_HWD_1965_1966_anomaly_by_latitude.csv'))
    say('1965-66 HWD anomaly vs 1961-1990 median (other years), by latitude band: ',
      paste(sprintf('%s %+.1f', bt$band, bt$mean_anomaly_days), collapse = '; '))
    M <- make_mapper(20000); B <- load_borders()
    bins <- sym_bins(an, 'Check6 HWD anomaly 1965-66')
    p <- map_panel(M, B, grid_df(M, an), fill_div(bins, 'days'), title = 'HWD anomaly, mean of 1965 and 1966',
      subtitle = 'Relative to the 1961–1990 median excluding 1965–1966')
    ggplot2::ggsave(file.path(out, 'Check6_HWD_1965_1966_map.png'), p, device = ragg::agg_png,
      width = 120, height = 120 * diff(M$ylim) / diff(M$xlim) + 15, units = 'mm', dpi = 200, bg = 'white')
    say('Map: Check6_HWD_1965_1966_map.png. A localised anomaly in a data-sparse region suggests an artefact; a coherent regional event suggests a real anomaly to cite.')
  })

  writeLines(summary_lines, file.path(out, 'CHECKS_SUMMARY.txt'))
  writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo_31.txt'))
  message('31 complete: ', out, '\nUpload CHECKS_SUMMARY.txt and Check6_HWD_1965_1966_map.png')
})
