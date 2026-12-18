# 01_hazard_figures.R
# Main Figures 1-2 and Supplementary Figures S1-S3 from the corrected EHF outputs
# (stages 17-19). Replaces the figure part of 27_manuscript_spatial_figures.R.
#
#   Sys.setenv(FIG_JOURNAL = 'nature_climate_change')   # or pnas, earths_future, erl, ...
#   source('01_hazard_figures.R')
#
# No grid-cell trend is refitted. Fig. 1 series and slopes are the stage-19 Africa-wide
# (event-conditional for HWM/HWA) results. The only new fits are HWM/HWA sensitivity series on
# fixed cell sets (Fig. S3), made with the project's own stage-16 trend() when available; the
# script stops if that estimator does not reproduce the stage-19 HWF trend.
local({
  cand <- c(Sys.getenv('FIG_SCRIPTS', ''), getwd(),
    file.path(Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA'),
      c('Heatwave_Africa_scripts', 'Heatwave_SSA_scripts', 'Africa_corrected_trends_v2')))
  cand <- file.path(cand[nzchar(cand)], '02_figure_theme.R'); hit <- cand[file.exists(cand)]
  if (!length(hit)) stop('Cannot find 02_figure_theme.R; set FIG_SCRIPTS to its folder.')
  source(hit[1], local = TRUE)

  M  <- make_mapper(10000)   # large panels
  Ms <- make_mapper(20000)   # small panels (five across)
  B  <- load_borders()
  asp <- diff(M$ylim) / diff(M$xlim)
  map_h <- function(ncol, extra = 15, width = P$double) (width / ncol - 3) * asp + extra
  TR <- load_trend_fun(); message('Trend estimator: ', TR$source)
  metrics <- METRICS$metric

  # ------------------------------------------------------------ grid trends and significant area
  trends <- list(); area <- list()
  for (m in metrics) for (pd in c('full', 'recent')) {
    z <- read_grid_trends(m, pd)
    if (!all(z$cell %in% M$cells$cell)) stop('Trend cells outside the domain: ', m, ' ', pd)
    trends[[paste(m, pd)]] <- z
    zt <- z[tested == TRUE]
    area[[length(area) + 1L]] <- data.table(metric = m, period = pd,
      tested_km2 = sum(zt$Africa_km2), supported_km2 = sum(z$Africa_km2),
      increase_pct = 100 * sum(zt$Africa_km2[zt$category == 1L]) / sum(zt$Africa_km2),
      decrease_pct = 100 * sum(zt$Africa_km2[zt$category == -1L]) / sum(zt$Africa_km2),
      increase_pct_BY = 100 * sum(zt$Africa_km2[is.finite(zt$qBY3) & zt$qBY3 < .05 & zt$ols_decade > 0]) / sum(zt$Africa_km2),
      decrease_pct_BY = 100 * sum(zt$Africa_km2[is.finite(zt$qBY3) & zt$qBY3 < .05 & zt$ols_decade < 0]) / sum(zt$Africa_km2))
  }
  area <- rbindlist(area)
  fwrite(area, file.path(FIG_OUT, 'Table_significant_area.csv'))

  # ------------------------------------------------------------ annual fields
  nc <- open_calendar(); on.exit(ncdf4::nc_close(nc), add = TRUE)
  check_grid(nc, M$template)
  w <- M$cells$Africa_km2
  s19 <- function(m, what) fread(file.path(ANALYSIS, 'summaries', paste0('calendar_', m, '_', what, '.csv')))
  series <- list(); fixed <- list(); fits <- list(); change <- list(); late <- list(); fixed_area <- list()
  for (m in metrics) {
    message('Reading annual fields: ', m)
    Y <- read_metric_matrix(nc, m, YEARS, M$cells$cell, terra::ncell(M$template))
    all_cells <- area_series(Y, w)
    ref <- s19(m, 'annual_series')[group_type == 'Africa'][order(year)]
    if (!identical(as.integer(ref$year), YEARS)) stop('Stage-19 Africa series years differ for ', m)
    dev <- max(abs(all_cells$mean - ref$mean), na.rm = TRUE)
    if (!is.finite(dev) || dev > 1e-4 * max(1, max(abs(ref$mean), na.rm = TRUE)))
      stop('Recomputed Africa series does not match stage 19 for ', m, ' (max difference ', dev, ')')
    series[[m]] <- data.table(metric = m, year = YEARS, all_cells = all_cells$mean,
      valid_fraction_all = all_cells$valid_km2 / sum(w))
    # Matched decades: at least eight finite years in each decade.
    e <- Y[, YEARS %in% EARLY_DECADE, drop = FALSE]; l <- Y[, YEARS %in% 2014:2023, drop = FALSE]
    ne <- rowSums(is.finite(e)); nl <- rowSums(is.finite(l))
    early_mean <- rowMeans(e, na.rm = TRUE); late_mean <- rowMeans(l, na.rm = TRUE)
    change[[m]] <- ifelse(ne >= 8 & nl >= 8, late_mean - early_mean, NA_real_)
    late[[m]] <- ifelse(nl >= 8, late_mean, NA_real_)
    tr19 <- s19(m, 'aggregate_trends')[group_type == 'Africa' & period == 'full']
    stopifnot(nrow(tr19) == 1)
    if (m == 'HWF_EHF') verify_estimator(TR, ref$mean, YEARS, tr19, paste('Africa HWF', yr_lab(YEARS)))
    fits[[length(fits) + 1L]] <- data.table(metric = m, series = 'stage19_event_conditional', source = 'stage 19',
      tr19[, .(n, ols_decade, se3, p3, sen_decade)], area_pct = 100)
    # Sensitivity for HWM/HWA only: fixed cell sets with values in >= each FIX_MIN_FRAC share of years.
    if (!mi(m, 'complete')) for (fr in FIX_MIN_FRAC) {
      keep <- rowSums(is.finite(Y)) >= ceiling(fr * length(YEARS))
      if (!any(keep)) { warning('No cells meet FIX_MIN_FRAC = ', fr, ' for ', m, call. = FALSE); next }
      fx <- area_series(Y[keep, , drop = FALSE], w[keep])
      tag <- paste0('fixed_', round(100 * fr), 'pct_years')
      fixed_area[[paste(m, tag)]] <- sum(w[keep]) / sum(w)
      fixed[[length(fixed) + 1L]] <- data.table(metric = m, set = tag, min_frac = fr, year = YEARS, value = fx$mean,
        area_pct = 100 * sum(w[keep]) / sum(w))
      fits[[length(fits) + 1L]] <- data.table(metric = m, series = tag, source = TR$source,
        trend_row(TR$fun, fx$mean, YEARS), area_pct = 100 * sum(w[keep]) / sum(w))
    }
    rm(Y, e, l); gc(verbose = FALSE)
  }
  series <- rbindlist(series)
  fixed <- rbindlist(fixed)
  fits <- rbindlist(fits, use.names = TRUE)
  fits[, `:=`(ci_low = ols_decade - 1.96 * se3, ci_high = ols_decade + 1.96 * se3)]
  fwrite(series, file.path(FIG_OUT, 'Table_Africa_annual_series.csv'))
  fwrite(fixed, file.path(FIG_OUT, 'Table_HWM_HWA_fixed_cell_sensitivity.csv'))
  fwrite(fits, file.path(FIG_OUT, 'Table_Africa_series_trends.csv'))
  shown <- fits[series == 'stage19_event_conditional']   # primary: stage-19 series for every index

  # ------------------------------------------------------------ Figure 1: change maps + Africa series
  maps1 <- lapply(metrics, function(m) {
    bins <- sym_bins(change[[m]], paste('Fig1 change', m))
    map_panel(Ms, B, grid_df(Ms, change[[m]]), fill_div(bins, mi(m, 'unit'), len = 26),
      # Short bold index name; description on the subtitle so titles fit five panels across.
      title = mi(m, 'short'),
      subtitle = paste0(mi(m, 'long'), '\n2014\u20132023 minus ', yr_lab(EARLY_DECADE)))
  })
  ser1 <- lapply(metrics, function(m) {
    f <- shown[metric == m]
    d <- series[metric == m, .(year, value = all_cells)]
    ok <- is.finite(d$value)
    d[, fitted := mean(value[ok]) + f$ols_decade / 10 * (year - mean(year[ok]))]
    sub <- sprintf('%s [%s, %s] per decade', fmt_signed(f$ols_decade, 2), fmt(f$ci_low, 2), fmt(f$ci_high, 2))
    if (!mi(m, 'complete')) sub <- paste0(sub, '\nMean over cells with an event')
    ggplot2::ggplot(d, ggplot2::aes(year, value)) +
      ggplot2::geom_line(linewidth = .3, colour = '#2E4A62', na.rm = TRUE) +
      ggplot2::geom_point(size = .3, colour = '#2E4A62', na.rm = TRUE) +
      ggplot2::geom_line(ggplot2::aes(y = fitted), linewidth = .4, colour = '#B2182B', linetype = '22') +
      ggplot2::scale_x_continuous(breaks = c(1970, 1990, 2010), expand = ggplot2::expansion(mult = .02)) +
      ggplot2::labs(x = NULL, y = mi(m, 'unit'), subtitle = sub) + theme_pub()
  })
  h1 <- min(P$max_main, map_h(5, 16) + 42)
  fig1 <- patchwork::wrap_plots(c(maps1, ser1), nrow = 2, heights = c(map_h(5, 16), 42)) + fig_tags()
  export_fig(fig1, 'Fig1_hazard_change_and_series', h1)

  # ------------------------------------------------------------ Figure 2: HWF trends + significant area
  full <- trends[['HWF_EHF full']]; rec <- trends[['HWF_EHF recent']]
  # FIG2_SCALE = 'shared' (default; panels directly comparable, one colour bar) or 'separate'
  # (each panel's own bins; the legend must then say so). Bins are centred on zero but not forced
  # to be symmetric (div_bins_asym); FIG2_BINS sets the number of positive steps (default 10).
  FIG2_SCALE <- Sys.getenv('FIG2_SCALE', 'shared')
  if (!FIG2_SCALE %in% c('shared', 'separate')) stop("FIG2_SCALE must be 'shared' or 'separate'")
  k_pos <- as.integer(Sys.getenv('FIG2_BINS', '10'))
  if (!is.finite(k_pos) || k_pos < 4L) stop('FIG2_BINS must be an integer of at least 4')
  if (FIG2_SCALE == 'shared') {
    bins2a <- bins2b <- div_bins_asym(c(full$ols_decade, rec$ols_decade), 'Fig2 HWF trends (shared)', k_pos = k_pos)
  } else {
    bins2a <- div_bins_asym(full$ols_decade, paste('Fig2a HWF trend', yr_lab(YEARS)), k_pos = k_pos)
    bins2b <- div_bins_asym(rec$ols_decade, 'Fig2b HWF trend 1991-2023', k_pos = k_pos)
  }
  # Map panels carry only the period as a centred title (clear of the panel letters); the
  # meaning of the dots is given in the legend, and the significant area in panel c.
  trend_map <- function(Mx, z, bins, title, block, dot) {
    st <- stipple(Mx, z$cell, ifelse(z$tested, z$sig, NA), z$Africa_km2, block)
    list(plot = map_panel(Mx, B, grid_df(Mx, z$ols_decade, z$cell), fill_div_asym(bins, 'HWF trend (days per decade)'),
      title = title, subtitle = NULL, dots = st$dots, dot_size = dot) +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = .5)), stipple = st)
  }
  a2 <- trend_map(M, full, bins2a, PERIOD_LABEL[['full']], 5L, .07)
  b2 <- trend_map(M, rec, bins2b, PERIOD_LABEL[['recent']], 5L, .07)
  bar <- melt(area[, .(metric, period, Increase = increase_pct, Decrease = -decrease_pct)],
    id.vars = c('metric', 'period'), variable.name = 'direction', value.name = 'pct')
  bar[, index := factor(METRICS$short[match(metric, METRICS$metric)], levels = rev(METRICS$short))]
  bar[, period_lab := factor(PERIOD_LABEL[period], levels = PERIOD_LABEL)]
  inc <- bar[direction == 'Increase']
  c2 <- ggplot2::ggplot(bar, ggplot2::aes(pct, index, fill = direction)) +
    ggplot2::geom_col(width = .68) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = '#4d4d4d') +
    ggplot2::geom_text(data = inc, ggplot2::aes(label = fmt(pct, 0)), hjust = -.15,
      size = P$small / ggplot2::.pt, family = FAMILY, colour = '#333333') +
    ggplot2::facet_wrap(~period_lab, ncol = 1) +
    ggplot2::scale_fill_manual(values = PAL$sig[c('Increase', 'Decrease')], name = NULL) +
    ggplot2::scale_x_continuous(limits = c(-max(5, ceiling(max(area$decrease_pct) / 5) * 5), 112),
      breaks = c(0, 50, 100), labels = function(x) fmt(abs(x), 0)) +
    ggplot2::labs(x = '% of tested area, BH q < 0.05', y = NULL) +
    theme_pub() + ggplot2::theme(legend.position = 'bottom', legend.key.size = grid::unit(2, 'mm'))
  h2 <- min(P$max_main, map_h(2.6, 22))
  # Maps a and b are nested so that, with a shared scale, their identical colour bars are
  # collected into one beneath both maps; panel c keeps its own increase/decrease legend.
  maps2 <- (a2$plot | b2$plot) +
    patchwork::plot_layout(guides = if (FIG2_SCALE == 'shared') 'collect' else 'keep') &
    ggplot2::theme(legend.position = 'bottom')
  fig2 <- patchwork::wrap_plots(maps2, c2, nrow = 1, widths = c(2, .62)) + fig_tags()
  export_fig(fig2, 'Fig2_HWF_trend_significance', h2)

  # ------------------------------------------------------------ Figure S1: five-index atlas (two pages)
  atlas_rows <- function(ms) {
    out <- list()
    for (m in ms) {
      zf <- trends[[paste(m, 'full')]]; zr <- trends[[paste(m, 'recent')]]
      bt <- sym_bins(c(zf$ols_decade, zr$ols_decade), paste('S1 trends', m))
      bm <- seq_bins(late[[m]], paste('S1 mean', m))
      out <- c(out, list(
        map_panel(M, B, grid_df(M, late[[m]]), fill_seq(bm, mi(m, 'unit')),
          title = paste(mi(m, 'short'), mi(m, 'long'), sep = ' · '), subtitle = 'Mean, 2014–2023'),
        trend_map(M, zf, bt, paste0('OLS trend, ', yr_lab(YEARS)), mi(m, 'unit'), 5L, .06)$plot,
        trend_map(M, zr, bt, 'OLS trend, 1991–2023', mi(m, 'unit'), 5L, .06)$plot))
    }
    out
  }
  rows_a <- metrics[1:3]; rows_b <- metrics[4:5]
  hs <- map_h(3, 18)
  export_fig(patchwork::wrap_plots(atlas_rows(rows_a), ncol = 3) + fig_tags(), 'FigS1a_atlas_HWF_HWN_HWD',
    min(P$max_supp, 3 * hs), kind = 'supp')
  export_fig(patchwork::wrap_plots(atlas_rows(rows_b), ncol = 3) + fig_tags(), 'FigS1b_atlas_HWM_HWA',
    min(P$max_supp, 2 * hs), kind = 'supp')

  # ------------------------------------------------------------ Figure S2: exact cell-level significance
  cat_panel <- function(z, title) {
    d <- grid_df(Ms, as.numeric(z$category), z$cell)
    d$value <- factor(d$value, levels = c(-1, 0, 1), labels = names(PAL$sig))
    p <- map_panel(Ms, B, d, ggplot2::scale_fill_manual(values = PAL$sig, drop = FALSE, na.translate = FALSE,
      na.value = NA, name = 'OLS-HAC slope, BH q < 0.05'), title = title)
    # ggplot2 >= 3.5 draws keys for levels absent from a panel only when show.legend = TRUE;
    # without it, panels with no significant decrease produce a second, incomplete legend.
    p$layers[[1]]$show.legend <- TRUE
    p
  }
  s2 <- list()
  for (pd in c('full', 'recent')) for (m in metrics)
    s2[[length(s2) + 1L]] <- cat_panel(trends[[paste(m, pd)]], paste(mi(m, 'short'), PERIOD_LABEL[[pd]]))
  figS2 <- patchwork::wrap_plots(s2, ncol = 5, guides = 'collect') + fig_tags() &
    ggplot2::theme(legend.position = 'bottom')
  export_fig(figS2, 'FigS2_cell_significance', min(P$max_supp, 2 * map_h(5, 8) + 12), kind = 'supp')

  # ------------------------------------------------------------ Figure S3: HWM/HWA composition sensitivity
  ims <- METRICS[complete == FALSE, metric]
  comp <- rbindlist(list(
    series[metric %in% ims, .(metric, year, value = all_cells, lab = 'Stage 19: cells with an event (primary)')],
    fixed[, .(metric, year, value, lab = sprintf('Fixed cells, values in %s of years (%s of area)',
      ifelse(min_frac >= 1, 'all', pct(100 * min_frac)), pct(area_pct)))]))
  comp[, index := METRICS$short[match(metric, METRICS$metric)]]
  labs_s3 <- unique(comp$lab)
  cols_s3 <- stats::setNames(c('#1a1a1a', '#D1603D', '#4D86B8', '#7A3E8C')[seq_along(labs_s3)], labs_s3)
  vf <- series[metric %in% ims][, index := METRICS$short[match(metric, METRICS$metric)]]
  s3a <- ggplot2::ggplot(comp, ggplot2::aes(year, value, colour = lab)) +
    ggplot2::geom_line(linewidth = .35, na.rm = TRUE) +
    ggplot2::facet_wrap(~index, nrow = 1, scales = 'free_y') +
    ggplot2::scale_colour_manual(values = cols_s3, name = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1)) +
    ggplot2::labs(x = NULL, y = '°C²') + theme_pub() + ggplot2::theme(legend.position = 'top')
  s3b <- ggplot2::ggplot(vf, ggplot2::aes(year, 100 * valid_fraction_all)) +
    ggplot2::geom_line(linewidth = .35, colour = '#2E4A62') +
    ggplot2::facet_wrap(~index, nrow = 1) +
    ggplot2::labs(x = NULL, y = '% of domain with an event') + theme_pub()
  export_fig((s3a / s3b) + patchwork::plot_layout(heights = c(1.5, 1)) + fig_tags(),
    'FigS3_intensity_composition', 110, kind = 'supp')

  write_limits_audit('27')

  # ------------------------------------------------------------ draft legends and methods notes
  ar <- function(m, pd, col) area[metric == m & period == pd][[col]]
  hwf <- fits[metric == 'HWF_EHF' & series == 'stage19_event_conditional']
  sens <- fits[grepl('^fixed_', series), sprintf('%s %s per decade [%s, %s] on fixed cells with values in %s of years (%s of area)',
    METRICS$short[match(metric, METRICS$metric)], fmt_signed(ols_decade, 2), fmt(ci_low, 2), fmt(ci_high, 2),
    ifelse(grepl('_100pct_', series), 'all', sub('fixed_(\\d+)pct_years', '\\1%', series)), pct(area_pct))]
  dots_txt <- if (STIPPLE == 'none') 'Exact cell-level significance is shown in Supplementary Fig. S2. ' else paste0(
    'Dots mark 0.5-degree blocks in which most tested cells are not significant (BH q >= 0.05); the same convention ',
    'is used in every map. ')
  legend_lines <- c(
    paste0('# Draft figure legends (script 27, ', P$label, ')'), '',
    paste0('## Figure 1 | Heatwave hazard across the supported African domain, ', TREND_START, '-2023.'),
    paste0('a-e, Difference in mean annual heatwave frequency (HWF), number (HWN), longest duration (HWD), ',
      'mean magnitude (HWM) and peak amplitude (HWA) between 2014-2023 and ', min(EARLY_DECADE), '-', max(EARLY_DECADE), ', for cells with at least eight ',
      'finite years in each decade. f-j, Area-weighted annual means (stage 19) with OLS fits (dashed); values give the slope per ',
      'decade with 95% HAC (lag 3) intervals. HWF increased by ', fmt(hwf$ols_decade, 1), ' days per decade [',
      fmt(hwf$ci_low, 1), ', ', fmt(hwf$ci_high, 1), ']. HWM and HWA are defined only in years with an event, so their ',
      'annual means cover the cells with an event in that year; the share of the domain with an event changes over time ',
      '(Supplementary Fig. S3). White: outside the supported domain or insufficient data.'), '',
    '## Figure 2 | Trends in annual heatwave days and the area with significant change.',
    paste0('a, b, OLS trends in HWF for ', TREND_START, '-2023 and 1991-2023 (', if (FIG2_SCALE == 'shared') 'shared colour scale' else 'separate colour scales for each period', '; end bins include values beyond the ',
      'displayed range). Significance uses HAC (lag 3) standard errors with Benjamini-Hochberg correction across tested ',
      'cells, separately for each index and period. ', dots_txt,
      'c, Percentage of tested area with significant increases (right) and decreases (left). Significant HWF increases cover ',
      pct(ar('HWF_EHF', 'full', 'increase_pct')), ' (', TREND_START, '-2023) and ', pct(ar('HWF_EHF', 'recent', 'increase_pct')),
      ' (1991-2023) of tested area; with Benjamini-Yekutieli correction, ',
      pct(ar('HWF_EHF', 'full', 'increase_pct_BY')), ' and ', pct(ar('HWF_EHF', 'recent', 'increase_pct_BY')), '.'), '',
    '## Supplementary Fig. S1 | Five-index atlas. Mean 2014-2023 and OLS trends for both periods; dots as in Fig. 2.',
    '## Supplementary Fig. S2 | Cell-level significance of OLS-HAC slopes (BH q < 0.05) for every index and period.',
    paste0('## Supplementary Fig. S3 | Sensitivity of HWM and HWA to event-year composition. Upper: Africa-wide means over ',
      'cells with an event in each year (stage 19, primary) and over fixed cell sets. ', paste(sens, collapse = '; '),
      '. Lower: share of the domain with at least one event.'))
  writeLines(legend_lines, file.path(FIG_OUT, 'Figure_legends_draft_27.md'))
  writeLines(c(
    paste('Journal profile:', P$label, '| width', P$double, 'mm | text', P$small, '-', P$base, 'pt | font', FAMILY),
    paste('Trend estimator for new Africa-wide fits:', TR$source),
    'Grid-cell trends, q-values and stage-19 Africa series are read, not refitted; recomputed Africa series are checked against stage 19.',
    'Fig. 1 series and slopes: stage-19 Africa-wide area-weighted means (event-conditional for HWM/HWA). Primary result.',
    paste('HWM/HWA fixed-cell sensitivity (Fig. S3 only): cells finite in at least', paste(FIX_MIN_FRAC, collapse = ' and '),
      'of years', TREND_START, '- 2023 (FIX_MIN_FRAC).'),
    'Colour scales are binned; outer bins are set at the 98th percentile of |x| (or x) and include values beyond. See Colour_limits_27.csv.',
    paste0('Fig. 2a,b: diverging bins centred on zero (', FIG2_SCALE, ' scale), with up to ', k_pos, ' positive steps reaching the 98th percentile of positive trends; ',
      'the negative side uses the same step and only as many bins as the 98th percentile of negative trends needs.'),
    if (STIPPLE == 'none') 'Stippling: none (STIPPLE = none); significance shown in Fig. S2 and Fig. 2c.' else
      'Stippling (fixed convention, all panels): 5 x 5 native-cell blocks (0.5 degrees) marked when more than half of tested cells are not significant (BH q >= 0.05) and at least half of cells were tested.',
    paste('TIFF:', P$dpi, 'dpi, LZW compression; vector PDF also written.'),
    'Maps: native 0.1-degree values displayed by nearest neighbour on Lambert azimuthal equal-area grids (10 km large panels, 20 km small panels). All statistics use native cells.',
    'Exact cell-level significance: Fig. S2. BY-adjusted percentages: Table_significant_area.csv.'),
    file.path(FIG_OUT, 'FIGURE_METHODS_27.txt'))
  writeLines(capture.output(sessionInfo()), file.path(FIG_OUT, 'sessionInfo_27.txt'))
  message('27 complete: ', FIG_OUT)
})
