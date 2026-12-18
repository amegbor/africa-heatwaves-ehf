# 02_zone_exposure_figures.R
# Main Figures 3-5 and Supplementary Figures S4-S6: climatic-zone contrasts, population
# exposure and exposure drivers. Supersedes the base-R figures in 05_exposure_results.R
# (keep running 26 for its tables). Run 06_exposure_decomposition.R first.
#
#   Sys.setenv(FIG_JOURNAL = 'nature_climate_change')
#   source('02_zone_exposure_figures.R')
#
# Degree-of-urbanisation labels MUST come from the WorldPop/GHS-DUG product documentation.
# Provide them once, either as
#   population_exposure/urbanisation_L1_legend.csv  with columns code,label,source
# or as Sys.setenv(URBAN_LABELS = '<code>=<label>,...') with labels from: Rural, Urban cluster,
# Urban centre. The script stops if neither is given, and writes Urbanisation_legend_lookup.txt
# with the product description and documentation files it found, to help you read the legend.
local({
  cand <- c(Sys.getenv('FIG_SCRIPTS', ''), getwd(),
    file.path(Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA'),
      c('Heatwave_Africa_scripts', 'Heatwave_SSA_scripts', 'Africa_corrected_trends_v2')))
  cand <- file.path(cand[nzchar(cand)], '02_figure_theme.R'); hit <- cand[file.exists(cand)]
  if (!length(hit)) stop('Cannot find 02_figure_theme.R; set FIG_SCRIPTS to its folder.')
  source(hit[1], local = TRUE)

  M <- make_mapper(10000); B <- load_borders()
  asp <- diff(M$ylim) / diff(M$xlim)
  pe <- file.path(ANALYSIS, 'population_exposure'); sm <- file.path(ANALYSIS, 'summaries')
  cache <- file.path(pe, 'cell_population_cache_v1')
  dec_path <- file.path(ANALYSIS, 'exposure_decomposition', 'Table_exposure_decomposition.csv')
  if (!file.exists(dec_path)) stop('Run 06_exposure_decomposition.R first: ', dec_path)
  G1 <- 'Population_Global1_UNadj_1km'; G2 <- 'Population_Global2_R2025A_1km'
  kgl <- fread(file.path(ANALYSIS, 'spatial', 'Koppen_legend.csv'))
  scope <- fread(file.path(pe, 'population_scope.csv'))
  nc <- open_calendar(); on.exit(ncdf4::nc_close(nc), add = TRUE)
  check_grid(nc, M$template)

  # ------------------------------------------------------------ supported climatic zones
  rank <- fread(file.path(sm, 'calendar_HWF_EHF_climate_rankings.csv'))
  rank[, support := tolower(as.character(support_screen)) %in% c('true', '1')]
  zones <- rank[climate_period == '1961_1990' & support == TRUE,
    .(code = as.integer(group_id), class = group_name, area_km2)][order(code)]
  if (!nrow(zones)) stop('No supported 1961-1990 climatic zones in the stage-19 ranking')
  zones[, letter := substr(class, 1, 1)]
  zones[, group := factor(unname(KG_GROUP[letter]), levels = unname(KG_GROUP[KG_GROUP %in% KG_GROUP[letter]]))]
  zones[, idx := seq_len(.N)]
  zone_rows <- nrow(zones)

  # ------------------------------------------------------------ Figure 3: zone anomaly matrix + forest plots
  sr <- fread(file.path(sm, 'calendar_HWF_EHF_annual_series.csv'))[group_type == 'climate' & climate_period == '1961_1990']
  sr[, code := suppressWarnings(as.integer(as.character(group_id)))]
  sr <- sr[code %in% zones$code & year %in% YEARS]
  sr[, anom := mean - mean(mean[year %in% ANOM_BASE], na.rm = TRUE), by = code]
  sr <- merge(sr, zones[, .(code, class, group, idx)], by = 'code')
  bins3 <- sym_bins(sr$anom, 'Fig3 HWF anomaly matrix')
  p3a <- ggplot2::ggplot(sr, ggplot2::aes(year, stats::reorder(class, -idx), fill = anom)) +
    ggplot2::geom_tile() +
    fill_div(bins3, paste0('HWF anomaly relative to ', yr_lab(ANOM_BASE), ' (days)'), len = 45) +
    ggplot2::facet_grid(group ~ ., scales = 'free_y', space = 'free_y') +
    ggplot2::scale_x_continuous(expand = c(0, 0), breaks = seq(1965, 2020, by = 10)) +
    ggplot2::labs(x = NULL, y = NULL) + theme_pub() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
      legend.position = 'bottom', legend.title.position = 'top', legend.title = ggplot2::element_text(hjust = .5),
      strip.text.y = ggplot2::element_text(angle = 0), panel.spacing = grid::unit(1, 'mm'))

  zone_trends <- function(ms) {
    tr <- rbindlist(lapply(ms, function(m) fread(file.path(sm, paste0('calendar_', m, '_aggregate_trends.csv')))))
    tr <- tr[group_type == 'climate' & climate_period == '1961_1990']
    tr[, code := suppressWarnings(as.integer(as.character(group_id)))]
    tr <- merge(tr[code %in% zones$code], zones[, .(code, class, group, idx)], by = 'code')
    tr[, `:=`(lo = ols_decade - 1.96 * se3, hi = ols_decade + 1.96 * se3, sig = is.finite(qBH3) & qBH3 < .05,
      plab = factor(PERIOD_LABEL[period], levels = PERIOD_LABEL),
      index = factor(paste0(METRICS$short[match(metric, METRICS$metric)], ' (', METRICS$unit[match(metric, METRICS$metric)], ')'),
        levels = paste0(METRICS$short, ' (', METRICS$unit, ')')))]
    tr[, y := -idx + ifelse(period == 'full', .17, -.17)]
    tr[]
  }
  forest <- function(d) ggplot2::ggplot(d, ggplot2::aes(ols_decade, y, colour = plab)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = '#9e9e9e', linetype = '22') +
    ggplot2::geom_linerange(ggplot2::aes(xmin = lo, xmax = hi), linewidth = .35, na.rm = TRUE) +
    ggplot2::geom_point(data = d[sig == TRUE], ggplot2::aes(fill = plab), shape = 21, size = 1.1, stroke = .3) +
    ggplot2::geom_point(data = d[sig == FALSE], fill = 'white', shape = 21, size = 1.1, stroke = .3) +
    ggplot2::facet_grid(group ~ index, scales = 'free', space = 'free_y') +
    ggplot2::scale_y_continuous(breaks = -zones$idx, labels = function(b) zones$class[match(-round(b), zones$idx)],
      expand = ggplot2::expansion(add = .6)) +
    ggplot2::scale_colour_manual(values = PAL$period, name = NULL, aesthetics = c('colour', 'fill')) +
    ggplot2::labs(x = 'OLS trend per decade with 95% HAC interval', y = NULL) + theme_pub() +
    ggplot2::theme(legend.position = 'top', strip.text.y = ggplot2::element_text(angle = 0),
      panel.spacing = grid::unit(1.5, 'mm'))
  zt <- zone_trends(c('HWF_EHF', 'HWN_EHF', 'HWD_EHF'))
  fwrite(zt, file.path(FIG_OUT, 'Table_zone_trends_Fig3.csv'))
  hA <- zone_rows * 3 + 20; hB <- zone_rows * 4.6 + 22
  export_fig((p3a / forest(zt)) + patchwork::plot_layout(heights = c(hA, hB)) + fig_tags(),
    'Fig3_climatic_zone_contrasts', min(P$max_main, hA + hB))

  # ------------------------------------------------------------ population helpers
  memo <- new.env()
  pop_year <- function(prod, y) {
    key <- paste(prod, y)
    if (!is.null(memo[[key]])) return(memo[[key]])
    iso <- sort(unique(scope[product == prod & year == y, iso3]))
    f <- file.path(cache, paste(prod, iso, y, 'rds', sep = '.'))
    if (!length(f) || !all(file.exists(f))) stop('Missing population caches for ', prod, ' ', y)
    x <- rbindlist(lapply(f, function(p) as.data.table(readRDS(p)$cells)))
    x[, cell := as.integer(cell)]
    memo[[key]] <- x
    x
  }
  urban_labels <- function(observed) {
    legend_csv <- file.path(pe, 'urbanisation_L1_legend.csv')
    ov <- Sys.getenv('URBAN_LABELS', '')
    if (nzchar(ov)) {
      parts <- strsplit(trimws(strsplit(ov, ',', fixed = TRUE)[[1]]), '=', fixed = TRUE)
      lg <- data.table(code = as.integer(trimws(vapply(parts, `[`, '', 1))), label = trimws(vapply(parts, `[`, '', 2)),
        source = 'URBAN_LABELS environment variable')
    } else if (file.exists(legend_csv)) {
      lg <- fread(legend_csv)
      if (!all(c('code', 'label', 'source') %in% names(lg))) stop(legend_csv, ' needs columns code,label,source')
      lg[, code := as.integer(code)]
    } else {
      # Help locate the documented legend; nothing is inferred from the data.
      man <- tryCatch(fread(file.path(ROOT, 'Data', 'WorldPop', 'Inventory', 'worldpop_manifest_Africa.csv')), error = function(e) NULL)
      txt <- c('No urbanisation legend supplied. Read the class codes from the product documentation below,',
        paste0('then create ', legend_csv, ' (columns code,label,source) or set URBAN_LABELS.'), '')
      if (!is.null(man) && 'filename' %in% names(man)) {
        d <- man[product == 'Urbanisation_Global2_R2025A' & grepl('_GRID_L1_', filename, fixed = TRUE)][1]
        txt <- c(txt, 'Manifest record for an L1 raster:', paste(names(d), unlist(d), sep = ': '), '')
      }
      docs <- list.files(file.path(ROOT, 'Data', 'WorldPop', 'Urbanisation'), recursive = TRUE, full.names = TRUE,
        pattern = '(?i)(readme|legend|lookup|metadata|[.]txt$|[.]pdf$|[.]json$|[.]xml$|[.]qml$|[.]clr$)', ignore.case = TRUE)
      txt <- c(txt, 'Documentation-like files found under Data/WorldPop/Urbanisation:', if (length(docs)) docs else '(none)', '',
        'Product: Degree of Urbanisation classes, WorldPop Global2 R2025A with GHSL GHS-DUG; doi:10.5258/SOTON/WP00879.',
        paste('Observed L1 codes in the exposure tables:', paste(observed, collapse = ', ')))
      writeLines(txt, file.path(FIG_OUT, 'Urbanisation_legend_lookup.txt'))
      stop('Urbanisation legend not supplied; see ', file.path(FIG_OUT, 'Urbanisation_legend_lookup.txt'))
    }
    if (anyNA(lg$code) || anyDuplicated(lg$code)) stop('Urbanisation legend codes must be unique integers')
    if (anyDuplicated(lg$label)) stop('Each urbanisation label must map to one code in the L1 legend')
    bad <- setdiff(lg$label, names(PAL$urban))
    if (length(bad)) stop('Unrecognised urbanisation labels: ', paste(bad, collapse = ', '),
      '. Use: ', paste(names(PAL$urban), collapse = ', '))
    miss <- setdiff(observed, lg$code)
    if (length(miss)) stop('Observed urbanisation codes absent from the legend: ', paste(miss, collapse = ', '))
    fwrite(lg[order(code)], file.path(FIG_OUT, 'Urbanisation_legend_used.csv'))
    stats::setNames(lg$label, lg$code)
  }

  # ------------------------------------------------------------ Figure 4: exposure
  ex <- fread(file.path(pe, 'exposure_covered_Africa.csv'))
  ex[, release := ifelse(product == G1, 'Global1', 'Global2')]
  area_hwf <- fread(file.path(sm, 'calendar_HWF_EHF_annual_series.csv'))[group_type == 'Africa' & year >= 2000 & year <= 2023, .(year, mean)]
  overlap_rect <- ggplot2::annotate('rect', xmin = 2014.5, xmax = 2020.5, ymin = -Inf, ymax = Inf, fill = '#EFEFEF')
  rel_lines <- function(d, y, ylab, sub = NULL, area = NULL) {
    p <- ggplot2::ggplot() + overlap_rect
    if (!is.null(area)) p <- p + ggplot2::geom_line(data = area, ggplot2::aes(year, mean), colour = '#9e9e9e', linewidth = .35, linetype = '22')
    p + ggplot2::geom_line(data = d, ggplot2::aes(year, .data[[y]], colour = release), linewidth = .45) +
      ggplot2::geom_point(data = d, ggplot2::aes(year, .data[[y]], colour = release), size = .45) +
      ggplot2::scale_colour_manual(values = PAL$release, name = NULL) +
      ggplot2::scale_x_continuous(breaks = c(2000, 2010, 2020)) +
      ggplot2::labs(x = NULL, y = ylab, subtitle = sub) + theme_pub() +
      ggplot2::theme(legend.position = 'inside', legend.position.inside = c(.02, .98), legend.justification = c(0, 1),
        legend.key.size = grid::unit(2, 'mm'))
  }
  ex[, person_days_bn := person_days / 1e9]
  p4a <- rel_lines(ex, 'population_weighted_HWF', 'Heatwave days per resident', 'Dashed: area-weighted mean HWF', area_hwf)
  p4b <- rel_lines(ex, 'person_days_bn', 'Person-days (billions)', 'Shaded: release overlap') + ggplot2::theme(legend.position = 'none')
  ur <- fread(file.path(pe, 'exposure_urbanisation_covered_Africa.csv'))[product == G2]
  ur[, urban_code := suppressWarnings(as.integer(as.character(urban_code)))]
  ulab <- urban_labels(sort(unique(stats::na.omit(ur$urban_code))))
  ur_na <- ur[is.na(urban_code), .(year, unclassified_population = population_assigned)]
  fwrite(ur_na, file.path(FIG_OUT, 'Urbanisation_unclassified_population.csv'))
  ur <- ur[!is.na(urban_code)]
  ur[, class := factor(ulab[as.character(urban_code)], levels = names(PAL$urban))]
  p4c <- ggplot2::ggplot(ur, ggplot2::aes(year, population_weighted_HWF, colour = class)) +
    ggplot2::geom_line(linewidth = .45) + ggplot2::geom_point(size = .45) +
    ggplot2::scale_colour_manual(values = PAL$urban, name = NULL) +
    ggplot2::scale_x_continuous(breaks = c(2015, 2019, 2023)) +
    ggplot2::labs(x = NULL, y = 'Heatwave days per resident', subtitle = 'Global2, degree of urbanisation (L1)') + theme_pub() +
    ggplot2::theme(legend.position = 'inside', legend.position.inside = c(.02, .98), legend.justification = c(0, 1),
      legend.key.size = grid::unit(2, 'mm'))

  # Mean 2019-2023 residents and person-days per native cell (Global2).
  yrs_pd <- 2019:2023
  Hm <- read_metric_matrix(nc, 'HWF_EHF', yrs_pd, M$cells$cell, terra::ncell(M$template))
  pd <- numeric(nrow(M$cells)); pop <- numeric(nrow(M$cells))
  for (j in seq_along(yrs_pd)) {
    x <- pop_year(G2, yrs_pd[j])[, .(population = sum(population)), by = cell]
    i <- match(x$cell, M$cells$cell); if (anyNA(i)) stop('Population cells outside the heat domain')
    pd[i] <- pd[i] + x$population * Hm[i, j]; pop[i] <- pop[i] + x$population
  }
  pd <- pd / length(yrs_pd); pop <- pop / length(yrs_pd)
  lv <- ifelse(is.finite(pd) & pd >= 1, log10(pd), NA_real_)
  top <- max(2L, as.integer(ceiling(stats::quantile(lv, .995, na.rm = TRUE))))
  short_num <- function(x) { k <- round(x); c('1', '10', '100', '1k', '10k', '100k', '1M', '10M', '100M', '1B', '10B')[pmin(pmax(k, 0), 10) + 1] }
  record_limits('Fig4 log10 person-days', lv, list(limits = c(0, top)))
  p4d <- map_panel(M, B, grid_df(M, lv), ggplot2::scale_fill_stepsn(
      colours = grDevices::colorRampPalette(PAL$exposure)(top), values = (seq_len(top) - .5) / top,
      limits = c(0, top), breaks = 0:top, oob = scales::squish, na.value = NA, labels = short_num,
      name = 'Person-days per year per 0.1° cell', guide = bin_guide(45)),
    title = 'Residential heatwave exposure', subtitle = 'Mean 2019–2023, Global2')

  # Population-weighted distribution of HWF trends.
  ecdf <- rbindlist(lapply(c('full', 'recent'), function(pdx) {
    z <- read_grid_trends('HWF_EHF', pdx)[tested == TRUE]
    d <- data.table(cell = M$cells$cell, P = pop)[z, on = 'cell', nomatch = 0L][P > 0]
    setorder(d, ols_decade)
    d[, `:=`(cum = 100 * cumsum(P) / sum(P), period = pdx, plab = factor(PERIOD_LABEL[pdx], levels = PERIOD_LABEL))]
    d[, .(period, plab, cell, ols_decade, P, cum, category)]
  }))
  ecdf_stats <- ecdf[, .(residents_tested = sum(P), share_sig_increase = 100 * sum(P[category == 1L]) / sum(P),
    share_sig_decrease = 100 * sum(P[category == -1L]) / sum(P), median_trend = ols_decade[which(cum >= 50)[1]]), by = .(period, plab)]
  ecdf_stats[, share_of_residents_tested := 100 * residents_tested / sum(pop)]
  fwrite(ecdf_stats, file.path(FIG_OUT, 'Table_population_by_HWF_trend.csv'))
  xr <- ecdf[, .(lo = ols_decade[which(cum >= .5)[1]], hi = ols_decade[which(cum >= 99.5)[1]]), by = period]
  lab4e <- ecdf_stats[, sprintf('%s: %s of residents in cells with significant increases; median %s days/decade',
    as.character(plab), pct(share_sig_increase), fmt_signed(median_trend, 1))]
  p4e <- ggplot2::ggplot(ecdf, ggplot2::aes(ols_decade, cum, colour = plab)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = '#9e9e9e', linetype = '22') +
    ggplot2::geom_step(linewidth = .45) +
    ggplot2::scale_colour_manual(values = PAL$period, name = NULL) +
    ggplot2::coord_cartesian(xlim = c(min(xr$lo), max(xr$hi))) +
    ggplot2::scale_y_continuous(breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
    ggplot2::labs(x = 'HWF trend in cell of residence (days per decade)', y = 'Residents (cumulative %)',
      subtitle = paste(lab4e, collapse = '\n')) +
    theme_pub() + ggplot2::theme(legend.position = 'inside', legend.position.inside = c(.98, .04),
      legend.justification = c(1, 0), legend.key.size = grid::unit(2, 'mm'))
  row1 <- 44; row2 <- min(P$max_main - row1, (P$double * .54 - 3) * asp + 16)
  fig4 <- ((p4a | p4b | p4c) / (p4d | p4e)) + patchwork::plot_layout(heights = c(row1, row2)) + fig_tags()
  export_fig(fig4, 'Fig4_population_exposure', row1 + row2)

  # ------------------------------------------------------------ Figure 5: exposure drivers
  dec <- fread(dec_path)
  dec[, support_screen := tolower(as.character(support_screen)) %in% c('true', '1')]
  set_lab <- c(primary = 'Global1', short_windows = 'Global1, shorter', shifted_windows = 'Global1, shifted',
    release_Global1 = 'Global1', release_Global2 = 'Global2', recent_Global2 = 'Global2')
  if (!all(names(set_lab) %in% dec$set)) stop('Decomposition table is from an older script 28; re-run 06_exposure_decomposition.R')
  dec[, setlab := sprintf('%s: %s vs %s', set_lab[set], window0, window1)]
  analyses <- c('Primary', 'Window sensitivity', 'Release comparison', 'Recent period')
  dec[, analysis := factor(analysis, levels = analyses)]
  comps <- c('Hazard', 'Population', 'Interaction')
  to_long <- function(d) {
    l <- melt(d[, .(setlab, group_name, code = suppressWarnings(as.integer(group_id)),
      Hazard = hazard / 1e9, Population = population / 1e9, Interaction = interaction / 1e9)],
      id.vars = c('setlab', 'group_name', 'code'), variable.name = 'component', value.name = 'value')
    l[, component := factor(component, levels = comps)]
    l
  }
  net_lab <- function(d, ycol) {
    pos <- d[, .(right = sum(pmax(c(hazard, population, interaction), 0)) / 1e9), by = ycol]
    merge(d[, c(ycol, 'dE', 'pct_change'), with = FALSE], pos, by = ycol)
  }
  dA <- dec[group_type == 'Africa'][order(match(set, names(set_lab)))]
  dA[, setlab := factor(setlab, levels = rev(unique(setlab)))]
  dA[, rowid := factor(set, levels = rev(names(set_lab)))]
  lA <- to_long(dA[, .(setlab = rowid, group_name, group_id, hazard, population, interaction)])
  lA <- merge(lA, dA[, .(setlab = rowid, analysis)], by = 'setlab')
  nA <- merge(net_lab(dA[, .(setlab = rowid, hazard, population, interaction, dE, pct_change)], 'setlab'),
    dA[, .(setlab = rowid, analysis)], by = 'setlab')
  row_labels <- stats::setNames(as.character(dA$setlab), as.character(dA$rowid))
  bars <- function(l, n, ycol) ggplot2::ggplot(l, ggplot2::aes(value, .data[[ycol]], fill = component)) +
    # reverse = TRUE stacks Hazard next to zero, then Population, then Interaction (legend order).
    ggplot2::geom_col(width = .62, position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .25, colour = '#4d4d4d') +
    ggplot2::geom_point(data = n, ggplot2::aes(dE / 1e9, .data[[ycol]]), inherit.aes = FALSE, shape = 18, size = 1.5) +
    ggplot2::geom_text(data = n, ggplot2::aes(right, .data[[ycol]], label = paste0(fmt_signed(pct_change, 0), '%')),
      inherit.aes = FALSE, hjust = -.2, size = P$small / ggplot2::.pt, family = FAMILY, colour = '#333333') +
    ggplot2::scale_fill_manual(values = PAL$decomp, name = NULL) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(.04, .14))) +
    theme_pub() + ggplot2::theme(legend.position = 'top', legend.key.size = grid::unit(2, 'mm'))
  xlab5 <- 'Change in exposure from window-mean population and HWF (billion person-days per year)'
  p5a <- bars(lA, nA, 'setlab') +
    ggplot2::facet_grid(analysis ~ ., scales = 'free_y', space = 'free_y') +
    ggplot2::scale_y_discrete(labels = function(b) row_labels[b]) +
    ggplot2::labs(x = NULL, y = NULL, title = 'Covered Africa') +
    ggplot2::theme(strip.text.y = ggplot2::element_text(angle = 0))
  dZ <- dec[set == 'primary' & group_type == 'climate_1961_1990' & support_screen == TRUE]
  dZ[, code := as.integer(group_id)]
  dZ <- merge(dZ, zones[, .(code, class, group, idx)], by = 'code')
  dZ[, zlab := stats::reorder(class, -idx)]
  lZ <- to_long(dZ)
  lZ <- merge(lZ, dZ[, .(code, zlab, group)], by = 'code')
  nZ <- merge(net_lab(dZ, 'code'), dZ[, .(code, zlab, group)], by = 'code')
  p5b <- bars(lZ, nZ, 'zlab') + ggplot2::facet_grid(group ~ ., scales = 'free_y', space = 'free_y') +
    ggplot2::labs(x = xlab5, y = NULL,
      title = paste0('Climatic zones, primary decomposition (', dA[set == 'primary', window0], ' vs ', dA[set == 'primary', window1], ')')) +
    ggplot2::theme(legend.position = 'none', strip.text.y = ggplot2::element_text(angle = 0))
  h5a <- nrow(dA) * 5 + 28; h5b <- nrow(dZ) * 4.6 + 20
  export_fig((p5a / p5b) + patchwork::plot_layout(heights = c(h5a, h5b)) + fig_tags(),
    'Fig5_exposure_drivers', min(P$max_main, h5a + h5b))

  # ------------------------------------------------------------ Figure S4: Koppen classes
  present <- sort(unique(stats::na.omit(M$cells$kg_1961_1990)))
  dk <- grid_df(M, as.numeric(M$cells$kg_1961_1990))
  dk$value <- factor(kgl$class[match(dk$value, kgl$code)], levels = kgl$class[kgl$code %in% present])
  s4a <- map_panel(M, B, dk, ggplot2::scale_fill_manual(values = KG_COLOURS, na.translate = FALSE, na.value = NA,
      name = 'Köppen–Geiger, 1961–1990', guide = ggplot2::guide_legend(nrow = 3)),
    title = 'Baseline climatic zones')
  ct <- M$cells[!is.na(kg_1961_1990) & !is.na(kg_1991_2020), .(km2 = sum(Africa_km2)), by = .(from = kg_1961_1990, to = kg_1991_2020)]
  ct[, row_pct := 100 * km2 / sum(km2), by = from]
  lev <- kgl[code %in% unique(c(ct$from, ct$to))][order(code), class]
  ct[, `:=`(from_l = factor(kgl$class[match(from, kgl$code)], levels = rev(lev)), to_l = factor(kgl$class[match(to, kgl$code)], levels = lev))]
  s4b <- ggplot2::ggplot(ct, ggplot2::aes(to_l, from_l, fill = row_pct)) +
    ggplot2::geom_tile(colour = 'white', linewidth = .2) +
    ggplot2::geom_text(ggplot2::aes(label = ifelse(row_pct >= 1, fmt(row_pct, 0), ''), colour = row_pct > 60),
      size = (P$small - .5) / ggplot2::.pt, family = FAMILY, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = 'white', `FALSE` = '#1a1a1a'), guide = 'none') +
    fill_seq(list(limits = c(0, 100), breaks = seq(0, 100, 20), step = 20), '% of 1961–1990 class area', PAL$pop, len = 35) +
    ggplot2::labs(x = 'Class in 1991–2020 map', y = 'Class in 1961–1990 map',
      title = 'Area by class in the two climatological maps') + theme_pub() +
    ggplot2::theme(legend.position = 'bottom', legend.title.position = 'top', axis.line = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = .5, hjust = 1))
  export_fig((s4a | s4b) + patchwork::plot_layout(widths = c(1, 1)) + fig_tags(), 'FigS4_Koppen_classes',
    min(P$max_supp, (P$double / 2 - 3) * asp + 40), kind = 'supp')

  # ------------------------------------------------------------ Figure S5: zone trends for HWM and HWA
  zs <- zone_trends(c('HWM_EHF', 'HWA_EHF'))
  fwrite(zs, file.path(FIG_OUT, 'Table_zone_trends_FigS5.csv'))
  export_fig(forest(zs) + ggplot2::labs(subtitle = 'Zone means include only cells with an event in each year; interpret with Supplementary Fig. S3'),
    'FigS5_zone_trends_HWM_HWA', min(P$max_supp, hB + 8), width = P$double * .75, kind = 'supp')

  # ------------------------------------------------------------ Figure S6: release overlap
  ov <- ex[year >= 2015 & year <= 2020]
  ov_l <- melt(ov[, .(year, release, `Heatwave days per resident` = population_weighted_HWF,
    `Covered population (millions)` = population_assigned / 1e6)], id.vars = c('year', 'release'))
  s6 <- ggplot2::ggplot(ov_l, ggplot2::aes(year, value, colour = release)) +
    ggplot2::geom_line(ggplot2::aes(group = year), colour = '#BDBDBD', linewidth = .4) +
    ggplot2::geom_point(size = 1) +
    ggplot2::facet_wrap(~variable, scales = 'free_y', nrow = 1) +
    ggplot2::scale_colour_manual(values = PAL$release, name = NULL) +
    ggplot2::labs(x = NULL, y = NULL) + theme_pub() + ggplot2::theme(legend.position = 'top')
  export_fig(s6, 'FigS6_population_release_overlap', 60, kind = 'supp')

  write_limits_audit('29')

  # ------------------------------------------------------------ draft legends and notes
  pa <- dec[set == 'primary' & group_type == 'Africa']
  legend_lines <- c(
    paste0('# Draft figure legends (script 29, ', P$label, ')'), '',
    '## Figure 3 | Heatwave change across climatic zones.',
    paste0('a, Annual HWF anomalies relative to ', min(ANOM_BASE), '-', max(ANOM_BASE), ' for the ', zone_rows, ' fixed 1961-1990 Koppen-Geiger classes passing ',
      'the stage-19 support screen (area-weighted zone means). b, OLS trends with 95% HAC (lag 3) intervals for HWF, HWN and HWD over ',
      TREND_START, '-2023 and 1991-2023; filled symbols, Benjamini-Hochberg q < 0.05 within each index, period and climatic map. ',
      'Rankings and overlapping intervals do not establish differences between zones.'), '',
    '## Figure 4 | Residential heatwave exposure in the supported African domain.',
    paste0('a, Population-weighted heatwave days per resident for WorldPop Global1 (2000-2020) and Global2 (2015-2023), analysed ',
      'separately (shading: overlap years); dashed, area-weighted mean HWF. b, Person-days. c, Heatwave days per resident by degree ',
      'of urbanisation (Global2, matching-year L1 classes; class membership changes between years). d, Mean annual person-days ',
      'per native 0.1-degree cell, 2019-2023. e, Cumulative share of residents (2019-2023 mean) by the HWF trend in their cell. ',
      paste(lab4e, collapse = '; '), '. Exposure is residential and annual; it is not a count of health outcomes.'), '',
    '## Figure 5 | Drivers of the change in exposure.',
    paste0('Exposure in each window is computed from window-mean population and window-mean HWF at native cells ',
      '(E = sum of P-bar x H-bar, person-days per year); this differs from the mean of annual person-days by the within-window ',
      'covariance of population and HWF. The change in E between ', pa$window0, ' and ', pa$window1, ' (Global1, primary) is split ',
      'into hazard (population held at the first window), population (HWF held at the first window) and interaction terms; diamonds, ',
      'net change; labels, % change. Covered Africa: hazard ', fmt(pa$hazard / 1e9, 1), ', population ', fmt(pa$population / 1e9, 1),
      ', interaction ', fmt(pa$interaction / 1e9, 1), ' billion person-days per year (net ', fmt_signed(pa$pct_change, 0), '%). ',
      'a, rows grouped by analysis: window sensitivity (Global1, alternative windows); release comparison (Global1 and Global2 ',
      'over identical windows 2015-2017 vs 2018-2020, so differences reflect the population release only); recent period ',
      '(Global2, 2015-2017 vs 2021-2023, a separate analysis). b, primary decomposition by climatic zone. The hazard term is the ',
      'change in heatwave days at fixed population, not an attribution to anthropogenic climate change.'), '',
    '## Supplementary Fig. S4 | Koppen-Geiger classes (a) and cross-tabulation of class area between the 1961-1990 and 1991-2020 maps (b); differences between the two climatological maps are not observed annual transitions.',
    '## Supplementary Fig. S5 | Zone trends in HWM and HWA (as Fig. 3b); zone means vary in which cells have events.',
    '## Supplementary Fig. S6 | Global1 and Global2 values in overlapping years 2015-2020 (release sensitivity).')
  writeLines(legend_lines, file.path(FIG_OUT, 'Figure_legends_draft_29.md'))
  writeLines(c(
    paste('Journal profile:', P$label, '| width', P$double, 'mm | text', P$small, '-', P$base, 'pt | font', FAMILY),
    'Zone trends, q-values and zone series are read from stage 19; no zone trend is refitted.',
    'Urbanisation labels: documented product legend supplied by the user (Urbanisation_legend_used.csv); every observed code is validated against it. Unclassified (NA) residents: Urbanisation_unclassified_population.csv.',
    'Fig. 5: E is computed from window-mean population and HWF, not mean annual person-days. Release comparison uses identical windows; Global2 2015-2017 vs 2021-2023 is a separate recent-period analysis.',
    paste('TIFF:', P$dpi, 'dpi, LZW compression; vector PDF also written.'),
    'Fig. 4d/e use mean 2019-2023 Global2 residents per native cell; e uses tested cells only (Table_population_by_HWF_trend.csv gives the tested share).',
    'Fig. 5 reads exposure_decomposition/Table_exposure_decomposition.csv from script 28.',
    'Global1 and Global2 are never joined into one series.'), file.path(FIG_OUT, 'FIGURE_METHODS_29.txt'))
  writeLines(capture.output(sessionInfo()), file.path(FIG_OUT, 'sessionInfo_29.txt'))
  message('29 complete: ', FIG_OUT)
})
