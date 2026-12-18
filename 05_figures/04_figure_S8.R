# 04_figure_S8.R
# Supplementary Fig. S8: independent validation of ERA5-Land EHF heatwaves against GHCN-Daily stations.
#   a  Stations used, coloured by agreement of 1971-2023 HWF trends (station against ERA5-Land cell)
#   b  ERA5-Land against station HWF trend, 1971-2023 and 1991-2023 (1:1 line)
#   c  Matched-year coverage: years with annual HWF in both sources, per station (1971-2023)
#   d  Day-level agreement (kappa) and correlation of annual HWF across stations
# Inputs: Analysis_Africa_v3/validation_ghcn/{station_summary,station_annual}.csv from 04_station_evaluation_ghcn.py
# Optional: Sys.setenv(VALIDATION_DIR = '.../validation_ghcn_relaxed', FIG_S8_NAME = 'FigS8_validation_GHCN_relaxed') to draw the sensitivity run.
# Run: setwd('/scratch/pma311/Heatwave_SSA/New_Figures_Code/')
#      Sys.setenv(EHF_RUN = 'v3', FIG_JOURNAL = 'nature_climate_change'); source('04_figure_S8.R')
# Output: manuscript_figures/<journal>/FigS8_validation_GHCN.{pdf,tiff}, _preview.png, _notes.txt, Table_S14_validation_stations.csv
local({
  cand <- c(Sys.getenv('FIG_SCRIPTS', ''), getwd(),
    file.path(Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA'), 'New_Figures_Code'))
  cand <- file.path(cand[nzchar(cand)], '02_figure_theme.R'); hit <- cand[file.exists(cand)]
  if (!length(hit)) stop('Cannot find 02_figure_theme.R; set FIG_SCRIPTS to its folder.')
  source(hit[1], local = TRUE)
  vd <- Sys.getenv('VALIDATION_DIR', file.path(ANALYSIS, 'validation_ghcn'))
  fig_name <- Sys.getenv('FIG_S8_NAME', 'FigS8_validation_GHCN')
  f1 <- file.path(vd, 'station_summary.csv')
  if (!file.exists(f1)) stop('Missing ', f1, ': run 04_station_evaluation_ghcn.py fetch, then run.')
  S <- fread(f1)[status == 'ok']
  if (!nrow(S)) stop('No station passed the selection; see VALIDATION_SUMMARY.txt')

  # ------------------------------------------------------------ a. map of stations
  S[, agree := fifelse(!is.finite(HWF_full_station) | !is.finite(HWF_full_era), 'Record too short for trend',
                fifelse(sign(HWF_full_station) != sign(HWF_full_era), 'Opposite sign',
                fifelse(HWF_full_station > 0 & HWF_full_station_p < .05, 'Same sign; station increase significant', 'Same sign')))]
  lev <- c('Same sign; station increase significant', 'Same sign', 'Opposite sign', 'Record too short for trend')
  S[, agree := factor(agree, levels = lev)]
  cols <- c('#B2182B', '#EF8A62', '#2166AC', '#BDBDBD')
  M <- make_mapper(20000); Bo <- load_borders()
  pts <- sf::st_transform(sf::st_as_sf(S, coords = c('lon', 'lat'), crs = 4326), MAP_CRS)
  pa <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = Bo, fill = '#F4F2EE', colour = '#9a9a9a', linewidth = .12) +
    ggplot2::geom_sf(data = pts[order(pts$agree, decreasing = TRUE), ], ggplot2::aes(fill = agree),
      shape = 21, size = 1.3, stroke = .15, colour = 'white', show.legend = TRUE) +
    ggplot2::scale_fill_manual(values = stats::setNames(cols, lev), drop = FALSE, name = NULL) +
    ggplot2::coord_sf(crs = sf::st_crs(MAP_CRS), datum = NA, xlim = M$xlim, ylim = M$ylim, expand = FALSE) +
    ggplot2::labs(title = sprintf('GHCN-Daily stations (n = %d)', nrow(S)), subtitle = 'HWF trend 1971–2023, station against ERA5-Land cell') +
    theme_map() + ggplot2::theme(legend.position = 'bottom') +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2, override.aes = list(size = 2)))

  # ------------------------------------------------------------ b. trend scatter
  T2 <- rbind(S[is.finite(HWF_full_station) & is.finite(HWF_full_era), .(period = PERIOD_LABEL[['full']], st = HWF_full_station, er = HWF_full_era)],
              S[is.finite(HWF_recent_station) & is.finite(HWF_recent_era), .(period = PERIOD_LABEL[['recent']], st = HWF_recent_station, er = HWF_recent_era)])
  lab <- T2[, .(txt = sprintf('%s: n = %d, r = %.2f, same sign %.0f%%', period[1], .N, if (.N > 2) stats::cor(st, er) else NA_real_,
    100 * mean(sign(st) == sign(er)))), by = period]
  rng <- range(c(T2$st, T2$er, 0), na.rm = TRUE)
  pb <- ggplot2::ggplot(T2, ggplot2::aes(st, er, colour = period)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linewidth = .3, colour = '#7a7a7a', linetype = 2) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .2, colour = '#bdbdbd') + ggplot2::geom_vline(xintercept = 0, linewidth = .2, colour = '#bdbdbd') +
    ggplot2::geom_point(size = .9, alpha = .8) +
    ggplot2::scale_colour_manual(values = PAL$period, name = NULL) +
    ggplot2::coord_equal(xlim = rng, ylim = rng) +
    ggplot2::labs(x = 'Station HWF trend (days per decade)', y = 'ERA5-Land HWF trend (days per decade)',
      subtitle = paste(lab$txt, collapse = '\n')) +
    theme_pub() + ggplot2::theme(legend.position = 'top')

  # ------------------------------------------------------------ c. matched-year coverage
  # Years in which a station has annual HWF in both sources (>= 80% of days known in both), 1971-2023.
  f2 <- file.path(vd, 'station_annual.csv')
  Aan <- fread(f2)[id %in% S$id & year >= 1971 & year <= 2023]
  Aan[, matched := is.finite(HWF_station) & is.finite(HWF_era)]
  ord <- S[order(lat), id]
  lab_y <- S[, .(id, lab = sprintf('%s (%.1f°)', tools::toTitleCase(tolower(trimws(name))), lat))]
  Aan <- merge(Aan, lab_y, by = 'id')
  Aan[, lab := factor(lab, levels = lab_y[match(ord, id), lab])]
  ny <- Aan[, .(n = sum(matched)), by = lab]
  pc <- ggplot2::ggplot(Aan[matched == TRUE], ggplot2::aes(year, lab)) +
    ggplot2::geom_tile(fill = '#2E4A62', height = .8, width = 1) +
    ggplot2::geom_text(data = ny, ggplot2::aes(x = 2025.5, y = lab, label = n), hjust = 0, size = 1.9, colour = '#555555', inherit.aes = FALSE) +
    ggplot2::scale_x_continuous(limits = c(1970.5, 2029), breaks = seq(1975, 2020, 15), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL, subtitle = 'Years with HWF in both sources (count at right)') +
    theme_pub() + ggplot2::theme(axis.text.y = ggplot2::element_text(size = P$base - 2.5), axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_line(colour = '#eeeeee', linewidth = .2))

  # ------------------------------------------------------------ d. agreement distributions
  D <- rbind(S[is.finite(kappa), .(measure = 'Daily heatwave agreement (kappa)', value = kappa)],
             S[is.finite(HWF_r), .(measure = 'Annual HWF correlation (r)', value = HWF_r)],
             S[is.finite(POD), .(measure = 'Probability of detection', value = POD)])
  D[, measure := factor(measure, levels = c('Probability of detection', 'Daily heatwave agreement (kappa)', 'Annual HWF correlation (r)'))]
  med <- D[, .(m = stats::median(value)), by = measure]
  pd <- ggplot2::ggplot(D, ggplot2::aes(value, measure)) +
    ggplot2::geom_boxplot(width = .45, outlier.shape = NA, linewidth = .3, fill = '#F4F2EE') +
    ggplot2::geom_jitter(height = .12, width = 0, size = .5, alpha = .5, colour = '#2E4A62') +
    ggplot2::geom_text(data = med, ggplot2::aes(x = 1.02, y = measure, label = sprintf('median %.2f', m)), hjust = 0, size = 2.3, inherit.aes = FALSE) +
    ggplot2::scale_x_continuous(limits = c(min(0, D$value), 1.25), breaks = seq(0, 1, .25)) +
    ggplot2::labs(x = NULL, y = NULL, subtitle = 'Per station, days and years known in both sources, 1971–2023') +
    theme_pub()

  top <- (pa | (pb / pc)) + patchwork::plot_layout(widths = c(1.15, 1))
  fig <- (top / pd) + patchwork::plot_layout(heights = c(2.2, .65)) + fig_tags()
  export_fig(fig, fig_name, min(P$max_supp, 175 + max(0, nrow(S) - 25) * 1.2), kind = 'supp')

  # station table for the Supplementary Information (Table S14)
  keep <- c('id', 'name', 'lat', 'lon', 'elev', 'zone_1961_1990', 'dist_km', 'baseline_completeness', 'days_interpolated',
            'days_compared', 'POD', 'FAR', 'kappa', 'HWF_years', 'HWF_r', 'HWF_full_station', 'HWF_full_station_se', 'HWF_full_era',
            'HWF_full_era_se', 'HWF_recent_station', 'HWF_recent_era', 'tmean_r', 'tmean_bias_era_minus_station',
            'step_1964_67_station', 'step_1964_67_era')
  fwrite(S[, intersect(keep, names(S)), with = FALSE], file.path(FIG_OUT, if (fig_name == 'FigS8_validation_GHCN') 'Table_S14_validation_stations.csv' else paste0('Table_', fig_name, '.csv')))
  # numbers for the figure legend and Table S14, so they can be checked without opening the figure
  med <- function(x) stats::median(x, na.rm = TRUE)
  pc  <- function(x) 100 * mean(x, na.rm = TRUE)
  F <- S[is.finite(HWF_full_station) & is.finite(HWF_full_era)]
  R <- S[is.finite(HWF_recent_station) & is.finite(HWF_recent_era)]
  notes <- c(
    sprintf('Fig. S8 notes (%s), %s', fig_name, format(Sys.time(), '%Y-%m-%d %H:%M')),
    sprintf('Validation folder: %s', vd),
    sprintf('Stations used: %d (countries: %s)', nrow(S), if ('country' %in% names(S)) paste(sort(unique(S$country)), collapse = ', ') else 'not recorded'),
    sprintf('Median POD %.2f; FAR %.2f; kappa %.2f', med(S$POD), med(S$FAR), med(S$kappa)),
    sprintf('Annual HWF correlation: median %.2f (stations with r: %d)', med(S$HWF_r), sum(is.finite(S$HWF_r))),
    sprintf('1971-2023 trends: %d stations; same sign %.0f%%; station positive %.0f%%', nrow(F),
            pc(sign(F$HWF_full_station) == sign(F$HWF_full_era)), pc(F$HWF_full_station > 0)),
    sprintf('  median trend station %+.2f, ERA5-Land %+.2f days per decade', med(F$HWF_full_station), med(F$HWF_full_era)),
    sprintf('1991-2023 trends: %d stations; same sign %.0f%%; median station %+.2f, ERA5-Land %+.2f', nrow(R),
            pc(sign(R$HWF_recent_station) == sign(R$HWF_recent_era)), med(R$HWF_recent_station), med(R$HWF_recent_era)),
    sprintf('Largest distance from a station to its matched cell: %.1f km', max(S$dist_km, na.rm = TRUE)),
    '', 'Files written:',
    paste0('  ', file.path(FIG_OUT, paste0(fig_name, c('.pdf', '.tiff', '_preview.png')))))
  writeLines(notes, file.path(FIG_OUT, paste0(fig_name, '_notes.txt')))
  message(paste(notes, collapse = '\n'))
  message('Fig. S8 and Table S14 written to ', FIG_OUT)
})
