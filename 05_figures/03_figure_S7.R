# 03_figure_S7.R
# Supplementary Fig. S7: the 1964-1967 temperature inhomogeneity in ERA5-Land, drawn as one
# publication figure from data (vector PDF + TIFF + preview, journal profile from 02_figure_theme.R).
#   a  Daily mean temperature against the 1960-1990 90th percentile at three cells, 1963-1968
#   b  Annual anomalies of daily mean temperature and diurnal range along three rows (20-40 E)
#   c  Detrended robust z-score of annual mean temperature in 1966 (temperature screen)
#   d  HWF and HWD change, 2014-2023 minus 1961-1970 and minus 1971-1980 (v2, 1960-1990 baseline)
# Inputs (written by the updated scripts 32 and 34):
#   Analysis_Africa_corrected_v2/manuscript_checks/early_period/A_daily_tmean_T90.csv
#   Analysis_Africa_corrected_v2/manuscript_checks/early_period/B_annual_anomalies_rows.csv
#   Analysis_Africa_corrected_v2/manuscript_checks/early_period/E_change_maps_data.csv
#   Analysis_Africa_v3/qc_artefact_scan/z_by_cell_1964_1967.csv
# Run (v3 settings, after 32 with EHF_RUN = 'v2' and 34 with EHF_RUN = 'v3'):
#   setwd('/scratch/pma311/Heatwave_SSA/New_Figures_Code/')
#   Sys.setenv(EHF_RUN = 'v3', FIG_JOURNAL = 'nature_climate_change')
#   source('03_figure_S7.R')
# Output: Analysis_Africa_v3/manuscript_figures/<journal>/FigS7_ERA5Land_1964_1967.{pdf,tiff}, _preview.png,
#         FigS7_notes.txt (numbers for the legend), Colour_limits_43.csv
local({
  cand <- c(Sys.getenv('FIG_SCRIPTS', ''), getwd(),
    file.path(Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA'), 'New_Figures_Code'))
  cand <- file.path(cand[nzchar(cand)], '02_figure_theme.R'); hit <- cand[file.exists(cand)]
  if (!length(hit)) stop('Cannot find 02_figure_theme.R; set FIG_SCRIPTS to its folder.')
  source(hit[1], local = TRUE)
  if (EHF_RUN != 'v3') stop("Run 43 with Sys.setenv(EHF_RUN = 'v3'); it reads the v2 diagnostics by path.")

  ep <- file.path(ROOT, 'Analysis_Africa_corrected_v2', 'manuscript_checks', 'early_period')
  need_file <- function(p, how) { if (!file.exists(p)) stop('Missing ', p, '\n  ', how); p }
  fa <- need_file(file.path(ep, 'A_daily_tmean_T90.csv'), "Rerun the updated 32 with Sys.setenv(EHF_RUN = 'v2').")
  fb <- need_file(file.path(ep, 'B_annual_anomalies_rows.csv'), "Rerun 32 with Sys.setenv(EHF_RUN = 'v2').")
  fd <- need_file(file.path(ep, 'E_change_maps_data.csv'), "Rerun the updated 32 with Sys.setenv(EHF_RUN = 'v2').")
  fc <- need_file(file.path(ANALYSIS, 'qc_artefact_scan', 'z_by_cell_1964_1967.csv'), "Rerun the updated 34 with Sys.setenv(EHF_RUN = 'v3').")
  notes <- c(paste('Supplementary Fig. S7 notes', format(Sys.time())), '')

  # ------------------------------------------------------------ a. daily Tmean vs T90
  A <- fread(fa); A[, date := as.Date(date)]
  A[, cell := factor(cell, levels = unique(cell))]
  share <- A[, .(pct = 100 * mean(tmean > t90, na.rm = TRUE)), by = .(cell, year = as.integer(format(date, '%Y')))]
  notes <- c(notes, 'a. Share of days with Tmean above T90 (expected about 10%):',
    share[, sprintf('  %s %d: %.0f%%', cell, year, pct)], '')
  pa <- ggplot2::ggplot(A, ggplot2::aes(date)) +
    ggplot2::annotate('rect', xmin = as.Date('1964-01-01'), xmax = as.Date('1967-12-31'), ymin = -Inf, ymax = Inf, fill = '#F2E3E3') +
    ggplot2::geom_line(ggplot2::aes(y = tmean), linewidth = .15, colour = '#2E4A62') +
    ggplot2::geom_line(ggplot2::aes(y = t90), linewidth = .3, colour = '#B2182B') +
    ggplot2::facet_wrap(~cell, ncol = 1, scales = 'free_y') +
    ggplot2::scale_x_date(date_breaks = '1 year', date_labels = '%Y', expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = 'Daily mean temperature (°C)',
      subtitle = 'Blue, ERA5-Land daily mean; red, 1960–1990 90th percentile; shaded, 1964–1967') +
    theme_pub() + ggplot2::theme(strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(hjust = 0))

  # ------------------------------------------------------------ b. annual anomalies along rows
  Bd <- fread(fb)
  Bd[, row := factor(row, levels = unique(row)[order(as.numeric(sub(' N$', '', unique(row))))])]   # legend in latitude order
  Bd[, variable := factor(variable, levels = c('tmean', 'dtr'), labels = c('Daily mean temperature', 'Diurnal range (Tmax − Tmin)'))]
  notes <- c(notes, 'b. Mean anomaly 1964-1967 (sd of other years), by row:',
    Bd[, .(a = mean(anomaly[year %in% 1964:1967]), s = stats::sd(anomaly[!year %in% 1964:1967])), by = .(variable, row)][
      , sprintf('  %s, %s: %+.2f °C (%.2f)', variable, row, a, s)], '')
  pb <- ggplot2::ggplot(Bd, ggplot2::aes(year, anomaly, colour = row)) +
    ggplot2::annotate('rect', xmin = 1963.5, xmax = 1967.5, ymin = -Inf, ymax = Inf, fill = '#F2E3E3') +
    ggplot2::geom_hline(yintercept = 0, linewidth = .25, colour = '#9e9e9e') +
    ggplot2::geom_line(linewidth = .35) + ggplot2::geom_point(size = .5) +
    ggplot2::facet_wrap(~variable, ncol = 1, scales = 'free_y') +
    ggplot2::scale_colour_manual(values = c('#2E4A62', '#D1603D', '#5E8C4A'), name = 'Row, 20–40° E') +
    ggplot2::labs(x = NULL, y = 'Anomaly from 1961–1990 mean (°C)') +
    theme_pub() + ggplot2::theme(legend.position = 'top', strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(hjust = 0))

  # ------------------------------------------------------------ c. temperature screen, 1966
  M <- make_mapper(20000); Bo <- load_borders()
  Z <- fread(fc)[year == 1966]
  pct <- Z$flagged_area_pct[1]
  zb <- sym_bins(Z$z_tmean, 'S7c robust z Tmean 1966', k = 4)
  pc <- map_panel(M, Bo, grid_df(M, Z$z_tmean, Z$cell), fill_div(zb, 'Robust z', len = 34),
    title = 'Annual mean temperature, 1966', subtitle = sprintf('Detrended robust z; |z| > 4 over %.1f%% of the domain', pct))
  notes <- c(notes, sprintf('c. 1966: %.1f%% of the domain flagged (|z| > 4 for Tmean or DTR).', pct), '')

  # ------------------------------------------------------------ d. change maps against two reference decades
  E <- fread(fd)
  dpanels <- list()
  for (nm in c('HWF', 'HWD')) {
    cols <- grep(paste0('^', nm, '_vs_'), names(E), value = TRUE)
    bins <- sym_bins(unlist(E[, ..cols]), paste('S7d', nm, 'change'))    # one scale per index, shared by both decades
    for (cl in cols) {
      ref <- sub('^.*_vs_(\\d{4})_(\\d{4})$', '\\1–\\2', cl)
      dpanels[[cl]] <- map_panel(M, Bo, grid_df(M, E[[cl]], E$cell), fill_div(bins, paste(nm, 'change (days)'), len = 34),
        title = paste(nm, 'change'), subtitle = paste('2014–2023 minus', ref))
      v <- E[[cl]]
      notes <- c(notes, sprintf('d. %s: %.1f%% of cells lower in 2014-2023 than in %s.', cl, 100 * mean(v < 0, na.rm = TRUE), ref))
    }
  }
  pair <- function(a, b) patchwork::wrap_plots(a, b, ncol = 2, guides = 'collect') & ggplot2::theme(legend.position = 'bottom')
  pd <- patchwork::wrap_elements(full = patchwork::wrap_plots(
    pair(dpanels[[1]], dpanels[[2]]), pair(dpanels[[3]], dpanels[[4]]), ncol = 2)) +
    theme_pub()   # the wrapped panel takes its tag style from this theme, matching a-c

  # ------------------------------------------------------------ assemble
  mid <- (pb | pc) + patchwork::plot_layout(widths = c(1, 1))
  fig <- (pa / mid / pd) + patchwork::plot_layout(heights = c(1, 1.15, .95)) + fig_tags()   # tags a-d, one per part
  h <- min(P$max_supp, 222)
  export_fig(fig, 'FigS7_ERA5Land_1964_1967', h, kind = 'supp')
  write_limits_audit('43')
  writeLines(c(notes, '', 'Panel d uses the v2 outputs (1960-1990 thresholds); a-b use the raw ERA5-Land temperatures; c uses the v3 temperature screen.'),
    file.path(FIG_OUT, 'FigS7_notes.txt'))
  message('Fig. S7 written to ', FIG_OUT)
})
