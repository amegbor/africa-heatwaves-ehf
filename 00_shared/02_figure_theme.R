# 02_figure_theme.R
# Shared configuration for the manuscript figure scripts 27, 28 and 29.
# Not run on its own: each script sources it with source(path, local = TRUE).
#
# Choose the journal BEFORE running a figure script, e.g.
#   Sys.setenv(FIG_JOURNAL = 'nature_climate_change')   # default
#   Sys.setenv(FIG_JOURNAL = 'pnas')
# Outputs go to <analysis folder>/manuscript_figures/<journal>/ so variants never overwrite.
# EHF_RUN = 'v3' (default: 1971-2000 baseline, trends from 1971) or 'v2' (1960-1990 baseline, from 1961).
#
# Journal profiles were set in October 2026 from published author guidance. Nature-portfolio
# and PNAS values come from their figure guides; AGU and IOP values are conservative working
# assumptions. Confirm each against the chosen journal's current instructions before submission.

for (p in c('data.table', 'ggplot2', 'patchwork', 'scales', 'sf', 'terra', 'ncdf4',
            'ragg', 'systemfonts', 'RColorBrewer', 'viridisLite'))
  if (!requireNamespace(p, quietly = TRUE)) stop('Install R package: ', p)
library(data.table)

ROOT     <- Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA')
EHF_RUN  <- Sys.getenv('EHF_RUN', 'v3')
if (!EHF_RUN %in% c('v2', 'v3')) stop("EHF_RUN must be 'v2' or 'v3'")
ANALYSIS <- Sys.getenv('EHF_ANALYSIS_DIR', file.path(ROOT, if (EHF_RUN == 'v3') 'Analysis_Africa_v3' else 'Analysis_Africa_corrected_v2'))
EHF_DIR  <- Sys.getenv('EHF_INPUT_DIR', file.path(ROOT, if (EHF_RUN == 'v3') 'EHF_v3_output' else 'EHF_corrected_v2_output'))
CAL_FILE <- if (EHF_RUN == 'v3') 'EHF_yearly_calendar.nc' else 'EHF_corrected_yearly_calendar.nc'
TREND_START <- as.integer(Sys.getenv('EHF_TREND_START', if (EHF_RUN == 'v3') '1971' else '1961'))
if (!is.finite(TREND_START) || TREND_START < 1961L || TREND_START > 1991L) stop('EHF_TREND_START must be 1961-1991; recent analysis requires 1991-2023')
BASELINE <- if (EHF_RUN == 'v3') 1971:2000 else 1960:1990     # EHF percentile baseline
ANOM_BASE <- if (EHF_RUN == 'v3') 1971:2000 else 1961:1990    # reference for plotted anomalies
EARLY_DECADE <- TREND_START:(TREND_START + 9L)
yr_lab <- function(y) paste0(min(y), '\u2013', max(y))         # en-dash label, e.g. 1971-2023
MAP_CRS  <- '+proj=laea +lat_0=0 +lon_0=20 +datum=WGS84 +units=m +no_defs'
LONLAT   <- '+proj=longlat +datum=WGS84 +no_defs'
YEARS    <- TREND_START:2023     # primary analysis period
# HWM/HWA sensitivity only: fixed-cell sets requiring values in these shares of years (Fig. S3).
FIX_MIN_FRAC <- as.numeric(strsplit(Sys.getenv('FIX_MIN_FRAC', '1,0.8'), ',', fixed = TRUE)[[1]])
stopifnot(length(FIX_MIN_FRAC) >= 1, all(FIX_MIN_FRAC > 0 & FIX_MIN_FRAC <= 1))
# Stippling on trend maps: 'nonsig' (dots = not significant, the same in every panel) or 'none'.
STIPPLE <- Sys.getenv('STIPPLE', 'nonsig')
if (!STIPPLE %in% c('nonsig', 'none')) stop("STIPPLE must be 'nonsig' or 'none'")
FIG_DPI <- as.integer(Sys.getenv('FIG_DPI', '600'))   # manuscript TIFFs: 600 dpi, LZW

# ---------------------------------------------------------------- journal profiles
# width/height in mm; text sizes in pt at final printed size.
JOURNAL_PROFILES <- list(
  nature = list(label = 'Nature portfolio (Nature Climate Change, Nature Communications, npj Climate and Atmospheric Science)',
    single = 89, double = 183, max_main = 170, max_supp = 247,
    base = 6.5, small = 5.5, tag = 8, tag_upper = FALSE, tag_paren = FALSE, dpi = 600, max_mb = 10),
  pnas = list(label = 'PNAS',
    single = 87, double = 178, max_main = 225, max_supp = 225,
    base = 7, small = 6, tag = 8, tag_upper = TRUE, tag_paren = FALSE, dpi = 600, max_mb = NA),
  agu = list(label = "AGU (Earth's Future)",
    single = 95, double = 190, max_main = 230, max_supp = 230,
    base = 7, small = 6, tag = 8, tag_upper = FALSE, tag_paren = TRUE, dpi = 600, max_mb = NA),
  iop = list(label = 'IOP (Environmental Research Letters)',
    single = 84, double = 170, max_main = 230, max_supp = 230,
    base = 7, small = 6, tag = 8, tag_upper = FALSE, tag_paren = TRUE, dpi = 600, max_mb = NA))
JOURNAL_ALIASES <- c(nature_climate_change = 'nature', nature_communications = 'nature',
  npj_climate_and_atmospheric_science = 'nature', npj = 'nature', nature = 'nature',
  pnas = 'pnas', earth_s_future = 'agu', earths_future = 'agu', agu = 'agu',
  environmental_research_letters = 'iop', erl = 'iop', iop = 'iop')
JOURNAL_KEY <- gsub('^_+|_+$', '', gsub('[^a-z]+', '_', tolower(Sys.getenv('FIG_JOURNAL', 'nature_climate_change'))))
if (!JOURNAL_KEY %in% names(JOURNAL_ALIASES))
  stop('Unknown FIG_JOURNAL "', JOURNAL_KEY, '". Use one of: ', paste(names(JOURNAL_ALIASES), collapse = ', '))
P <- JOURNAL_PROFILES[[JOURNAL_ALIASES[[JOURNAL_KEY]]]]
P$dpi <- FIG_DPI   # project requirement overrides the profile; the size audit still flags file-size limits
FIG_OUT <- file.path(ANALYSIS, 'manuscript_figures', JOURNAL_KEY)
dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)

pick_family <- function() {
  fams <- tryCatch(unique(systemfonts::system_fonts()$family), error = function(e) character())
  for (f in c('Arial', 'Helvetica', 'Liberation Sans')) if (f %in% fams) return(f)
  'sans'
}
FAMILY <- Sys.getenv('FIG_FONT', pick_family())
message('EHF run ', EHF_RUN, ' (', TREND_START, '-2023) | figures for ', P$label, ' | font: ', FAMILY, ' | output: ', FIG_OUT)

# ---------------------------------------------------------------- labels and palettes
METRICS <- data.table(
  metric   = c('HWF_EHF', 'HWN_EHF', 'HWD_EHF', 'HWM_EHF', 'HWA_EHF'),
  short    = c('HWF', 'HWN', 'HWD', 'HWM', 'HWA'),
  long     = c('Heatwave days', 'Heatwave events', 'Longest heatwave', 'Mean event magnitude', 'Peak event amplitude'),
  unit     = c('days', 'events', 'days', '°C²', '°C²'),
  complete = c(TRUE, TRUE, TRUE, FALSE, FALSE))   # FALSE: defined only in years with an event
mi <- function(m, col) METRICS[METRICS$metric == m][[col]]

PAL <- list(
  div      = rev(RColorBrewer::brewer.pal(10, 'RdBu')),
  heat     = RColorBrewer::brewer.pal(9, 'YlOrRd'),
  pop      = viridisLite::mako(9, direction = -1),
  exposure = viridisLite::rocket(9, direction = -1),
  sig      = c('Decrease' = '#2166AC', 'Not significant' = '#CFCAC2', 'Increase' = '#B2182B'),
  release  = c('Global1' = '#1F5A85', 'Global2' = '#C2652A'),
  period   = stats::setNames(c('#24476B', '#D1603D'), c(paste0(TREND_START, '\u20132023'), '1991\u20132023')),
  decomp   = c('Hazard' = '#B2182B', 'Population' = '#4D6A8A', 'Interaction' = '#E3B04B'),
  urban    = c('Rural' = '#5E8C4A', 'Urban cluster' = '#D49A2A', 'Urban centre' = '#7A3E8C'))
PERIOD_LABEL <- c(full = paste0(TREND_START, '\u20132023'), recent = '1991\u20132023')

# Conventional Koppen-Geiger colours (Beck et al. legend), used only for the classification map.
KG_COLOURS <- c(Af = '#0000FF', Am = '#0078FF', Aw = '#46AAFA', BWh = '#FF0000', BWk = '#FF9696',
  BSh = '#F5A500', BSk = '#FFDC64', Csa = '#FFFF00', Csb = '#C8C800', Csc = '#969600',
  Cwa = '#96FF96', Cwb = '#64C864', Cwc = '#329632', Cfa = '#C8FF50', Cfb = '#64FF50',
  Cfc = '#32C800', Dsa = '#FF00FF', Dsb = '#C800C8', Dsc = '#963296', Dsd = '#966496',
  Dwa = '#AAAFFF', Dwb = '#5A78DC', Dwc = '#4B50B4', Dwd = '#320087', Dfa = '#00FFFF',
  Dfb = '#37C8FF', Dfc = '#007D7D', Dfd = '#00465F', ET = '#B2B2B2', EF = '#666666')
KG_GROUP <- c(A = 'Tropical', B = 'Arid', C = 'Temperate', D = 'Cold', E = 'Polar')

fmt <- function(x, digits = 1) sub('^-', '−', formatC(x, format = 'f', digits = digits))
fmt_signed <- function(x, digits = 1) ifelse(is.finite(x) & x >= 0, paste0('+', fmt(x, digits)), fmt(x, digits))
pct <- function(x, digits = 0) paste0(fmt(x, digits), '%')

# ---------------------------------------------------------------- themes
theme_pub <- function() ggplot2::theme_classic(base_size = P$base, base_family = FAMILY) +
  ggplot2::theme(
    text = ggplot2::element_text(colour = '#1a1a1a'),
    axis.text = ggplot2::element_text(size = P$small, colour = '#333333'),
    axis.title = ggplot2::element_text(size = P$base),
    axis.line = ggplot2::element_line(linewidth = .25, colour = '#4d4d4d'),
    axis.ticks = ggplot2::element_line(linewidth = .25, colour = '#4d4d4d'),
    axis.ticks.length = grid::unit(.8, 'mm'),
    plot.title = ggplot2::element_text(size = P$base, face = 'bold', hjust = 0, margin = ggplot2::margin(b = 1)),
    plot.subtitle = ggplot2::element_text(size = P$small, colour = '#4d4d4d', hjust = 0, margin = ggplot2::margin(b = 1.5)),
    legend.title = ggplot2::element_text(size = P$small), legend.text = ggplot2::element_text(size = P$small),
    legend.key.size = grid::unit(2.5, 'mm'), legend.background = ggplot2::element_blank(),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = P$small, face = 'bold', hjust = 0),
    panel.grid = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(2, 2, 2, 2),
    plot.tag = ggplot2::element_text(size = P$tag, face = 'bold'))

theme_map <- function() ggplot2::theme_void(base_size = P$base, base_family = FAMILY) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(size = P$base, face = 'bold', hjust = 0, margin = ggplot2::margin(b = 1)),
    plot.subtitle = ggplot2::element_text(size = P$small, colour = '#4d4d4d', hjust = 0, margin = ggplot2::margin(b = 1)),
    legend.position = 'bottom', legend.title.position = 'top',
    legend.title = ggplot2::element_text(size = P$small, hjust = .5),
    legend.text = ggplot2::element_text(size = P$small),
    legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = grid::unit(1, 'mm'),
    panel.background = ggplot2::element_rect(fill = 'white', colour = NA),
    plot.background = ggplot2::element_rect(fill = 'white', colour = NA),
    plot.margin = ggplot2::margin(1.5, 1.5, 1.5, 1.5),
    plot.tag = ggplot2::element_text(size = P$tag, face = 'bold'))

fig_tags <- function() patchwork::plot_annotation(
  tag_levels = if (P$tag_upper) 'A' else 'a',
  tag_prefix = if (P$tag_paren) '(' else '', tag_suffix = if (P$tag_paren) ')' else '')

# ---------------------------------------------------------------- binned colour scales
nice_step <- function(x) {
  if (!is.finite(x) || x <= 0) return(1)
  e <- 10^floor(log10(x)); m <- x / e
  (if (m <= 1) 1 else if (m <= 2) 2 else if (m <= 2.5) 2.5 else if (m <= 5) 5 else 10) * e
}
LIMITS_AUDIT <- list()
record_limits <- function(label, values, bins) {
  v <- values[is.finite(values)]
  LIMITS_AUDIT[[length(LIMITS_AUDIT) + 1L]] <<- data.table(panel = label, minimum = min(v), maximum = max(v),
    display_min = bins$limits[1], display_max = bins$limits[2],
    cells_below = sum(v < bins$limits[1]), cells_above = sum(v > bins$limits[2]), finite_cells = length(v))
  invisible(bins)
}
# Symmetric bins around zero; the 98th percentile of |x| sets the outer bin edge.
sym_bins <- function(values, label, k = 5, q = .98) {
  v <- abs(values[is.finite(values)]); if (!length(v)) stop('No finite values: ', label)
  cap <- as.numeric(stats::quantile(v, q)); if (!is.finite(cap) || cap <= 0) cap <- max(v, 1e-9)
  st <- nice_step(cap / k)
  record_limits(label, values, list(limits = c(-k * st, k * st), breaks = seq(-k * st, k * st, by = st), step = st))
}
seq_bins <- function(values, label, k = 6, q = .98, lower = 0) {
  v <- values[is.finite(values)]; if (!length(v)) stop('No finite values: ', label)
  cap <- as.numeric(stats::quantile(v, q)); st <- nice_step((cap - lower) / k)
  n <- max(1L, as.integer(ceiling((cap - lower) / st - 1e-9)))
  record_limits(label, values, list(limits = c(lower, lower + n * st), breaks = seq(lower, lower + n * st, by = st), step = st))
}
bin_labels <- function(step, every = 2) function(x) {
  k <- round(x / step)
  lab <- vapply(x, function(v) {
    if (!is.finite(v)) return('')
    if (abs(v) < step * 1e-9) v <- 0
    sub('^-', '−', format(signif(v, 6), trim = TRUE, scientific = FALSE, drop0trailing = TRUE))
  }, '')
  lab[(k %% every) != 0] <- ''
  lab
}
bin_guide <- function(len = 28) ggplot2::guide_coloursteps(even.steps = TRUE, show.limits = FALSE,
  barwidth = grid::unit(len, 'mm'), barheight = grid::unit(1.6, 'mm'))
binned_fill <- function(bins, palette, name, every, len) {
  n <- length(bins$breaks) - 1L
  cols <- grDevices::colorRampPalette(palette)(n)
  ggplot2::scale_fill_stepsn(colours = cols, values = (seq_len(n) - .5) / n,
    limits = bins$limits, breaks = bins$breaks, oob = scales::squish, na.value = NA,
    labels = bin_labels(bins$step, every), name = name, guide = bin_guide(len))
}
fill_div <- function(bins, name, len = 28) binned_fill(bins, PAL$div, name, 2, len)
fill_seq <- function(bins, name, palette = PAL$heat, len = 28)
  binned_fill(bins, palette, name, if (length(bins$breaks) - 1L <= 6L) 1 else 2, len)
# Diverging bins centred on zero but not forced to be symmetric (used for Fig. 2). The positive
# side has up to k_pos equal steps reaching the q-quantile of the positive values; the negative
# side uses the same step and only as many bins as the q-quantile of the negative values needs
# (at least one, at most as many as the positive side). Values beyond the limits go to the end bins.
div_bins_asym <- function(values, label, k_pos = 10, q = .98) {
  v <- values[is.finite(values)]; if (!length(v)) stop('No finite values: ', label)
  pos <- v[v > 0]; neg <- -v[v < 0]
  cap_p <- if (length(pos)) as.numeric(stats::quantile(pos, q)) else 1
  st <- nice_step(cap_p / k_pos)
  n_pos <- max(1L, as.integer(ceiling(cap_p / st - 1e-9)))
  cap_n <- if (length(neg)) as.numeric(stats::quantile(neg, q)) else 0
  n_neg <- min(n_pos, max(1L, as.integer(ceiling(cap_n / st - 1e-9))))
  record_limits(label, values, list(limits = c(-n_neg * st, n_pos * st),
    breaks = seq(-n_neg * st, n_pos * st, by = st), step = st, n_neg = n_neg, n_pos = n_pos))
}
# Colours for div_bins_asym(): both halves come from ramps of the same length, so colour
# intensity per step is the same on either side of zero and the light colours meet at zero.
fill_div_asym <- function(bins, name, len = 40) {
  n_max <- max(bins$n_neg, bins$n_pos)
  half  <- length(PAL$div) %/% 2
  blues <- grDevices::colorRampPalette(rev(PAL$div[seq_len(half)]))(n_max)            # light -> dark
  reds  <- grDevices::colorRampPalette(PAL$div[half + seq_len(half)])(n_max)          # light -> dark
  cols  <- c(rev(blues[seq_len(bins$n_neg)]), reds[seq_len(bins$n_pos)])
  n <- length(cols)
  stopifnot(n == length(bins$breaks) - 1L)
  ggplot2::scale_fill_stepsn(colours = cols, values = (seq_len(n) - .5) / n,
    limits = bins$limits, breaks = bins$breaks, oob = scales::squish, na.value = NA,
    labels = bin_labels(bins$step, if (n <= 6L) 1 else 2), name = name, guide = bin_guide(len))
}

# ---------------------------------------------------------------- maps
make_mapper <- function(res_m = 10000) {
  template <- terra::rast(file.path(ANALYSIS, 'spatial', 'template.tif'))
  cells <- fread(file.path(ANALYSIS, 'spatial', 'Africa_cells.csv'))
  stopifnot(!anyDuplicated(cells$cell))
  native <- terra::rast(template); v <- rep(NA_real_, terra::ncell(native)); v[cells$cell] <- 1
  terra::values(native) <- v
  disp <- terra::project(native, MAP_CRS, method = 'near', res = res_m)
  mask <- is.finite(as.numeric(terra::values(disp, mat = FALSE)))
  xy <- terra::xyFromCell(disp, which(mask))
  e <- as.vector(terra::ext(disp))
  list(template = template, cells = cells, disp = disp, mask = mask, xy = xy,
       xlim = e[1:2], ylim = e[3:4], res = res_m)
}
# Native-grid values -> display-grid data frame (nearest neighbour; display only).
grid_df <- function(M, value, ids = M$cells$cell) {
  stopifnot(length(value) == length(ids))
  r <- terra::rast(M$template); v <- rep(NA_real_, terra::ncell(r)); v[ids] <- value
  terra::values(r) <- v
  d <- as.numeric(terra::values(terra::project(r, M$disp, method = 'near'), mat = FALSE))[M$mask]
  data.frame(x = M$xy[, 1], y = M$xy[, 2], value = d)
}
load_borders <- function() {
  archive <- file.path(ROOT, 'Data', 'Boundaries', 'afr_g2014_2013_1.zip')
  b <- sf::st_read(paste0('/vsizip/', archive, '/afr_g2014_2013_1.shp'), quiet = TRUE)
  b <- b[!is.na(b$CONTINENT) & b$CONTINENT == 'Africa', ]
  b <- sf::st_transform(sf::st_make_valid(sf::st_transform(b, 6933)), MAP_CRS)
  groups <- split(seq_len(nrow(b)), as.character(b$ADM0_CODE))
  geoms <- lapply(groups, function(ii) sf::st_union(sf::st_geometry(b[ii, ]))[[1]])
  border <- sf::st_sf(code = names(groups), geometry = sf::st_sfc(geoms, crs = MAP_CRS))
  sf::st_simplify(border, dTolerance = 2500, preserveTopology = TRUE)
}
# Block stippling with ONE fixed meaning in every panel: a dot marks a 5 x 5 native-cell block
# (0.5 degrees) in which more than half of the tested cells are NOT significant (BH q >= 0.05)
# and at least half of the cells were tested. Exact cell-level classes are mapped in Fig. S2.
# STIPPLE = 'none' removes the dots; the subtitle then reports only the significant area.
stipple <- function(M, cell, sig, area, block = 5L) {
  ok <- !is.na(sig); cell <- cell[ok]; sig <- sig[ok]; area <- area[ok]
  frac <- sum(area[sig]) / sum(area)
  if (STIPPLE == 'none')
    return(list(dots = NULL, frac = frac, label = sprintf('BH q < 0.05 over %s of tested area', pct(100 * frac))))
  rr <- terra::rowFromCell(M$template, cell); cc <- terra::colFromCell(M$template, cell)
  b <- data.table(br = (rr - 1L) %/% block, bc = (cc - 1L) %/% block, s = sig)[
    , .(n = .N, f = mean(s)), by = .(br, bc)][n >= ceiling(block^2 / 2) & f < .5]
  x <- terra::xmin(M$template) + (b$bc * block + block / 2) * terra::xres(M$template)
  y <- terra::ymax(M$template) - (b$br * block + block / 2) * terra::yres(M$template)
  pts <- if (length(x)) sf::sf_project(from = LONLAT, to = MAP_CRS, pts = cbind(x, y)) else matrix(numeric(), 0, 2)
  list(dots = data.frame(x = pts[, 1], y = pts[, 2]), frac = frac,
       label = sprintf('Dots: not significant; BH q < 0.05 over %s of tested area', pct(100 * frac)))
}
map_panel <- function(M, B, d, scale, title = NULL, subtitle = NULL, dots = NULL, dot_size = .08) {
  p <- ggplot2::ggplot(d, ggplot2::aes(x, y, fill = value)) +
    ggplot2::geom_raster(na.rm = TRUE) + scale +
    ggplot2::geom_sf(data = B, fill = NA, colour = '#707070', linewidth = .1, inherit.aes = FALSE)
  if (!is.null(dots) && nrow(dots))
    p <- p + ggplot2::geom_point(data = dots, ggplot2::aes(x, y), inherit.aes = FALSE,
      shape = 16, size = dot_size, stroke = 0, colour = '#1a1a1a')
  p + ggplot2::coord_sf(crs = sf::st_crs(MAP_CRS), datum = NA, xlim = M$xlim, ylim = M$ylim, expand = FALSE) +
    theme_map() + ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL)
}

# ---------------------------------------------------------------- data access
read_grid_trends <- function(metric, period) {
  p <- file.path(ANALYSIS, 'trends', paste0('calendar_', metric, '_', period, '.csv'))
  if (!file.exists(p)) stop('Missing stage-18 trend output: ', p)
  z <- fread(p, select = c('cell', 'Africa_km2', 'ols_decade', 'sen_decade', 'se3', 'p3', 'qBH3', 'qBY3', 'n'))
  stopifnot(!anyDuplicated(z$cell))
  z[, tested := is.finite(qBH3)]
  z[, sig := tested & qBH3 < .05]
  z[, category := fifelse(!tested, NA_integer_, fifelse(sig & ols_decade > 0, 1L, fifelse(sig & ols_decade < 0, -1L, 0L)))]
  z[]
}
open_calendar <- function() ncdf4::nc_open(file.path(EHF_DIR, CAL_FILE))
check_grid <- function(nc, template) {
  lon <- ncdf4::ncvar_get(nc, 'lon'); lat <- ncdf4::ncvar_get(nc, 'lat')
  stopifnot(length(lon) == ncol(template), length(lat) == nrow(template),
    max(abs(terra::xFromCol(template, seq_along(lon)) - lon)) < 1e-5,
    max(abs(terra::yFromRow(template, seq_along(lat)) - lat)) < 1e-5)
  invisible(TRUE)
}
# Cells x years matrix for contiguous years, read in chunks to limit memory.
read_metric_matrix <- function(nc, metric, yrs, cell_ids, ncell, chunk = 8L) {
  years <- as.integer(ncdf4::ncvar_get(nc, 'year')); k <- match(yrs, years)
  stopifnot(!anyNA(k), all(diff(k) == 1))
  dn <- vapply(nc$var[[metric]]$dim, function(x) x$name, character(1))
  stopifnot(identical(unname(dn), c('lon', 'lat', 'time')))
  out <- matrix(NA_real_, nrow = length(cell_ids), ncol = length(k))
  for (s in seq(1L, length(k), by = chunk)) {
    j <- s:min(length(k), s + chunk - 1L)
    v <- ncdf4::ncvar_get(nc, metric, start = c(1, 1, k[j[1]]), count = c(-1, -1, length(j)), collapse_degen = FALSE)
    out[, j] <- matrix(v, nrow = ncell, ncol = length(j))[cell_ids, , drop = FALSE]
    rm(v)
  }
  out
}
# Area-weighted annual mean over finite cells, as in stage 19.
area_series <- function(Y, w) {
  valid <- is.finite(Y); Y0 <- Y; Y0[!valid] <- 0
  den <- colSums(valid * w); out <- colSums(Y0 * w) / den; out[den == 0] <- NA_real_
  list(mean = out, valid_km2 = den)
}

# ---------------------------------------------------------------- trend estimator
# Preferred: the project's own stage-16 trend() so every slope uses one estimator.
# Fallback: replica of the script-26 OLS with Bartlett HAC (lags 1, 3, 5), n/(n-2) correction.
hac_trend <- function(y, t) {
  ok <- is.finite(y) & is.finite(t); y <- y[ok]; t <- t[ok]; o <- order(t); y <- y[o]; t <- t[o]; n <- length(y)
  r <- list(n = n, span = if (n) max(t) - min(t) else NA_real_, sen_decade = NA_real_, ols_decade = NA_real_)
  if (n >= 3) {
    pair <- utils::combn(n, 2); r$sen_decade <- 10 * stats::median((y[pair[2, ]] - y[pair[1, ]]) / (t[pair[2, ]] - t[pair[1, ]]))
    x <- t - mean(t); sxx <- sum(x * x); b <- sum(x * (y - mean(y))) / sxx; e <- y - mean(y) - b * x
    r$ols_decade <- 10 * b
  }
  for (h in c(1L, 3L, 5L)) {
    se <- p <- NA_real_
    if (n >= 20) {
      score <- x * e; meat <- sum(score^2)
      for (k in seq_len(h)) { j <- match(t + k, t); use <- !is.na(j); meat <- meat + 2 * (1 - k / (h + 1)) * sum(score[use] * score[j[use]]) }
      se <- 10 * sqrt(max(0, (n / (n - 2)) * meat / sxx^2))
      p <- if (se > 0) 2 * stats::pnorm(-abs(10 * b / se)) else if (abs(b) < 1e-12) 1 else 0
    }
    r[[paste0('se', h)]] <- se; r[[paste0('p', h)]] <- p
  }
  r
}
load_trend_fun <- function() {
  dirs <- c(Sys.getenv('EHF_TREND_SCRIPTS', ''), file.path(ROOT, 'Africa_corrected_trends_v2'))
  for (d in dirs[nzchar(dirs)]) {
    f <- file.path(d, '01_config_helpers.R')
    if (!file.exists(f)) next
    e <- new.env(parent = globalenv())
    ok <- tryCatch({ sys.source(f, envir = e); TRUE },
      error = function(err) { message('Could not source ', f, ': ', conditionMessage(err)); FALSE })
    if (ok && is.function(e$trend)) {
      works <- tryCatch({ r <- e$trend(sin(1:33) + (1:33) / 10, 1991:2023)
        all(c('n', 'ols_decade', 'se3', 'p3') %in% names(r)) }, error = function(err) FALSE)
      if (works) return(list(fun = e$trend, source = f))
      message('trend() in ', f, ' did not return the expected fields; using the replica estimator.')
    }
  }
  list(fun = hac_trend, source = 'replica of the script-26 OLS-HAC estimator (02_figure_theme.R)')
}
trend_row <- function(fun, y, t) {
  r <- fun(y, t)
  data.table(n = as.numeric(r[['n']]), ols_decade = as.numeric(r[['ols_decade']]),
             se3 = as.numeric(r[['se3']]), p3 = as.numeric(r[['p3']]), sen_decade = as.numeric(r[['sen_decade']]))
}
# Stop unless the estimator reproduces a stage-19 trend row (guards against mixing estimators).
verify_estimator <- function(TR, y, t, ref, label) {
  f <- trend_row(TR$fun, y, t)
  rel <- function(a, b) abs(a - b) / max(1e-12, abs(b))
  if (rel(f$ols_decade, ref$ols_decade) > 1e-4 || rel(f$se3, ref$se3) > 1e-4)
    stop('Trend estimator (', TR$source, ') does not reproduce stage 19 for ', label,
         ': OLS ', f$ols_decade, ' vs ', ref$ols_decade, '; SE ', f$se3, ' vs ', ref$se3,
         '. Set EHF_TREND_SCRIPTS to the folder holding 01_config_helpers.R.')
  invisible(TRUE)
}

# ---------------------------------------------------------------- export with size audit
SIZE_AUDIT <- file.path(FIG_OUT, 'Figure_size_audit.csv')
export_fig <- function(p, name, height, width = P$double, kind = c('main', 'supp')) {
  kind <- match.arg(kind)
  maxh <- if (kind == 'main') P$max_main else P$max_supp
  base <- file.path(FIG_OUT, name)
  ggplot2::ggsave(paste0(base, '.pdf'), p, device = grDevices::cairo_pdf,
    width = width, height = height, units = 'mm', bg = 'white')
  ggplot2::ggsave(paste0(base, '.tiff'), p, device = ragg::agg_tiff, width = width, height = height,
    units = 'mm', dpi = P$dpi, bg = 'white', compression = 'lzw')
  ggplot2::ggsave(paste0(base, '_preview.png'), p, device = ragg::agg_png, width = width, height = height,
    units = 'mm', dpi = 150, bg = 'white')
  mb <- file.info(paste0(base, '.tiff'))$size / 2^20
  row <- data.table(figure = name, journal = JOURNAL_KEY, kind = kind, width_mm = width, height_mm = height,
    max_height_mm = maxh, height_ok = height <= maxh, tiff_dpi = P$dpi, tiff_MB = round(mb, 2),
    tiff_size_ok = is.na(P$max_mb) || mb <= P$max_mb, saved = format(Sys.time()))
  old <- if (file.exists(SIZE_AUDIT)) fread(SIZE_AUDIT)[figure != name] else NULL
  fwrite(rbindlist(list(old, row), fill = TRUE), SIZE_AUDIT)
  if (!row$height_ok) warning(name, ': height ', height, ' mm exceeds ', maxh, ' mm for ', P$label, call. = FALSE)
  if (!row$tiff_size_ok) warning(name, ': TIFF is ', round(mb, 1), ' MB; limit ', P$max_mb, ' MB. Submit the PDF.', call. = FALSE)
  message('Saved ', name, ' (', width, ' x ', height, ' mm)')
  invisible(row)
}
write_limits_audit <- function(stem) if (length(LIMITS_AUDIT))
  fwrite(rbindlist(LIMITS_AUDIT), file.path(FIG_OUT, paste0('Colour_limits_', stem, '.csv')))
