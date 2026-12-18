# 06_exposure_decomposition.R
# Decomposes the change in residential heatwave exposure (person-days per year) between two
# multi-year windows into hazard, population and interaction contributions, at native cells:
#
#   dE = sum P0 (H1 - H0)  +  sum H0 (P1 - P0)  +  sum (P1 - P0)(H1 - H0)
#          hazard              population           interaction
#
# P = mean annual residents per cell over the window (stage-25 caches, one release only);
# H = mean annual HWF per cell over the window (corrected calendar-year EHF).
# Exposure is defined on window means, so E = sum(P_bar * H_bar); this is not identical to the
# mean of annual person-days in exposure_covered_Africa.csv (both are reported for comparison).
# "Hazard contribution" means the change in HWF at fixed population; it is not attribution to
# anthropogenic climate change.
#
#   source('06_exposure_decomposition.R')      # journal-independent; writes tables only
local({
  cand <- c(Sys.getenv('FIG_SCRIPTS', ''), getwd(),
    file.path(Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA'),
      c('Heatwave_Africa_scripts', 'Heatwave_SSA_scripts', 'Africa_corrected_trends_v2')))
  cand <- file.path(cand[nzchar(cand)], '02_figure_theme.R'); hit <- cand[file.exists(cand)]
  if (!length(hit)) stop('Cannot find 02_figure_theme.R; set FIG_SCRIPTS to its folder.')
  source(hit[1], local = TRUE)

  out <- file.path(ANALYSIS, 'exposure_decomposition')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pe <- file.path(ANALYSIS, 'population_exposure')
  cache <- file.path(pe, 'cell_population_cache_v1')
  scope <- fread(file.path(pe, 'population_scope.csv'))
  annual <- fread(file.path(pe, 'exposure_covered_Africa.csv'))
  cells <- fread(file.path(ANALYSIS, 'spatial', 'Africa_cells.csv'))
  kgl <- fread(file.path(ANALYSIS, 'spatial', 'Koppen_legend.csv'))
  rank <- fread(file.path(ANALYSIS, 'summaries', 'calendar_HWF_EHF_climate_rankings.csv'))
  rank[, support := tolower(as.character(support_screen)) %in% c('true', '1')]
  supported <- as.integer(rank[climate_period == '1961_1990' & support == TRUE, group_id])
  template <- terra::rast(file.path(ANALYSIS, 'spatial', 'template.tif'))
  nc <- open_calendar(); on.exit(ncdf4::nc_close(nc), add = TRUE)
  check_grid(nc, template)

  G1 <- 'Population_Global1_UNadj_1km'; G2 <- 'Population_Global2_R2025A_1km'
  # analysis: primary; window sensitivity (Global1); release comparison on IDENTICAL windows inside
  # the 2015-2020 overlap (differences reflect the release only); Global2 recent period (separate
  # analysis, not a release sensitivity, because its years differ from the primary comparison).
  sets <- data.table(
    set      = c('primary', 'short_windows', 'shifted_windows', 'release_Global1', 'release_Global2', 'recent_Global2'),
    analysis = c('Primary', 'Window sensitivity', 'Window sensitivity', 'Release comparison', 'Release comparison', 'Recent period'),
    product  = c(G1, G1, G1, G1, G2, G2),
    start0   = c(2000L, 2000L, 2001L, 2015L, 2015L, 2015L), end0 = c(2004L, 2002L, 2005L, 2017L, 2017L, 2017L),
    start1   = c(2016L, 2018L, 2015L, 2018L, 2018L, 2021L), end1 = c(2020L, 2020L, 2019L, 2020L, 2020L, 2023L))

  memo <- new.env()
  pop_year <- function(prod, y) {
    key <- paste(prod, y)
    if (!is.null(memo[[key]])) return(memo[[key]])
    iso <- sort(unique(scope[product == prod & year == y, iso3]))
    if (!length(iso)) stop('No population scope for ', prod, ' ', y)
    f <- file.path(cache, paste(prod, iso, y, 'rds', sep = '.'))
    if (!all(file.exists(f))) stop('Missing population caches for ', prod, ' ', y, ': ', paste(basename(f[!file.exists(f)]), collapse = ', '))
    x <- rbindlist(lapply(f, function(p) as.data.table(readRDS(p)$cells)[, .(cell, population)]))
    x <- x[, .(population = sum(population)), by = cell][, cell := as.integer(cell)]
    memo[[key]] <- list(x = x, iso = iso)
    memo[[key]]
  }
  window_pop <- function(prod, yrs) {
    parts <- lapply(yrs, function(y) pop_year(prod, y))
    isos <- lapply(parts, `[[`, 'iso')
    if (!all(vapply(isos, identical, logical(1), isos[[1]])))
      stop('Country/territory coverage changes within window ', min(yrs), '-', max(yrs), ' for ', prod)
    P <- rbindlist(lapply(parts, `[[`, 'x'))[, .(P = sum(population) / length(yrs)), by = cell]
    list(P = P, iso = isos[[1]])
  }
  window_heat <- function(yrs) {
    Y <- read_metric_matrix(nc, 'HWF_EHF', yrs, cells$cell, terra::ncell(template))
    data.table(cell = as.integer(cells$cell), H = rowMeans(Y), ok = rowSums(is.finite(Y)) == length(yrs))
  }
  comp <- function(P0, P1, H0, H1) list(P0 = sum(P0), P1 = sum(P1), E0 = sum(P0 * H0), E1 = sum(P1 * H1),
    hazard = sum(P0 * (H1 - H0)), population = sum(H0 * (P1 - P0)), interaction = sum((P1 - P0) * (H1 - H0)),
    cells = length(P0))

  results <- list(); audit <- list()
  for (i in seq_len(nrow(sets))) {
    s <- sets[i]; y0 <- s$start0:s$end0; y1 <- s$start1:s$end1
    message('Decomposition: ', s$set, ' (', s$product, ') ', min(y0), '-', max(y0), ' vs ', min(y1), '-', max(y1))
    p0 <- window_pop(s$product, y0); p1 <- window_pop(s$product, y1)
    if (!identical(p0$iso, p1$iso)) stop('Country/territory coverage differs between windows in set ', s$set)
    h <- merge(window_heat(y0), window_heat(y1), by = 'cell', suffixes = c('0', '1'))
    w <- merge(h, p0$P[, .(cell, P0 = P)], by = 'cell', all.x = TRUE)
    w <- merge(w, p1$P[, .(cell, P1 = P)], by = 'cell', all.x = TRUE)
    w[is.na(P0), P0 := 0][is.na(P1), P1 := 0]
    stray <- setdiff(c(p0$P$cell, p1$P$cell), w$cell)
    if (length(stray)) stop('Population cells outside the heat domain: ', length(stray))
    w <- merge(w, cells[, .(cell = as.integer(cell), kg = kg_1961_1990)], by = 'cell')
    excl <- w[!(ok0 & ok1)]
    w <- w[ok0 & ok1]   # identical spatial support in both windows
    a <- as.data.table(w[, comp(P0, P1, H0, H1)])[, `:=`(group_type = 'Africa', group_id = 'Africa', group_name = 'Covered Africa')]
    z <- w[, comp(P0, P1, H0, H1), by = kg]
    z[, `:=`(group_type = 'climate_1961_1990', group_id = ifelse(is.na(kg), 'NA', as.character(kg)),
             group_name = ifelse(is.na(kg), 'Unclassified', kgl$class[match(kg, kgl$code)]))]
    z[, kg := NULL]
    r <- rbindlist(list(a, z), use.names = TRUE)
    r[, `:=`(set = s$set, analysis = s$analysis, product = s$product, window0 = paste0(min(y0), '-', max(y0)), window1 = paste0(min(y1), '-', max(y1)))]
    results[[i]] <- r
    ann <- function(yrs) annual[product == s$product & year %in% yrs, mean(person_days)]
    audit[[i]] <- data.table(set = s$set, product = s$product, countries = length(p0$iso),
      excluded_cells = nrow(excl), excluded_P0 = sum(excl$P0), excluded_P1 = sum(excl$P1),
      E0_window_means = a$E0, E1_window_means = a$E1,
      E0_mean_annual_table = ann(y0), E1_mean_annual_table = ann(y1))
  }
  res <- rbindlist(results, use.names = TRUE)
  res[, dE := E1 - E0]
  res[, check := dE - (hazard + population + interaction)]
  bad <- res[abs(check) > 1e-6 * pmax(1, abs(E0))]
  if (nrow(bad)) stop('Decomposition identity failed for ', nrow(bad), ' rows')
  res[, `:=`(H0_popweighted = E0 / P0, H1_popweighted = E1 / P1,
    hazard_symmetric = hazard + interaction / 2, population_symmetric = population + interaction / 2,
    pct_change = 100 * dE / E0, hazard_share_pct = 100 * hazard / dE,
    population_share_pct = 100 * population / dE, interaction_share_pct = 100 * interaction / dE)]
  res[, support_screen := group_type == 'Africa' | (group_id != 'NA' & suppressWarnings(as.integer(group_id)) %in% supported)]
  setcolorder(res, c('set', 'analysis', 'product', 'window0', 'window1', 'group_type', 'group_id', 'group_name', 'support_screen'))
  fwrite(res, file.path(out, 'Table_exposure_decomposition.csv'))
  aud <- rbindlist(audit)
  fwrite(aud, file.path(out, 'Decomposition_audit.csv'))
  writeLines(c(
    'Exact cell-level decomposition of the change in window-mean residential heatwave exposure.',
    'E = sum over native 0.1-degree cells of P_bar * H_bar, with P_bar mean annual residents (stage-25 caches) and H_bar mean annual HWF.',
    'hazard = sum P0 (H1-H0); population = sum H0 (P1-P0); interaction = sum (P1-P0)(H1-H0); identity checked to 1e-6.',
    'Symmetric columns split the interaction equally between hazard and population (Shapley-style); the primary figure shows it unallocated.',
    'Each set uses one population release only; country/territory coverage must be identical across all years of both windows.',
    'Cells lacking finite HWF in any window year are excluded from both windows (see Decomposition_audit.csv).',
    'Climatic zones: fixed 1961-1990 Koppen-Geiger classes; support_screen follows stage 19.',
    'Hazard contribution is the change in HWF at fixed population; it is not an attribution to anthropogenic climate change.',
    'E on window means differs from the mean of annual person-days by the within-window covariance of P and H; both are in the audit file.',
    'Sets: primary Global1 2000-2004 vs 2016-2020; window sensitivity Global1 2000-2002 vs 2018-2020 and 2001-2005 vs 2015-2019.',
    'Release comparison: Global1 and Global2 over identical windows 2015-2017 vs 2018-2020 (overlap years), so differences reflect the release only.',
    'Recent period: Global2 2015-2017 vs 2021-2023, a separate analysis; it is not a release sensitivity because its years differ from the primary set.',
    'Figures and captions must describe E as exposure computed from window-mean population and HWF, not as mean annual person-days.'),
    file.path(out, 'METHODS_decomposition.txt'))
  print(res[group_type == 'Africa', .(set, analysis, window0, window1, E0 = E0 / 1e9, dE = dE / 1e9,
    hazard = hazard / 1e9, population = population / 1e9, interaction = interaction / 1e9)])
  message('28 complete: ', out)
})
