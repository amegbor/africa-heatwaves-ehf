# 03_summer_vs_calendar.R
# Summer-window sensitivity: compares hemispheric-summer trends with the calendar-year trends.
# Reads only finished outputs:
#   calendar: Analysis_Africa_v3/{summaries,trends}/calendar_*
#   summer:   Analysis_Africa_v3/summer_sensitivity/{summaries,trends}/summer_*
# Writes:     Analysis_Africa_v3/summer_sensitivity/comparison/
#   Table_S13_summer_vs_calendar.csv   Africa and supported Koppen-Geiger zones (fixed 1961-1990 map by default)
#   grid_agreement_summer_vs_calendar.csv   cell-level agreement, area-weighted
#   SUMMER_VS_CALENDAR_SUMMARY.txt
# Run after 18 and 19 have been run for both windows. Needs data.table only.

suppressPackageStartupMessages(library(data.table))
ROOT   <- Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA')
MAIN   <- Sys.getenv('EHF_MAIN_DIR', file.path(ROOT, 'Analysis_Africa_v3'))
SUMDIR <- file.path(MAIN, 'summer_sensitivity')
OUTDIR <- file.path(SUMDIR, 'comparison')
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
METRICS <- c('HWF_EHF', 'HWN_EHF', 'HWD_EHF', 'HWM_EHF', 'HWA_EHF')
ZONE_MAP <- Sys.getenv('EHF_ZONE_MAP', '1961_1990')   # fixed baseline map, as Table 2 and Fig. 3 (supported zones only)

agg_file  <- function(dir, w, m) file.path(dir, 'summaries', paste0(w, '_', m, '_aggregate_trends.csv'))
rank_file <- function(dir, w, m) file.path(dir, 'summaries', paste0(w, '_', m, '_climate_rankings.csv'))
grid_file <- function(dir, w, m, p) file.path(dir, 'trends', paste0(w, '_', m, '_', p, '.csv'))

# ---------------------------------------------------------------- aggregate (Africa and zones)
rows <- list()
for (m in METRICS) {
  fc <- agg_file(MAIN, 'calendar', m); fs <- agg_file(SUMDIR, 'summer', m)
  if (!file.exists(fc) || !file.exists(fs)) { message('Skipping ', m, ': aggregate file missing'); next }
  keep <- function(x) x[group_type == 'Africa' | (group_type == 'climate' & climate_period == ZONE_MAP)]
  cal <- keep(fread(fc)); sm <- keep(fread(fs))
  rk <- fread(rank_file(MAIN, 'calendar', m))
  sup <- rk[climate_period == ZONE_MAP & tolower(as.character(support_screen)) %in% c('true', '1'), as.character(group_id)]
  cols <- c('group_type', 'group_id', 'group_name', 'period', 'ols_decade', 'se3', 'p3', 'qBH3')
  both <- merge(cal[, ..cols], sm[, ..cols], by = c('group_type', 'group_id', 'group_name', 'period'),
                suffixes = c('_cal', '_sum'))
  both <- both[group_type == 'Africa' | as.character(group_id) %in% sup]
  both[, metric := m]
  rows[[m]] <- both
}
if (!length(rows)) stop('No metric had both calendar and summer aggregate files')
tab <- rbindlist(rows)
tab[, `:=`(ratio_summer_to_calendar = ifelse(abs(ols_decade_cal) > 0, ols_decade_sum / ols_decade_cal, NA_real_),
           same_sign = sign(ols_decade_cal) == sign(ols_decade_sum),
           sig_cal = is.finite(qBH3_cal) & qBH3_cal < .05,
           sig_sum = is.finite(qBH3_sum) & qBH3_sum < .05)]
tab[, agreement := fifelse(same_sign & sig_cal & sig_sum, 'same sign, both significant',
                   fifelse(same_sign, 'same sign', 'opposite sign'))]
setcolorder(tab, c('metric', 'period', 'group_type', 'group_id', 'group_name'))
setorder(tab, metric, period, group_type, group_name)
fwrite(tab, file.path(OUTDIR, 'Table_S13_summer_vs_calendar.csv'), na = '')

# ---------------------------------------------------------------- grid-cell agreement
wcor <- function(x, y, w) {
  ok <- is.finite(x) & is.finite(y) & is.finite(w); x <- x[ok]; y <- y[ok]; w <- w[ok] / sum(w[ok])
  mx <- sum(w * x); my <- sum(w * y)
  sum(w * (x - mx) * (y - my)) / sqrt(sum(w * (x - mx)^2) * sum(w * (y - my)^2))
}
grid <- list()
for (m in METRICS) for (p in c('full', 'recent')) {
  fc <- grid_file(MAIN, 'calendar', m, p); fs <- grid_file(SUMDIR, 'summer', m, p)
  if (!file.exists(fc) || !file.exists(fs)) { message('Grid comparison skipped for ', m, ' ', p, ' (file missing)'); next }
  cal <- fread(fc, select = c('cell', 'Africa_km2', 'ols_decade', 'qBH3'))
  sm  <- fread(fs, select = c('cell', 'ols_decade', 'qBH3'))
  z <- merge(cal, sm, by = 'cell', suffixes = c('_cal', '_sum'))
  z <- z[is.finite(ols_decade_cal) & is.finite(ols_decade_sum) & is.finite(Africa_km2)]
  A <- sum(z$Africa_km2)
  share <- function(cond) 100 * sum(z$Africa_km2[cond], na.rm = TRUE) / A
  sc <- is.finite(z$qBH3_cal) & z$qBH3_cal < .05; ss <- is.finite(z$qBH3_sum) & z$qBH3_sum < .05
  grid[[paste(m, p)]] <- data.table(
    metric = m, period = p, cells_compared = nrow(z), area_km2 = A,
    pct_area_sig_increase_calendar = share(sc & z$ols_decade_cal > 0),
    pct_area_sig_increase_summer   = share(ss & z$ols_decade_sum > 0),
    pct_area_sig_increase_both     = share(sc & ss & z$ols_decade_cal > 0 & z$ols_decade_sum > 0),
    pct_area_same_sign             = share(sign(z$ols_decade_cal) == sign(z$ols_decade_sum)),
    weighted_correlation_of_slopes = wcor(z$ols_decade_cal, z$ols_decade_sum, z$Africa_km2))
}
g <- rbindlist(grid)
if (nrow(g)) fwrite(g, file.path(OUTDIR, 'grid_agreement_summer_vs_calendar.csv'))

# ---------------------------------------------------------------- summary
f2 <- function(x) formatC(x, format = 'f', digits = 2)
sink(file.path(OUTDIR, 'SUMMER_VS_CALENDAR_SUMMARY.txt'), split = TRUE)
cat('Summer vs calendar trends (OLS per decade, HAC lag 3; significance BH q < 0.05)\n')
cat('Zones: supported Koppen-Geiger classes, ', ZONE_MAP, ' map\n\n', sep = '')
af <- tab[group_type == 'Africa']
for (i in seq_len(nrow(af))) with(af[i], cat(sprintf('Africa %-8s %-6s calendar %s (se %s) | summer %s (se %s) | ratio %s | %s\n',
  metric, period, f2(ols_decade_cal), f2(se3_cal), f2(ols_decade_sum), f2(se3_sum), f2(ratio_summer_to_calendar), agreement)))
cat('\nZone rows by agreement (all metrics and periods):\n'); print(tab[group_type == 'climate', .N, by = .(metric, period, agreement)][order(metric, period)])
zr <- tab[group_type == 'climate' & metric == 'HWF_EHF', .(period, group_name, cal = round(ols_decade_cal, 2), summer = round(ols_decade_sum, 2),
          ratio = round(ratio_summer_to_calendar, 2), agreement)]
if (nrow(zr)) { cat('\nHWF by zone:\n'); print(zr) }
zones_cal <- tab[group_type == 'climate' & metric == 'HWF_EHF' & period == 'recent'][order(-ols_decade_cal), group_name]
zones_sum <- tab[group_type == 'climate' & metric == 'HWF_EHF' & period == 'recent'][order(-ols_decade_sum), group_name]
if (length(zones_cal) > 2) cat('\nHWF recent: Spearman rank correlation of zone trends, calendar vs summer:',
  f2(cor(match(zones_cal, zones_cal), match(zones_cal, zones_sum), method = 'spearman')), '\n')
if (nrow(g)) { cat('\nGrid-cell agreement (area-weighted %):\n'); print(g[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)]) }
sink()
message('Saved to ', OUTDIR)
