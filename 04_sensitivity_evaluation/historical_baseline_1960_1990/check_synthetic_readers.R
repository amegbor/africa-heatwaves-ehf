# Called by check_synthetic_merge.py with a temporary project root.
stopifnot(file.exists(file.path(Sys.getenv("HEATWAVE_PROJECT"), ".synthetic-v2")))
# Evaluate only the file selectors and readers to avoid loading the plotting stack.
Sys.setenv(EHF_RUN='v2')
Sys.unsetenv(c('EHF_INPUT_DIR','EHF_ANALYSIS_DIR','EHF_TREND_START'))
source('00_shared/01_config_helpers.R')
for (expr in parse('00_shared/02_figure_theme.R',encoding='UTF-8'))
 if (is.call(expr) && identical(expr[[1]],as.name('<-')) && as.character(expr[[2]])[1] %in% c('CAL_FILE','EHF_DIR','open_calendar','read_metric_matrix')) eval(expr)
nc <- open_calendar()
for (metric in c("HWF_EHF","HWD_EHF")) {
 x <- read_metric_matrix(nc,metric,1961:2023,1:6,6)
 stopifnot(identical(dim(x),c(6L,63L)),isTRUE(all.equal(x,read_metric("calendar",metric,1961:2023,1:6))))
}
ncdf4::nc_close(nc)
th <- ncdf4::nc_open(file.path(INPUT,'rows','row_0000.nc'))
x <- ncdf4::ncvar_get(th,'t90pct')
if(nrow(x)!=365) x <- t(x)
stopifnot(identical(dim(x),c(365L,3L)))
ncdf4::nc_close(th)
cat("R readers OK\n")
