# 00_set_paths.R
# Source this file first in every R session. It tells the scripts where this repository and the project
# data are, so that scripts in different folders can find the shared helpers.
#   source('00_shared/00_set_paths.R')                       # from the repository root, or with a full path
# Set HEATWAVE_PROJECT beforehand if your data and outputs are not under the default project root.
local({
  here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(here) || !file.exists(file.path(here, '01_config_helpers.R'))) {
    here <- file.path(getwd(), '00_shared')
    if (!file.exists(file.path(here, '01_config_helpers.R')))
      stop("Run source('00_shared/00_set_paths.R') from the repository root, or source it by its full path.")
  }
  repo <- dirname(here)
  Sys.setenv(
    HEATWAVE_CODE     = repo,                                   # this repository
    EHF_TREND_SCRIPTS = here,                                   # folder holding 01_config_helpers.R
    FIG_SCRIPTS       = here,                                   # folder holding 02_figure_theme.R
    WP_DOWNLOADER     = file.path(repo, '01_inputs', '02_download_worldpop.R'),
    EHF_RUN           = Sys.getenv('EHF_RUN', 'v3'),            # the analysis in the manuscript
    FIG_JOURNAL       = Sys.getenv('FIG_JOURNAL', 'nature_climate_change'))
  if (!nzchar(Sys.getenv('HEATWAVE_PROJECT')))
    message('HEATWAVE_PROJECT is not set: scripts will use their default project root (/scratch/pma311/Heatwave_SSA).')
  message('Repository: ', repo, '\nShared helpers: ', here)
})
