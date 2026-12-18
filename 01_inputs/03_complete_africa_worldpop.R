# Reuse the existing downloader; inventory all 52 candidates, download only additions.
(function() {
  project <- Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA')
  script <- Sys.getenv('WP_DOWNLOADER', file.path(project,
    'Heatwave_SSA_scripts', '02_download_worldpop.R'))
  if (!file.exists(script)) stop('Downloader not found: ', script)
  # Do not accidentally run the older SSA-only downloader.
  txt <- paste(readLines(script, warn=FALSE), collapse='\n')
  if (!grepl('worldpop_manifest_Africa.csv', txt, fixed=TRUE) ||
      !grepl("'DZA'", txt, fixed=TRUE))
    stop('Use the Africa-capable 06 script supplied with this package.')
  keys <- c('WP_MODE','WP_ISO3','WP_MAX_FILES')
  before <- Sys.getenv(keys, unset=NA_character_)
  on.exit({for (k in keys) {
    if (is.na(before[[k]])) Sys.unsetenv(k)
    else do.call(Sys.setenv, setNames(list(before[[k]]), k))
  }}, add=TRUE)
  Sys.unsetenv(c('WP_ISO3','WP_MAX_FILES'))
  Sys.setenv(WP_MODE='inventory')
  source(script, local=new.env(parent=globalenv()))
  Sys.setenv(WP_MODE='download', WP_ISO3='DZA,EGY,LBY,MAR,SDN,TUN,ESH')
  source(script, local=new.env(parent=globalenv()))
  message('Africa additions processed. Missing catalogue entries remain explicitly recorded in ',
    file.path(project, 'Data/WorldPop/Inventory/missing_country_years_Africa.csv'))
})()
