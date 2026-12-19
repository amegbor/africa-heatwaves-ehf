# Can be sourced from RStudio or run with Rscript. Stages: inventory, download, analysis, all.
(function() {
  of<-unlist(lapply(sys.frames(),function(f)if(!is.null(f$ofile))f$ofile else NULL))
  filearg<-grep('^--file=',commandArgs(FALSE),value=TRUE)
  here<-if(length(of))dirname(normalizePath(tail(of,1),mustWork=TRUE)) else
    if(length(filearg))dirname(normalizePath(sub('^--file=','',filearg[1]),mustWork=TRUE)) else Sys.getenv('DEMOG_SCRIPTS',getwd())
  args<-commandArgs(trailingOnly=TRUE)
  stage<-if(length(args))args[1] else Sys.getenv('DEMOG_STAGE','all')
  if(!stage %in% c('inventory','download','analysis','all'))stop('Stage must be inventory, download, analysis or all')
  Sys.setenv(DEMOG_SCRIPTS=here)
  if(stage %in% c('inventory','download','all')) {
    Sys.setenv(DEMOG_MODE=if(stage=='all')'both' else stage)
    source(file.path(here,'51_download_worldpop_demographics.R'))
  }
  if(stage %in% c('analysis','all')) {
    source(file.path(here,'52_demographic_heatwave_exposure.R'))
    source(file.path(here,'53_demographic_tables_figures.R'))
  }
})()
