# save_R_session.R
# Records the R version and package versions used for the analysis and figures.
# Run in the RStudio session on Torch that you use for the manuscript, from the repository root:
#   source('environment/save_R_session.R')
# It writes environment/R_sessionInfo.txt and environment/R_packages.csv.
local({
  pk <- c('data.table', 'terra', 'sf', 'ncdf4', 'ggplot2', 'patchwork', 'ragg', 'curl', 'jsonlite')
  have <- pk[vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
  if (length(setdiff(pk, have))) message('Not installed (skipped): ', paste(setdiff(pk, have), collapse = ', '))
  invisible(lapply(have, function(p) suppressPackageStartupMessages(library(p, character.only = TRUE))))
  out <- if (dir.exists('environment')) 'environment' else '.'
  writeLines(c(paste('Recorded:', format(Sys.time(), '%Y-%m-%d %H:%M')),
               'Session used for the manuscript analysis and figures (edit this line if the environment was recreated).',
               '', capture.output(sessionInfo())),
             file.path(out, 'R_sessionInfo.txt'))
  ip <- as.data.frame(installed.packages()[, c('Package', 'Version')], stringsAsFactors = FALSE)
  utils::write.csv(ip[ip$Package %in% have, ], file.path(out, 'R_packages.csv'), row.names = FALSE)
  message('Wrote ', file.path(out, 'R_sessionInfo.txt'), ' and R_packages.csv')
})
