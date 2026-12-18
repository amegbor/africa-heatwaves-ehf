# Shared configuration for corrected EHF outputs. Never source the old helper.
ROOT <- Sys.getenv('HEATWAVE_PROJECT','/scratch/pma311/Heatwave_SSA')
# Run configuration (shared by all stages). EHF_RUN = 'v3' (default; 1971-2000 baseline,
# trends from 1971) or 'v2' (original 1960-1990 baseline, trends from 1961; reproduces v2 results).
EHF_RUN <- Sys.getenv('EHF_RUN', 'v3')
if (!EHF_RUN %in% c('v2', 'v3')) stop("EHF_RUN must be 'v2' or 'v3'")
INPUT <- Sys.getenv('EHF_INPUT_DIR', file.path(ROOT, if (EHF_RUN == 'v3') 'EHF_v3_output' else 'EHF_corrected_v2_output'))
OUT <- Sys.getenv('EHF_ANALYSIS_DIR', file.path(ROOT, if (EHF_RUN == 'v3') 'Analysis_Africa_v3' else 'Analysis_Africa_corrected_v2'))
TREND_START <- as.integer(Sys.getenv('EHF_TREND_START', if (EHF_RUN == 'v3') '1971' else '1961'))
if (!is.finite(TREND_START) || TREND_START < 1961L || TREND_START > 1991L) stop('EHF_TREND_START must be 1961-1991; recent analysis requires 1991-2023')
ALL_YEARS <- TREND_START:2023                     # analysis years; 2024 is incomplete for summer windows
EARLY_DECADE <- TREND_START:(TREND_START + 9L)    # first decade for matched-decade differences
message('EHF run ', EHF_RUN, ': input ', INPUT, ' | analysis ', OUT, ' | years ', TREND_START, '-2023')
for(d in c('spatial','trends','summaries','figures','qc'))dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
METRICS <- c('HWN_EHF','HWF_EHF','HWD_EHF','HWM_EHF','HWA_EHF','HWN_start_EHF')
UNITS <- setNames(c('events/decade','days/decade','days/decade','degC2/decade','degC2/decade','starts/decade'),METRICS)
WINDOWS <- strsplit(Sys.getenv('EHF_WINDOWS','calendar,summer'),',',fixed=TRUE)[[1]]
SELECT_METRICS <- strsplit(Sys.getenv('EHF_METRICS','HWF_EHF'),',',fixed=TRUE)[[1]]
stopifnot(all(WINDOWS %in% c('calendar','summer')),all(SELECT_METRICS %in% METRICS))
PERIODS <- list(full=ALL_YEARS,recent=1991:2023)
LAGS <- c(1L,3L,5L)
need <- function(pkgs)for(p in pkgs)if(!requireNamespace(p,quietly=TRUE))stop('Required R package: ',p)
input_file <- function(window)file.path(INPUT,paste0(if (EHF_RUN == 'v3') 'EHF_yearly_' else 'EHF_corrected_yearly_',window,'.nc'))
write_csv <- function(x,p)data.table::fwrite(x,p,na='')

# Sen slope is descriptive; p values below test an OLS trend using HAC uncertainty.
trend <- function(value,year,min_n=20L,min_span=20L,lags=LAGS) {
  use <- is.finite(value) & is.finite(year);y <- value[use];t <- year[use];n <- length(y)
  ans <- c(n=n,span=if(n)diff(range(t)) else NA_real_,sen_decade=NA_real_,ols_decade=NA_real_,
           setNames(rep(NA_real_,length(lags)*2),unlist(lapply(lags,function(h)c(paste0('se',h),paste0('p',h))))))
  if(n<min_n || diff(range(t))<min_span)return(ans)
  if(anyDuplicated(t))stop('Duplicate reporting years')
  ord <- order(t);t <- t[ord];y <- y[ord]
  pairs <- utils::combn(n,2);ans['sen_decade'] <- 10*median((y[pairs[2,]]-y[pairs[1,]])/(t[pairs[2,]]-t[pairs[1,]]))
  tc <- t-mean(t);sxx <- sum(tc^2);beta <- sum(tc*(y-mean(y)))/sxx
  ans['ols_decade'] <- 10*beta
  residual <- y-mean(y)-beta*tc
  if(max(abs(residual))<1e-10*max(1,max(abs(y)))) {
    for(h in lags)ans[c(paste0('se',h),paste0('p',h))] <- c(0,if(max(y)==min(y))1 else 0)
    return(ans)
  }
  score <- tc*residual
  for(h in lags) {
    meat <- sum(score^2)
    for(k in seq_len(h)) {
      # Actual calendar-year lags, including gaps in conditional intensity series.
      j <- match(t+k,t);ok <- !is.na(j)
      meat <- meat+2*(1-k/(h+1))*sum(score[ok]*score[j[ok]])
    }
    variance <- (n/(n-2))*meat/sxx^2
    if(variance< -1e-12)next
    se <- sqrt(max(0,variance))
    ans[paste0('se',h)] <- 10*se
    ans[paste0('p',h)] <- if(se>0)2*pnorm(-abs(beta/se)) else if(abs(beta)<1e-14)1 else 0
  }
  ans
}

get_axes <- function(nc) {
  x <- lapply(c('lon','lat','year'),function(v)ncdf4::ncvar_get(nc,v));names(x)<-c('lon','lat','years')
  stopifnot(identical(as.integer(x$years),1960:2024),all(diff(x$lon)>0),all(diff(x$lat)<0))
  x
}
read_metric <- function(window,metric,years,cells) {
  nc <- ncdf4::nc_open(input_file(window));on.exit(ncdf4::nc_close(nc))
  a <- get_axes(nc);idx<-match(years,a$years);stopifnot(!anyNA(idx),all(diff(idx)==1))
  dn<-vapply(nc$var[[metric]]$dim,function(d)d$name,character(1));stopifnot(identical(unname(dn),c('lon','lat','time')))
  z<-ncdf4::ncvar_get(nc,metric,start=c(1,1,idx[1]),count=c(-1,-1,length(idx)),collapse_degen=FALSE)
  matrix(z,nrow=length(a$lon)*length(a$lat),ncol=length(years))[cells,,drop=FALSE]
}
legend_kg <- data.frame(code=1:30,class=c('Af','Am','Aw','BWh','BWk','BSh','BSk','Csa','Csb','Csc','Cwa','Cwb','Cwc','Cfa','Cfb','Cfc','Dsa','Dsb','Dsc','Dsd','Dwa','Dwb','Dwc','Dwd','Dfa','Dfb','Dfc','Dfd','ET','EF'))
