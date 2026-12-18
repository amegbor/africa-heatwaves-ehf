# Default pilot: HWF, both windows. EHF_METRICS selects further metrics.
script_dir<-Sys.getenv('EHF_TREND_SCRIPTS',file.path(Sys.getenv('HEATWAVE_PROJECT','/scratch/pma311/Heatwave_SSA'),'Africa_corrected_trends_v2'))
source(file.path(script_dir,'01_config_helpers.R'))
need(c('ncdf4','terra','data.table'))
cells<-data.table::fread(file.path(OUT,'spatial','Africa_cells.csv'))
template<-terra::rast(file.path(OUT,'spatial','template.tif'))
expected_axes<-readRDS(file.path(OUT,'spatial','axes.rds'))
for(w in WINDOWS){nc<-ncdf4::nc_open(input_file(w));a<-tryCatch(get_axes(nc),finally=ncdf4::nc_close(nc));stopifnot(isTRUE(all.equal(a,expected_axes)))}
significant<-list()
for(window in WINDOWS)for(metric in SELECT_METRICS) {
  message('Reading ',window,' / ',metric)
  Y<-read_metric(window,metric,ALL_YEARS,cells$cell)
  for(period in names(PERIODS)) {
    years<-PERIODS[[period]];sub<-Y[,match(years,ALL_YEARS),drop=FALSE]
    path<-file.path(OUT,'trends',paste(window,metric,period,sep='_'))
    # Always calculate anew; no reuse of old/provisional trend caches.
    message('Fitting ',period,' at ',nrow(sub),' cells; Sen slope and OLS-HAC lags 1,3,5')
    result<-matrix(NA_real_,nrow(sub),length(trend(sub[1,],years)))
    colnames(result)<-names(trend(sub[1,],years))
    for(i in seq_len(nrow(sub))) {
      result[i,]<-trend(sub[i,],years)
      if(i%%25000L==0L)message('  ',i,' / ',nrow(sub))
    }
    z<-cbind(cells[,list(cell,lon,lat,Africa_km2)],data.table::as.data.table(result))
    for(h in LAGS) {
      p<-z[[paste0('p',h)]]
      qbh<-qby<-rep(NA_real_,length(p));ok<-is.finite(p)
      qbh[ok]<-p.adjust(p[ok],'BH');qby[ok]<-p.adjust(p[ok],'BY')
      z[,(paste0('qBH',h)):=qbh]
      z[,(paste0('qBY',h)):=qby]
      tested<-is.finite(p);sig<-is.finite(z[[paste0('qBH',h)]]) & z[[paste0('qBH',h)]]<.05
      significant[[length(significant)+1L]]<-data.frame(window=window,metric=metric,period=period,lag=h,
        supported_km2=sum(z$Africa_km2),tested_km2=sum(z$Africa_km2[tested]),
        positive_significant_km2=sum(z$Africa_km2[sig & z$ols_decade>0],na.rm=TRUE),
        negative_significant_km2=sum(z$Africa_km2[sig & z$ols_decade<0],na.rm=TRUE))
    }
    z[,window:=window];z[,metric:=metric];z[,period:=period];z[["slope_units"]] <- rep(unname(UNITS[[metric]]), nrow(z))
    write_csv(z,paste0(path,'.csv'))
    # q values test the OLS coefficient; significance direction therefore uses OLS.
    for(field in c('sen_decade','ols_decade','qBH3','qBY3','n')) {
      r<-template;v<-rep(NA_real_,terra::ncell(r));v[z$cell]<-z[[field]];terra::values(r)<-v
      terra::writeRaster(r,paste0(path,'_',field,'.tif'),overwrite=TRUE)
    }
    png(file.path(OUT,'figures',paste0(window,'_',metric,'_',period,'_trend.png')),width=1600,height=900,res=140)
    tryCatch({
      par(mfrow=c(1,2))
      rr<-terra::rast(paste0(path,'_sen_decade.tif'))
      limit<-max(abs(z$sen_decade),na.rm=TRUE);if(!is.finite(limit)||limit==0)limit<-1
      terra::plot(rr,col=hcl.colors(65,'Blue-Red 3'),range=c(-limit,limit),main=paste('Sen slope:',UNITS[[metric]]))
      vv<-rep(NA_real_,terra::ncell(template));known<-is.finite(z$qBH3)
      flags<-rep(NA_real_,nrow(z));flags[known]<-0
      flags[known & z$qBH3<.05 & z$ols_decade>0]<-1
      flags[known & z$qBH3<.05 & z$ols_decade<0]<- -1
      vv[z$cell]<-flags;ss<-template;terra::values(ss)<-vv
      terra::plot(ss,col=c('#2166ac','#eeeeee','#b2182b'),breaks=c(-1.5,-.5,.5,1.5),main='OLS-HAC lag 3: BH q<0.05\n-1 decrease; 0 not significant; +1 increase')
    },finally=dev.off())
    message('Saved: ',path,'.csv')
  }
  rm(Y);gc()
}
if(length(significant))write_csv(do.call(rbind,significant),file.path(OUT,'summaries',paste0('significant_area_',paste(SELECT_METRICS,collapse='_'),'.csv')))
capture.output(sessionInfo(),file=file.path(OUT,'qc','trend_sessionInfo.txt'))
message('Grid trends complete: ',OUT)
