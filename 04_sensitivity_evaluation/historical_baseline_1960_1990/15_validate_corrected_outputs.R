# 15_validate_corrected_outputs.R
# Independent R reconstruction and annual-output audit. Requires ncdf4 only.
# Inputs are read-only. Outputs: EHF_corrected_v2_output/QC_independent_R/<timestamp>/
# Run in an allocated RStudio session. Expect substantial input I/O.
# This checks the declared v2 method, not its epidemiological suitability.

run_ehf_audit <- function() {
  if (!requireNamespace('ncdf4', quietly = TRUE)) stop('Install/load ncdf4 first.')
  root <- Sys.getenv('HEATWAVE_PROJECT', '.')
  base <- file.path(root, 'EHF_corrected_v2_output')
  out <- file.path(base, 'QC_independent_R', format(Sys.time(), '%Y%m%d_%H%M%S'))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE, na = '')
  metrics <- c('HWN_EHF','HWF_EHF','HWD_EHF','HWM_EHF','HWA_EHF','HWN_start_EHF')
  checks <- list(); ranges <- list(); extremes <- list(); sample_checks <- list()
  add <- function(scope, test, failures) {
    checks[[length(checks)+1L]] <<- data.frame(scope=scope, test=test, failures=as.integer(failures))
  }
  both <- function(a,b) is.finite(a) & is.finite(b)
  differences <- function(a,b,atol=1e-5,rtol=1e-5) {
    ok <- both(a,b)
    missing <- sum(is.finite(a) != is.finite(b))
    data.frame(paired=sum(ok), missing_mismatch=missing,
      value_mismatch=sum(abs(a[ok]-b[ok]) > atol+rtol*abs(b[ok])),
      max_abs_difference=if(any(ok)) max(abs(a[ok]-b[ok])) else NA_real_)
  }
  annual_paths <- setNames(file.path(base,paste0('EHF_corrected_yearly_',c('calendar','summer'),'.nc')),c('calendar','summer'))
  if (!all(file.exists(annual_paths))) stop('Missing annual outputs: ',paste(annual_paths[!file.exists(annual_paths)],collapse=', '))
  sample_path <- file.path(base,'sample_QC','sample_metrics.csv')
  if (!file.exists(sample_path)) stop('Required sample table missing: ',sample_path)
  sample <- read.csv(sample_path,stringsAsFactors=FALSE)
  grid <- NULL
  for (window in names(annual_paths)) {
    message('Annual audit: ',window)
    nc <- ncdf4::nc_open(annual_paths[[window]])
    tryCatch({
      lon <- ncdf4::ncvar_get(nc,'lon'); lat <- ncdf4::ncvar_get(nc,'lat'); years <- ncdf4::ncvar_get(nc,'year')
      if (is.null(grid)) grid <- list(lon=lon,lat=lat,years=years) else {
        stopifnot(isTRUE(all.equal(lon,grid$lon)),isTRUE(all.equal(lat,grid$lat)),identical(years,grid$years))
      }
      stopifnot(identical(as.integer(years),1960:2024),all(diff(lon)>0),all(diff(lat)<0))
      dims <- vapply(nc$var[['HWF_EHF']]$dim,function(d) d$name,character(1))
      stopifnot(identical(unname(dims),c('lon','lat','time')))
      cap <- if(window=='calendar') matrix(365,length(lon),length(lat)) else
        matrix(rep(ifelse(lat>0,153,151),each=length(lon)),length(lon),length(lat))
      reference <- NULL
      for (k in seq_along(years)) {
        z <- lapply(c(metrics,'valid_days'),function(v) ncdf4::ncvar_get(nc,v,start=c(1,1,k),count=c(-1,-1,1)))
        names(z) <- c(metrics,'valid_days')
        scope <- paste(window,years[k])
        known <- is.finite(z$HWF_EHF); noevent <- known & z$HWF_EHF==0; event <- known & z$HWF_EHF>0
        if(years[k]==1961) reference <- known
        add(scope,'HWF range',sum(known & (z$HWF_EHF<0 | z$HWF_EHF>cap),na.rm=TRUE))
        add(scope,'valid-day range',sum(!is.finite(z$valid_days) | z$valid_days<0 | z$valid_days>cap))
        add(scope,'metrics require full support',sum(known & z$valid_days!=cap,na.rm=TRUE))
        for(v in c('HWN_EHF','HWD_EHF')) add(scope,paste(v,'support equals HWF'),sum(is.finite(z[[v]])!=known))
        add(scope,'HWD exceeds HWF',sum(z$HWD_EHF>z$HWF_EHF,na.rm=TRUE))
        add(scope,'HWN exceeds HWF',sum(z$HWN_EHF>z$HWF_EHF,na.rm=TRUE))
        add(scope,'start count exceeds overlap count',sum(z$HWN_start_EHF>z$HWN_EHF,na.rm=TRUE))
        add(scope,'start count outside HWF support',sum(is.finite(z$HWN_start_EHF) & !known))
        add(scope,'nonzero counts/duration without events',sum(noevent & (z$HWN_EHF!=0 | z$HWD_EHF!=0 | z$HWN_start_EHF!=0),na.rm=TRUE))
        add(scope,'intensity present without event',sum(noevent & (is.finite(z$HWM_EHF)|is.finite(z$HWA_EHF))))
        add(scope,'intensity missing during event',sum(event & (!is.finite(z$HWM_EHF)|!is.finite(z$HWA_EHF))))
        add(scope,'event count or duration not positive',sum(event & (z$HWN_EHF<=0 | z$HWD_EHF<=0),na.rm=TRUE))
        add(scope,'HWA below HWM',sum(z$HWA_EHF+1e-5<z$HWM_EHF,na.rm=TRUE))
        for(v in metrics) {
          value <- z[[v]]; good <- is.finite(value)
          add(scope,paste(v,'negative'),sum(value[good]<0))
          if(v %in% c('HWN_EHF','HWF_EHF','HWD_EHF','HWN_start_EHF')) add(scope,paste(v,'noninteger'),sum(abs(value[good]-round(value[good]))>1e-6))
          ranges[[length(ranges)+1L]] <- data.frame(window=window,year=years[k],metric=v,
            valid_cells=sum(good),zero_cells=sum(value[good]==0),minimum=if(any(good)) min(value[good]) else NA_real_,
            maximum=if(any(good)) max(value[good]) else NA_real_)
        }
        if(years[k]>=1961 && years[k]<=2023) add(scope,'mask differs from 1961',sum(known!=reference))
        # Highest five cells in selected years; values are observations, not outlier exclusions.
        if(years[k] %in% c(1966,2019,2023,2024)) {
          rank <- head(order(as.vector(z$HWF_EHF),decreasing=TRUE,na.last=NA),5)
          ij <- arrayInd(rank,dim(z$HWF_EHF))
          extremes[[length(extremes)+1L]] <- data.frame(window=window,year=years[k],rank=seq_along(rank),
            ix=ij[,1],iy=ij[,2],lon=lon[ij[,1]],lat=lat[ij[,2]],HWF=z$HWF_EHF[rank],HWD=z$HWD_EHF[rank])
          png(file.path(out,paste0('HWF_',window,'_',years[k],'.png')),width=1400,height=1000,res=140)
          tryCatch({
            image(lon,rev(lat),z$HWF_EHF[,rev(seq_along(lat))],col=hcl.colors(64,'YlOrRd',rev=TRUE),
              zlim=c(0,if(window=='calendar')365 else 153),xlab='Longitude',ylab='Latitude',
              main=paste('HWF',window,years[k],'(days; missing cells blank)'),asp=1)
            points(lon[ij[,1]],lat[ij[,2]],pch=4,col='blue')
          },finally=dev.off())
        }
      }
      # All years and metrics at the eight sample locations: merge/rounding verification.
      sub <- sample[sample$window==window,]
      for(location in unique(sub$location)) {
        s <- sub[sub$location==location,]; s <- s[match(years,s$year),]
        ix <- which.min(abs(lon-s$lon[1]));iy <- which.min(abs(lat-s$lat[1]))
        for(v in c(metrics,'valid_days')) {
          value <- as.vector(ncdf4::ncvar_get(nc,v,start=c(ix,iy,1),count=c(1,1,-1)))
          d <- differences(value,s[[v]])
          sample_checks[[length(sample_checks)+1L]] <- cbind(data.frame(window=window,location=location,metric=v),d)
        }
      }
    },finally=ncdf4::nc_close(nc))
  }
  save_table(do.call(rbind,checks),'annual_invariant_checks.csv')
  save_table(do.call(rbind,ranges),'annual_metric_ranges.csv')
  extreme <- do.call(rbind,extremes);save_table(extreme,'high_HWF_locations.csv')
  save_table(do.call(rbind,sample_checks),'merged_vs_sample.csv')

  # An independent implementation of the declared algorithm, using R quantile
  # type=8 and direct window means (no Python code or cumulative-sum arithmetic).
  reconstruct <- function(tmean,years,doy) {
    baseline <- years>=1960 & years<=1990
    stopifnot(sum(baseline)==31*365)
    threshold <- vapply(0:364,function(day) {
      distance <- (doy-day+182)%%365-182
      x <- tmean[baseline & abs(distance)<=7]
      if(sum(is.finite(x))<ceiling(.9*465)) return(NA_real_)
      unname(quantile(x[is.finite(x)],.9,type=8))
    },numeric(1))
    ehf <- rep(NA_real_,length(tmean))
    for(i in 33:length(tmean)) {
      if(!all(is.finite(tmean[(i-32):i]))) next
      m3 <- mean(tmean[(i-2):i]);m30 <- mean(tmean[(i-32):(i-3)])
      sig <- m3-threshold[doy[i]+1L]
      if(!is.finite(sig)) next
      if(abs(sig)<1e-8) sig <- 0
      ehf[i] <- max(0,sig*max(1,m3-m30))
    }
    positive <- is.finite(ehf) & ehf>0
    rr <- rle(positive);ends <- cumsum(rr$lengths);starts <- ends-rr$lengths+1L
    event <- ifelse(is.finite(ehf),0,NA_real_)
    for(r in which(rr$values)) {
      a <- starts[r];b <- ends[r]
      if(b-a+1L>=3) event[a:b] <- 1 else if(a==1 || b==length(ehf) || !is.finite(ehf[a-1L]) || !is.finite(ehf[b+1L])) event[a:b] <- NA_real_
    }
    list(threshold=threshold,EHF=ehf,event=event)
  }
  aggregate_R <- function(ehf,event,start,end) {
    ans <- setNames(rep(NA_real_,6),metrics)
    if(end>length(event)) return(ans)
    ind <- start:end
    if(!all(is.finite(ehf[ind]) & is.finite(event[ind]))) return(ans)
    flag <- event[ind]==1;rr <- rle(flag)
    finish <- cumsum(rr$lengths);begin <- finish-rr$lengths+1L
    which_event <- which(rr$values)
    ans[c(1,2,3,6)] <- c(length(which_event),sum(flag),if(length(which_event))max(rr$lengths[which_event]) else 0,0)
    if(!length(which_event)) return(ans)
    avg <- peak <- numeric(length(which_event));true_starts <- 0;known_starts <- TRUE
    for(j in seq_along(which_event)) {
      r <- which_event[j];a <- start+begin[r]-1L;b <- start+finish[r]-1L
      avg[j] <- mean(ehf[a:b]);peak[j] <- max(ehf[a:b])
      if(a==1 || !is.finite(event[a-1L]))known_starts <- FALSE else if(event[a-1L]==0)true_starts <- true_starts+1
    }
    ans[4:5] <- c(mean(avg),peak[which.max(avg)])
    ans[6] <- if(known_starts)true_starts else NA_real_
    ans
  }
  # Pure arithmetic regression: constant input should produce no heatwave events.
  test_t <- rep(20,31*365);test_y <- rep(1960:1990,each=365);test_d <- rep(0:364,31)
  test <- reconstruct(test_t,test_y,test_d)
  stopifnot(all(test$threshold==20),all(test$EHF[33:length(test_t)]==0),sum(test$event,na.rm=TRUE)==0)
  rm(test_t,test_y,test_d,test)

  message('Independent point reconstruction from original temperatures')
  source <- file.path(root,'Data','Temperature','Africa_Temp.nc')
  nc <- ncdf4::nc_open(source)
  independent <- list(); audits <- list(); aspect_checks <- list()
  tryCatch({
    t <- ncdf4::ncvar_get(nc,'time')
    stopifnot(all(diff(t)==1),ncdf4::ncatt_get(nc,'time','units')$value=='days since 1960-01-01')
    date <- as.Date(t,origin='1960-01-01');keep <- format(date,'%m-%d')!='02-29'
    years <- as.integer(format(date[keep],'%Y'));doy <- rep(0:364,length(unique(years)))
    stopifnot(length(years)==length(doy))
    lon <- ncdf4::ncvar_get(nc,'lon');lat <- ncdf4::ncvar_get(nc,'lat')
    stopifnot(isTRUE(all.equal(lon,grid$lon)),isTRUE(all.equal(lat,grid$lat)))
    points <- unique(sample[,c('location','lon','lat')])
    # Add a maximum-HWF 1966 site and a modern high-HWF site.
    selected <- extreme[extreme$window=='calendar' & extreme$year %in% c(1966,2023) & extreme$rank==1,]
    points <- rbind(points,data.frame(location=paste0('maximum_',selected$year),lon=selected$lon,lat=selected$lat))
    for(j in seq_len(nrow(points))) {
      p <- points[j,];ix <- which.min(abs(lon-p$lon));iy <- which.min(abs(lat-p$lat))
      message('Reconstructing ',p$location,' at ',round(lon[ix],3),', ',round(lat[iy],3))
      lo <- as.vector(ncdf4::ncvar_get(nc,'tmin',start=c(ix,iy,1),count=c(1,1,-1)))
      hi <- as.vector(ncdf4::ncvar_get(nc,'tmax',start=c(ix,iy,1),count=c(1,1,-1)))
      stopifnot(ncdf4::ncatt_get(nc,'tmin','units')$value=='K',ncdf4::ncatt_get(nc,'tmax','units')$value=='K')
      stopifnot(!any(lo>hi,na.rm=TRUE))
      tm <- ((lo+hi)/2-273.15)[keep];calc <- reconstruct(tm,years,doy)
      rowpath <- file.path(base,'rows',sprintf('row_%04d.nc',iy-1L))
      rownc <- ncdf4::nc_open(rowpath)
      tryCatch({
        stopifnot(abs(ncdf4::ncatt_get(rownc,0,'latitude')$value-lat[iy])<1e-8)
        rowlon <- ncdf4::ncvar_get(rownc,'lon');stopifnot(isTRUE(all.equal(rowlon,lon)))
        for(v in c('EHF','event','t90pct')) {
          expected <- calc[[switch(v,EHF='EHF',event='event',t90pct='threshold')]]
          # Python row dimensions (time,lon) / (day,lon) appear reversed in ncdf4.
          stored <- as.vector(ncdf4::ncvar_get(rownc,v,start=c(ix,1),count=c(1,-1)))
          stopifnot(length(stored)==length(expected))
          d <- differences(stored,expected,atol=if(v=='event')0 else 1e-5,rtol=if(v=='event')0 else 1e-5)
          independent[[length(independent)+1L]] <- cbind(data.frame(location=p$location,lon=lon[ix],lat=lat[iy],variable=v),d)
        }
      },finally=ncdf4::nc_close(rownc))
      target_year <- if(grepl('1966',p$location))1966 else 2023
      select <- years==target_year
      d <- data.frame(location=p$location,lon=lon[ix],lat=lat[iy],year=years[select],
        day_of_year=doy[select]+1L,tmean_C=tm[select],t90_C=calc$threshold[doy[select]+1L],
        EHF=calc$EHF[select],event=calc$event[select])
      save_table(d,paste0('daily_',p$location,'_',target_year,'.csv'))
      # Independent event-day totals against the merged calendar output.
      for(y in c(1961,1966,2023)) {
        use <- years==y;e <- calc$event[use]
        ncal <- ncdf4::nc_open(annual_paths[['calendar']])
        stored <- tryCatch(as.vector(ncdf4::ncvar_get(ncal,'HWF_EHF',start=c(ix,iy,match(y,grid$years)),count=c(1,1,1))),finally=ncdf4::nc_close(ncal))
        value <- if(all(is.finite(e)))sum(e) else NA_real_
        audits[[length(audits)+1L]] <- cbind(data.frame(location=p$location,year=y,R_HWF=value,stored_HWF=stored),differences(stored,value,0,0))
      }
      for(window in names(annual_paths)) {
        merged_nc <- ncdf4::nc_open(annual_paths[[window]])
        tryCatch({
          for(y in c(1961,1966,2023)) {
            first <- which(years==y)[1]
            bounds <- if(window=='calendar')c(first,first+364L) else if(lat[iy]>0)c(first+120L,first+272L) else c(first+304L,first+454L)
            expected <- aggregate_R(calc$EHF,calc$event,bounds[1],bounds[2])
            for(v in metrics) {
              stored <- as.vector(ncdf4::ncvar_get(merged_nc,v,start=c(ix,iy,match(y,grid$years)),count=c(1,1,1)))
              aspect_checks[[length(aspect_checks)+1L]] <- cbind(data.frame(location=p$location,window=window,year=y,metric=v,R_value=unname(expected[v]),stored_value=stored),differences(stored,expected[v]))
            }
          }
        },finally=ncdf4::nc_close(merged_nc))
      }
    }
  },finally=ncdf4::nc_close(nc))
  independent <- do.call(rbind,independent);audits <- do.call(rbind,audits)
  aspect_checks <- do.call(rbind,aspect_checks)
  save_table(aspect_checks,'independent_annual_metrics.csv')
  save_table(independent,'independent_daily_comparison.csv')
  save_table(audits,'independent_HWF_comparison.csv')
  summary_checks <- do.call(rbind,checks);merged <- do.call(rbind,sample_checks)
  passed <- sum(summary_checks$failures)==0 &&
    sum(merged$missing_mismatch+merged$value_mismatch)==0 &&
    sum(independent$missing_mismatch+independent$value_mismatch)==0 &&
    sum(audits$missing_mismatch+audits$value_mismatch)==0 &&
    sum(aspect_checks$missing_mismatch+aspect_checks$value_mismatch)==0
  capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
  writeLines(c(paste('Audit completed:',Sys.time()),paste('All programmed comparisons passed:',passed),
    'This verifies implementation consistency and selected-point reconstruction, not all daily cells.',
    'Review high-HWF daily sequences/maps and intensity support before inference.',
    'Primary comparative trend period: 1961-2023. Preserve 2024 for boundary sensitivity.'),file.path(out,'audit_status.txt'))
  print(independent,row.names=FALSE)
  message('Audit outputs: ',out)
  message('All programmed comparisons passed: ',passed)
  if(!passed)warning('Audit found discrepancies; inspect output tables before proceeding.')
  invisible(list(output_directory=out,passed=passed))
}

result_ehf_audit <- run_ehf_audit()
