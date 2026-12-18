script_dir<-Sys.getenv('EHF_TREND_SCRIPTS',file.path(Sys.getenv('HEATWAVE_PROJECT','/scratch/pma311/Heatwave_SSA'),'Africa_corrected_trends_v2'))
source(file.path(script_dir,'01_config_helpers.R'))
need(c('ncdf4','data.table'))
cells<-data.table::fread(file.path(OUT,'spatial','Africa_cells.csv'))
weights<-data.table::fread(file.path(OUT,'spatial','country_cell_weights.csv'))
groups<-list()
add_group<-function(type,id,name,period,cell,w) {
  groups[[length(groups)+1L]]<<-list(type=type,id=as.character(id),name=as.character(name),climate_period=period,
    rows=match(cell,cells$cell),weights=w,total_km2=sum(w))
}
add_group('Africa','Africa','Africa','none',cells$cell,cells$Africa_km2)
for(code in unique(weights$country_code)) {
  w<-weights[weights$country_code==code,]
  add_group('country',code,w$country_name[1],'none',w$cell,w$weight_km2)
}
for(period in c('1961_1990','1991_2020'))for(code in unique(cells[[paste0('kg_',period)]])) {
  use<-if(is.na(code))is.na(cells[[paste0('kg_',period)]]) else !is.na(cells[[paste0('kg_',period)]]) & cells[[paste0('kg_',period)]]==code
  name<-if(is.na(code))'Unclassified' else legend_kg$class[match(code,legend_kg$code)]
  add_group('climate',if(is.na(code))'NA' else code,name,period,cells$cell[use],cells$Africa_km2[use])
}
for(window in WINDOWS)for(metric in SELECT_METRICS) {
  message('Summarizing ',window,' / ',metric)
  years<-ALL_YEARS;Y<-read_metric(window,metric,years,cells$cell)
  annual<-list();trends<-list();matched<-list();ranks<-list()
  for(g in groups) {
    stopifnot(!anyNA(g$rows));yy<-Y[g$rows,,drop=FALSE];valid<-is.finite(yy)
    denominator<-colSums(valid*g$weights)
    clean<-yy;clean[!valid]<-0
    value<-colSums(clean*g$weights)/denominator;value[denominator==0]<-NA_real_
    meta<-data.frame(group_type=g$type,group_id=g$id,group_name=g$name,climate_period=g$climate_period)
    annual[[length(annual)+1L]]<-cbind(meta,data.frame(year=years,window=window,metric=metric,mean=value,
      valid_km2=denominator,total_km2=g$total_km2,valid_fraction=denominator/g$total_km2,
      group_cells=length(g$rows),valid_cells=colSums(valid)))
    for(p in names(PERIODS)) {
      use<-years %in% PERIODS[[p]]
      tt<-as.data.frame(as.list(trend(value[use],years[use])))
      trends[[length(trends)+1L]]<-cbind(meta,data.frame(window=window,metric=metric,period=p),tt)
    }
    # Same cells and weights in both decades; especially relevant to HWM/HWA.
    a<-yy[,years %in% EARLY_DECADE,drop=FALSE];b<-yy[,years %in% 2014:2023,drop=FALSE]
    na<-rowSums(is.finite(a));nb<-rowSums(is.finite(b));am<-rowMeans(a,na.rm=TRUE);bm<-rowMeans(b,na.rm=TRUE)
    for(minimum in c(5L,8L,10L)) {
      use<-na>=minimum & nb>=minimum & is.finite(am)&is.finite(bm)
      den<-sum(g$weights[use]);first<-last<-NA_real_
      if(den>0){first<-sum(am[use]*g$weights[use])/den;last<-sum(bm[use]*g$weights[use])/den}
      matched[[length(matched)+1L]]<-cbind(meta,data.frame(window=window,metric=metric,min_years_per_decade=minimum,
        cells=sum(use),matched_km2=den,group_km2=g$total_km2,area_fraction=den/g$total_km2,
        early_decade=paste0(min(EARLY_DECADE),'-',max(EARLY_DECADE)),mean_early_decade=first,mean_2014_2023=last,difference=last-first))
    }
    if(g$type=='climate') {
      recent<-value[years %in% 2014:2023];nv<-sum(is.finite(recent))
      ranks[[length(ranks)+1L]]<-cbind(meta,data.frame(window=window,metric=metric,cells=length(g$rows),area_km2=g$total_km2,
        years_available=nv,mean_2014_2023=if(nv==10)mean(recent) else NA_real_,
        mean_valid_fraction=mean((denominator/g$total_km2)[years %in% 2014:2023]),
        support_screen=length(g$rows)>=30 && nv==10 && g$id!='NA'))
    }
  }
  annual<-data.table::rbindlist(annual);trends<-data.table::rbindlist(trends)
  # Separate families: Africa, countries, and each fixed climate map, per period/metric/window/lag.
  for(h in LAGS) {
    pcol<-paste0('p',h);qcol<-paste0('qBH',h)
    trends[,(qcol):={p<-get(pcol);q<-rep(NA_real_,length(p));ok<-is.finite(p);q[ok]<-p.adjust(p[ok],'BH');q},by=list(group_type,climate_period,period)]
  }
  ranks<-data.table::rbindlist(ranks)
  ranks[,rank_recent:=NA_integer_]
  ranks[support_screen==TRUE,rank_recent:=as.integer(rank(-mean_2014_2023,ties.method='min')),by=climate_period]
  stem<-paste(window,metric,sep='_')
  write_csv(annual,file.path(OUT,'summaries',paste0(stem,'_annual_series.csv')))
  write_csv(trends,file.path(OUT,'summaries',paste0(stem,'_aggregate_trends.csv')))
  write_csv(data.table::rbindlist(matched),file.path(OUT,'summaries',paste0(stem,'_matched_decades.csv')))
  write_csv(ranks,file.path(OUT,'summaries',paste0(stem,'_climate_rankings.csv')))
  message('Saved summaries: ',stem)
  rm(Y);gc()
}
