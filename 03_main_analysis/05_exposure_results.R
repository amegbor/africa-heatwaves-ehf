# Reproduce final tables and figures on the HPC using completed stages 18,19,25.
(function() {
  if(!requireNamespace('data.table',quietly=TRUE))stop('Install data.table')
  library(data.table)
  root <- Sys.getenv('HEATWAVE_PROJECT','/scratch/pma311/Heatwave_SSA')
  project <- root
  run <- Sys.getenv('EHF_RUN', 'v3'); if (!run %in% c('v2', 'v3')) stop("EHF_RUN must be 'v2' or 'v3'")
  analysis_dir <- Sys.getenv('EHF_ANALYSIS_DIR', file.path(project, if (run == 'v3') 'Analysis_Africa_v3' else 'Analysis_Africa_corrected_v2'))
  calendar_nc <- file.path(Sys.getenv('EHF_INPUT_DIR', file.path(project, if (run == 'v3') 'EHF_v3_output' else 'EHF_corrected_v2_output')),
    if (run == 'v3') 'EHF_yearly_calendar.nc' else 'EHF_corrected_yearly_calendar.nc')
  message('EHF run ', run, ': ', calendar_nc, ' -> ', analysis_dir)
  analysis <- analysis_dir
  input <- file.path(analysis,'population_exposure')
  out <- file.path(analysis,'final_synthesis')
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  a <- fread(file.path(input,'exposure_covered_Africa.csv'))
  c <- fread(file.path(input,'exposure_climate_covered_Africa.csv'))
  u <- fread(file.path(input,'exposure_urbanisation_covered_Africa.csv'))
  coverage <- fread(file.path(input,'population_coverage.csv'))
  fit <- function(y,t) {
    ok<-is.finite(y)&is.finite(t);y<-y[ok];t<-t[ok];o<-order(t);y<-y[o];t<-t[o];n<-length(y)
    if(n<3||anyDuplicated(t))stop('Insufficient or duplicate years')
    pair<-combn(n,2);sen<-10*median((y[pair[2,]]-y[pair[1,]])/(t[pair[2,]]-t[pair[1,]]))
    x<-t-mean(t);sxx<-sum(x*x);b<-sum(x*(y-mean(y)))/sxx;e<-y-mean(y)-b*x
    r<-list(n=n,start_year=min(t),end_year=max(t),sen_decade=sen,ols_decade=10*b,
      inference=if(n>=20)'OLS-HAC asymptotic; >=20 years' else 'Descriptive only; <20 years')
    for(h in c(1L,3L,5L)) {
      se<-p<-NA_real_
      if(n>=20) {
        score<-x*e;meat<-sum(score^2)
        for(k in seq_len(h)){j<-match(t+k,t);use<-!is.na(j)
          meat<-meat+2*(1-k/(h+1))*sum(score[use]*score[j[use]])}
        se<-10*sqrt(max(0,(n/(n-2))*meat/sxx^2))
        p<-if(se>0)2*pnorm(-abs(10*b/se)) else if(abs(b)<1e-12)1 else 0
      }
      r[[paste0('se',h)]]<-se;r[[paste0('p',h)]]<-p
    }
    r$ols_low3<-r$ols_decade-1.96*r$se3;r$ols_high3<-r$ols_decade+1.96*r$se3
    r
  }
  measures<-c('person_days','population_weighted_HWF','exposed_people','population_assigned')
  tables<-list(); endpoints<-list()
  for(prod in unique(a$product))for(v in measures) {
    x<-a[product==prod][order(year)];scale<-if(v=='person_days')1e9 else if(v=='population_weighted_HWF')1 else 1e6
    r<-as.data.table(fit(x[[v]]/scale,x$year));r[,`:=`(product=prod,measure=v,
      units=if(v=='person_days')'billion person-days/decade' else if(v=='population_weighted_HWF')'days/decade' else 'million people/decade')]
    tables[[length(tables)+1L]]<-r
    endpoints[[length(endpoints)+1L]]<-data.table(product=prod,measure=v,start_year=x$year[1],end_year=tail(x$year,1),
      start_value=x[[v]][1],end_value=tail(x[[v]],1),percent_change=100*(tail(x[[v]],1)/x[[v]][1]-1))
  }
  trends<-rbindlist(tables)
  # Family: four continental exposure measures within each population release.
  for(h in c(1,3,5))trends[,(paste0('qBH',h)):=p.adjust(get(paste0('p',h)),'BH'),by=product]
  fwrite(trends,file.path(out,'Table_exposure_trends.csv'))
  fwrite(rbindlist(endpoints),file.path(out,'Table_endpoint_changes.csv'))
  cv<-coverage[,.(source_population=sum(source_population),assigned_population=sum(assigned_population),
    outside_domain_population=sum(outside_domain_population),country_territory_count=uniqueN(iso3)),by=.(product,year)]
  cv[,population_coverage_pct:=100*assigned_population/source_population]
  fwrite(cv,file.path(out,'Table_population_coverage.csv'))
  # Stage 19 support screens are reused to avoid ranking tiny climatic classes.
  ranks<-list.files(analysis,pattern='^calendar_HWF_EHF_climate_rankings[.]csv$',recursive=TRUE,full.names=TRUE)
  if(length(ranks)!=1)stop('Expected one stage-19 HWF climate ranking CSV')
  support<-fread(ranks)
  support[,support_screen:=tolower(as.character(support_screen))%in%c('true','1')]
  codes<-as.integer(support[climate_period=='1961_1990' & support_screen,get('group_id')])
  kg<-c('Af','Am','Aw','BWh','BWk','BSh','BSk','Csa','Csb','Csc','Cwa','Cwb','Cwc','Cfa','Cfb','Cfc','Dsa','Dsb','Dsc','Dsd','Dwa','Dwb','Dwc','Dwd','Dfa','Dfb','Dfc','Dfd','ET','EF')
  climate<-c[product=='Population_Global2_R2025A_1km' & climate_period=='1961_1990' & kg_code%in%codes,
    .(years=.N,mean_annual_person_days_billion=mean(person_days)/1e9,
      mean_annual_population_weighted_HWF=mean(population_weighted_HWF),
      mean_annual_population_million=mean(population_assigned)/1e6),by=kg_code]
  climate[,class:=kg[kg_code]];setorder(climate,-mean_annual_person_days_billion)
  fwrite(climate,file.path(out,'Table_climate_exposure_2015_2023.csv'))
  fwrite(u[product=='Population_Global2_R2025A_1km'],file.path(out,'Table_urbanisation_annual.csv'))
  # Combined existing Africa trends from stage 19: do not refit the heat metrics.
  paths<-list.files(analysis,pattern='^calendar_HW[AFMND]_EHF_aggregate_trends[.]csv$',recursive=TRUE,full.names=TRUE)
  heat<-rbindlist(lapply(paths,fread),fill=TRUE)[group_type=='Africa']
  stopifnot(uniqueN(heat$metric)==5)
  heat[,`:=`(ols_low3=ols_decade-1.96*se3,ols_high3=ols_decade+1.96*se3)]
  heat[,qBH_across_five_metrics_lag3:=p.adjust(p3,'BH'),by=period]
  fwrite(heat,file.path(out,'Table_combined_heatwave_trends.csv'))
  overlap<-merge(a[product=='Population_Global1_UNadj_1km',.(year,HWF_Global1=population_weighted_HWF)],
    a[product=='Population_Global2_R2025A_1km',.(year,HWF_Global2=population_weighted_HWF)],by='year')
  overlap[,difference_days:=HWF_Global2-HWF_Global1]
  fwrite(overlap,file.path(out,'Table_population_release_overlap.csv'))
  render<-function(name,width,height,draw) {
    pdf(file.path(out,paste0(name,'.pdf')),width=width,height=height);tryCatch(draw(),finally=dev.off())
    tiff(file.path(out,paste0(name,'.tiff')),width=width,height=height,units='in',res=600,compression='lzw');tryCatch(draw(),finally=dev.off())
  }
  products<-unique(a$product);cols<-c('#176B87','#B64A32');labels<-c('Global1 (2000-2020)','Global2 (2015-2023)')
  render('Figure_1_population_exposure',10,9,function(){
    par(mfrow=c(3,1),mar=c(3.2,4.8,1.3,1),oma=c(0,0,2,0))
    for(v in c('population_assigned','person_days','population_weighted_HWF')){
      scale<-if(v=='population_weighted_HWF')1 else 1e9
      ylabel<-switch(v,population_assigned='Covered population (billions)',person_days='Person-days (billions)',population_weighted_HWF='Heatwave days per resident')
      plot(range(a$year),range(a[[v]]/scale),type='n',xlab='Year',ylab=ylabel,las=1)
      for(j in seq_along(products)){d<-a[product==products[j]][order(year)];lines(d$year,d[[v]]/scale,col=cols[j],lwd=2);points(d$year,d[[v]]/scale,col=cols[j],pch=16,cex=.6)}
      if(v=='population_assigned')legend('topleft',labels,col=cols,lty=1,lwd=2,bty='n')
    };mtext('Residential heatwave exposure in covered Africa',outer=TRUE,font=2)
  })
  render('Figure_2_climate_exposure',11,7,function(){
    par(mfrow=c(1,2),mar=c(4,4,3,1))
    d<-climate[order(mean_annual_person_days_billion)]
    barplot(d$mean_annual_person_days_billion,names.arg=d$class,horiz=TRUE,las=1,col='#176B87',border=NA,
      xlab='Mean annual person-days (billions)',main='Total exposure')
    d<-climate[order(mean_annual_population_weighted_HWF)]
    barplot(d$mean_annual_population_weighted_HWF,names.arg=d$class,horiz=TRUE,las=1,col='#9A573B',border=NA,
      xlab='Mean annual heatwave days per resident',main='Exposure per resident')
    mtext('2015-2023; Global2; fixed baseline climate zones',outer=TRUE,line=-1)
  })
  render('Figure_3_urbanisation_exposure',10,5,function(){
    d<-u[product=='Population_Global2_R2025A_1km' & urban_code%in%1:3]
    par(mar=c(4,5,3,1));plot(range(d$year),range(d$population_weighted_HWF),type='n',las=1,
      xlab='Year',ylab='Heatwave days per resident',main='Exposure by degree of urbanisation')
    colors<-c('#3D8251','#C28218','#7C4083')
    for(k in 1:3){b<-d[urban_code==k][order(year)];lines(b$year,b$population_weighted_HWF,col=colors[k],lwd=2);points(b$year,b$population_weighted_HWF,pch=16,col=colors[k])}
    legend('topleft',paste('L1 class',1:3),col=colors,lty=1,lwd=2,bty='n')
  })
  writeLines(c('Primary exposure series: Global1 2000-2020; Global2 2015-2023 reported separately.',
    'Sen slopes are descriptive. P values and normal-approximation 95% intervals refer to OLS slopes with Bartlett HAC, n/(n-2) correction.',
    'Lag 3 is primary; lags 1 and 5 are sensitivity analyses. Exposure BH family is four continental measures within each population release.',
    'No inferential P values or intervals are reported for the nine-year Global2 series; slopes are descriptive.',
    'Climate figure uses arithmetic mean of annual population-weighted HWF across 2015-2023, not pooled person-days/population.',
    'Zone support screen is reused from stage 19; ranking does not establish significant between-zone differences.',
    'Urban class trajectories use annual changing settlement membership; they are not fixed-cohort or urban heat island effects.',
    'Endpoint changes are descriptive and should not be reported as fitted trends.',
    'Population-weighted exposure combines changing heat with population redistribution; no climate-versus-demographic attribution is claimed.',
    'Covered Africa excludes unsupported locations. Person-days are residential exposure proxies, not illness counts.',
    'Combined heatwave table adds BH across five Africa-wide metrics separately for each reporting period.',
    'Global1/Global2 overlap is descriptive release sensitivity, not an independent replication of the climate hazard.'),file.path(out,'METHODS_final.txt'))
  message('26 complete: ',out)
})()
