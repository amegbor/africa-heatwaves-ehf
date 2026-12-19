# Supplementary tables and TIFF figures; source after stage 52 completes.
(function() {
  of<-unlist(lapply(sys.frames(),function(f)if(!is.null(f$ofile))f$ofile else NULL))
  here<-if(length(of))dirname(normalizePath(tail(of,1),mustWork=TRUE)) else Sys.getenv('DEMOG_SCRIPTS',getwd())
  source(file.path(here,'50_demographic_helpers.R'),local=TRUE)
  wpd_need(c('data.table','ggplot2','jsonlite'));library(data.table);library(ggplot2)
  cfg<-wpd_config();receipt<-file.path(cfg$out,'RUN_COMPLETE.json')
  if(!file.exists(receipt))stop('Stage 52 has not completed successfully')
  done<-jsonlite::fromJSON(receipt)
  age<-fread(file.path(cfg$out,'age_sex_exposure_annual.csv'))
  out<-file.path(cfg$out,'manuscript_items');dir.create(out,showWarnings=FALSE)
  period<-Sys.getenv('DEMOG_CLIMATE_PERIOD','1961_1990')
  if(!period %in% c('1961_1990','1991_2020'))stop('Invalid DEMOG_CLIMATE_PERIOD')
  rankfile<-file.path(cfg$main,'summaries','calendar_HWF_EHF_climate_rankings.csv')
  if(!file.exists(rankfile))stop('Stage-19 zone support file missing: ',rankfile)
  support<-fread(rankfile)
  support<-support[climate_period==period & wpd_selected(support_screen)]
  if(!nrow(support))stop('No supported zones in ',rankfile)
  classes<-c('Af','Am','Aw','BWh','BWk','BSh','BSk','Csa','Csb','Csc','Cwa','Cwb','Cwc','Cfa','Cfb','Cfc','Dsa','Dsb','Dsc','Dsd','Dwa','Dwb','Dwc','Dwd','Dfa','Dfb','Dfc','Dfd','ET','EF')
  zones<-classes[classes %in% support$group_name]
  latest<-max(done$age_years);first<-min(done$age_years)
  priority<-function(d)d[(group %in% c('under5','age65plus') & sex=='both') |
                            (group=='women15_49' & sex=='female') |
                            (group=='all_ages_benchmark' & sex=='both')]
  labels<-c(under5='Children aged 0–4',age65plus='Adults aged ≥65',women15_49='Women aged 15–49',
            all_ages_benchmark='All-age population',age5_14='Ages 5–14',age15_64='Ages 15–64')
  a<-age[iso3=='COVERED_AFRICA']
  t<-priority(a[year==latest & (level=='covered_Africa' | (level=='climate_zone' & climate_period==period & kg_class %in% zones))])
  wpd_write(t,file.path(out,paste0('Table_age_sex_exposure_',latest,'_',period,'.csv')))
  wpd_write(a,file.path(out,'Source_data_age_sex_all_years.csv'))
  # Endpoint differences, not inferred long-term trends from a short demographic series.
  keys<-c('level','climate_period','kg_code','kg_class','group','sex')
  p<-merge(a[year==first,c(keys,'weighted_HWF','person_days','count_with_valid_heat'),with=FALSE],
           a[year==latest,c(keys,'weighted_HWF','person_days','count_with_valid_heat'),with=FALSE],
           by=keys,suffixes=c('_first','_last'))
  p[,`:=`(first_year=first,last_year=latest,HWF_change=weighted_HWF_last-weighted_HWF_first,
          person_days_change=person_days_last-person_days_first)]
  wpd_write(p,file.path(out,'Table_age_sex_endpoint_changes.csv'))
  colors<-c(under5='#0072B2',age65plus='#D55E00',women15_49='#009E73',all_ages_benchmark='#444444')
  theme_pub<-theme_classic(base_size=8,base_family=Sys.getenv('DEMOG_FONT','sans'))+
    theme(legend.position='bottom',legend.title=element_blank(),plot.title=element_text(face='bold',size=9),
          axis.text=element_text(colour='black'),strip.background=element_blank(),strip.text=element_text(face='bold'))
  dpi<-as.integer(Sys.getenv('DEMOG_DPI','600'))
  save_figure<-function(g,name,height) {
    ggsave(file.path(out,paste0(name,'.tiff')),g,width=183,height=height,units='mm',dpi=dpi,
           device='tiff',compression='lzw',bg='white')
    ggsave(file.path(out,paste0(name,'.png')),g,width=183,height=height,units='mm',dpi=150,bg='white')
    if(tolower(Sys.getenv('DEMOG_PDF','true'))=='true')
      ggsave(file.path(out,paste0(name,'.pdf')),g,width=183,height=height,units='mm',device=grDevices::cairo_pdf,bg='white')
  }
  timeline<-priority(a[level=='covered_Africa'])
  timeline[,group:=factor(group,levels=names(colors))]
  g<-ggplot(timeline,aes(year,weighted_HWF,colour=group,group=group))+
    geom_line(linewidth=0.65)+geom_point(size=1.2)+
    scale_colour_manual(values=colors,labels=labels[names(colors)])+
    scale_x_continuous(breaks=sort(unique(c(first,seq(first,latest,by=2),latest))))+
    labs(x=NULL,y='Population-weighted heatwave days per resident',
      title='Residential heatwave exposure by population group',
      subtitle=paste(length(done$age_countries),'countries; WorldPop Global2; calendar-year HWF'))+theme_pub
  save_figure(g,'Fig_demographic_exposure_time_series',105)
  z<-priority(a[level=='climate_zone' & climate_period==period & year==latest & kg_class %in% zones])
  z<-z[group!='all_ages_benchmark']
  z[,kg_class:=factor(kg_class,levels=rev(zones))]
  z[,group_label:=factor(labels[group],levels=labels[c('under5','age65plus','women15_49')])]
  g<-ggplot(z,aes(HWF_difference_vs_all_ages,kg_class,colour=group))+
    geom_vline(xintercept=0,colour='grey65',linewidth=0.4)+geom_point(size=2)+
    facet_wrap(~group_label,nrow=1)+scale_colour_manual(values=colors,guide='none')+
    labs(x='Difference from all-age exposure (heatwave days per resident)',y=NULL,
      title=paste('Population-group contrasts by climatic zone,',latest),
      subtitle=paste('Fixed',gsub('_','–',period),'zones; stage-19 support screen'))+theme_pub
  save_figure(g,paste0('Fig_demographic_zone_contrasts_',period),max(95,45+length(zones)*4))
  sx<-a[level=='covered_Africa' & group %in% c('under5','age5_14','age15_64','age65plus') & sex %in% c('female','male')]
  sx[,group_label:=factor(labels[group],levels=labels[c('under5','age5_14','age15_64','age65plus')])]
  g<-ggplot(sx,aes(year,weighted_HWF,colour=sex,group=sex))+geom_line(linewidth=0.6)+
    geom_point(size=1)+facet_wrap(~group_label,ncol=2)+
    scale_colour_manual(values=c(female='#882255',male='#117733'),labels=c(female='Female',male='Male'))+
    labs(x=NULL,y='Population-weighted heatwave days per resident',title='Female–male comparisons within age groups')+theme_pub
  save_figure(g,'Fig_age_specific_sex_comparison',135)
  pregnancy_note<-'Pregnancy analysis was not produced in this run.'
  if(isTRUE(done$pregnancy_written)) {
    pr<-fread(file.path(cfg$out,'pregnancy_weighted_exposure_snapshots.csv'))
    pr<-pr[iso3=='COVERED_AFRICA']
    wpd_write(pr,file.path(out,'Table_pregnancy_weighted_exposure.csv'))
    q<-pr[level=='climate_zone' & climate_period==period & kg_class %in% zones]
    q[,kg_class:=factor(kg_class,levels=rev(zones))]
    q[,year_label:=factor(year)]
    g<-ggplot(q,aes(weighted_HWF,kg_class,colour=year_label))+
      geom_point(size=1.8,position=position_dodge(width=0.5))+
      scale_colour_viridis_d(option='D',begin=0.1,end=0.8)+
      labs(x='Pregnancy-weighted annual heatwave days',y=NULL,
        title='Heatwave conditions at estimated pregnancy residential locations',
        subtitle=paste(length(done$pregnancy_countries),'countries; separate WorldPop pregnancy estimates'))+theme_pub
    save_figure(g,paste0('Fig_pregnancy_weighted_HWF_',period),max(95,45+length(zones)*4))
    pregnancy_note<-paste('Pregnancy figure: snapshots at',paste(done$pregnancy_years,collapse=', '),
      'using WorldPop version 3. Points are pregnancy-weighted annual HWF, not observed exposure during pregnancy; no gestational timing is available. Country scope differs from the age-sex analysis and is reported separately.')
  }
  writeLines(c('Draft supplementary figure notes',
    paste('Age-sex figures use',length(done$age_countries),'countries with all required inputs in',first,'to',latest,'.'),
    'HWF is the count of calendar-year heatwave days from EHF v3 (1971–2000 threshold baseline).',
    'Population-weighted HWF = sum(population × HWF) / population with valid heat. No personal exposure, health effect or short-series trend inference is made.',
    'Zone contrasts show the difference between each group’s weighted HWF and the matching-year all-age total-population benchmark, in the same zone and covered country set.',
    'Women aged 15–49 is an overlapping population group, not a pregnancy proxy. Zero-count/undefined comparisons remain missing.',
    'The four non-overlapping age categories are 0–4, 5–14, 15–64 and ≥65. Female/male labels follow WorldPop.',
    'Supported zones follow the existing stage-19 HWF support screen; all zone results, including unclassified cells, remain in source tables.',
    'Lines connect annual modelled population-weighted values. These figures contain no confidence intervals or significance tests.',pregnancy_note),
    file.path(out,'Figure_caption_notes.txt'))
  message('53 complete: ',out)
})()
