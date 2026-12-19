# Synthetic integration test: no network and no project inputs are modified.
args<-commandArgs(trailingOnly=TRUE)
here<-if(length(args))normalizePath(args[1],mustWork=TRUE) else normalizePath(getwd())
source(file.path(here,'50_demographic_helpers.R'))
wpd_need(c('terra','ncdf4','data.table','jsonlite','ggplot2'));library(data.table)
for(p in list.files(here,pattern='[.]R$',full.names=TRUE))parse(p)
stopifnot(is.null(wpd_parse_age('gha_f_00_2015_CN_1km_R2025A_v1.tif')),
          wpd_parse_age('gha_f_00_2015_CN_1km_R2025A_UA_v1.tif')$age=='00',
          length(wpd_age_codes)==20L)
project<-tempfile('ehf_demographic_test_');dir.create(project)
Sys.setenv(HEATWAVE_PROJECT=project,DEMOG_AGE_YEARS='2015,2023',DEMOG_PREG_YEARS='2015,2020',
           DEMOG_PREGNANCY='true',DEMOG_DPI='100',DEMOG_PDF='false')
Sys.unsetenv(c('DEMOG_MAIN_ANALYSIS','DEMOG_OUT','DEMOG_REFERENCE_MANIFEST','DEMOG_ISO3','DEMOG_HEAT_FILE'))
cfg<-wpd_config()
dir.create(cfg$spatial,recursive=TRUE);dir.create(cfg$meta,recursive=TRUE)
dir.create(dirname(cfg$old_manifest),recursive=TRUE);dir.create(dirname(cfg$heat),recursive=TRUE)
template<-terra::rast(nrows=2,ncols=2,xmin=-0.05,xmax=0.15,ymin=-0.05,ymax=0.15,crs='EPSG:4326')
terra::values(template)<-NA_real_;terra::writeRaster(template,file.path(cfg$spatial,'template.tif'))
fwrite(data.table(cell=1:3,kg_1961_1990=c(1L,3L,NA),kg_1991_2020=c(3L,3L,NA)),file.path(cfg$spatial,'Africa_cells.csv'))
fwrite(data.table(product='Population_Global2_R2025A_1km',iso3=c('GHA','TGO','MDG'),year=2015,
 selected=TRUE,local_path='unused'),cfg$old_manifest)
dx<-ncdf4::ncdim_def('lon','degrees_east',c(0,0.1));dy<-ncdf4::ncdim_def('lat','degrees_north',c(0.1,0))
dt<-ncdf4::ncdim_def('time','years',c(2015,2020,2023))
v<-ncdf4::ncvar_def('HWF_EHF','days',list(dx,dy,dt),missval=-9999,prec='double')
yv<-ncdf4::ncvar_def('year','year',list(dt),missval=-9999,prec='integer')
nc<-ncdf4::nc_create(cfg$heat,list(v,yv))
z<-array(c(10,0,NA,40,20,5,15,NA,20,5,15,NA),dim=c(2,2,3))
ncdf4::ncvar_put(nc,'HWF_EHF',z);ncdf4::ncvar_put(nc,'year',c(2015,2020,2023))
ncdf4::ncatt_put(nc,0,'product_version','africa-ehf-v3.0');ncdf4::nc_close(nc)
src<-terra::rast(nrows=24,ncols=24,xmin=-0.05,xmax=0.15,ymin=-0.05,ymax=0.15,crs='EPSG:4326')
rows<-list()
add<-function(product,cc,yy,sex,age,value,available=TRUE) {
  path<-file.path(cfg$base,product,cc,yy,paste(cc,sex,age,yy,'tif',sep='.'))
  if(available) {dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);terra::values(src)<-value;terra::writeRaster(src,path,overwrite=TRUE)}
  rows[[length(rows)+1L]]<<-data.table(product=product,iso3=cc,year=yy,sex=sex,age=age,
    available=available,filename=basename(path),local_path=if(available)path else '',url='synthetic')
}
for(cc in c('GHA','TGO','MDG'))for(yy in cfg$age_years) {
  for(sex in c('f','m'))for(age in wpd_age_codes)
    add('AgeSex_Global2_R2025A_UA_1km',cc,yy,sex,age,if(sex=='f')1 else 2,
        !(cc=='MDG' && yy==2023 && sex=='m' && age=='90'))
  add('Population_Global2_R2025A_UA_1km',cc,yy,'t','all',60)
}
for(cc in c('GHA','TGO','MDG'))for(yy in cfg$pregnancy_years)
  add('Pregnancies_v3_1km',cc,yy,'na','na',3,cc!='MDG')
fwrite(rbindlist(rows),cfg$manifest)
source(file.path(here,'52_demographic_heatwave_exposure.R'))
out<-fread(file.path(cfg$out,'age_sex_exposure_annual.csv'))
a<-out[iso3=='COVERED_AFRICA' & level=='covered_Africa' & group=='under5' & sex=='both' & year==2015]
stopifnot(nrow(a)==1L,abs(a$weighted_HWF-5)<1e-9,
 a$count_assigned==2*432*6,a$count_without_valid_heat==2*144*6,
 a$count_in_heatwave_cells==2*144*6,a$person_days==2*144*6*10,
 a$countries_represented==2L,abs(a$HWF_difference_vs_all_ages)<1e-9,
 abs(a$group_share_of_population-0.1)<1e-9,!any(out$iso3=='MDG'))
w<-out[iso3=='COVERED_AFRICA' & level=='covered_Africa' & group=='women15_49' & year==2015]
stopifnot(w$count_assigned==2*432*7)
pg<-fread(file.path(cfg$out,'pregnancy_weighted_exposure_snapshots.csv'))
stopifnot(all(is.na(pg$person_days)),pg[iso3=='COVERED_AFRICA' & level=='covered_Africa' & year==2015]$weighted_HWF==5)
audit<-fread(file.path(cfg$out,'age_sum_vs_total_population_audit.csv'))
stopifnot(all(audit[level=='covered_country']$assigned_relative_difference==0))
dir.create(file.path(cfg$main,'summaries'),showWarnings=FALSE)
fwrite(data.table(climate_period=rep(c('1961_1990','1991_2020'),each=2),group_name=rep(c('Af','Aw'),2),support_screen=TRUE),
 file.path(cfg$main,'summaries','calendar_HWF_EHF_climate_rankings.csv'))
source(file.path(here,'53_demographic_tables_figures.R'))
stopifnot(length(list.files(file.path(cfg$out,'manuscript_items'),pattern='[.]tiff$'))==4)
# Resume against cached count aggregations must reproduce the same exposure numbers.
before<-out[order(iso3,year,level,climate_period,kg_code,group,sex)]
source(file.path(here,'52_demographic_heatwave_exposure.R'))
after<-fread(file.path(cfg$out,'age_sex_exposure_annual.csv'))[order(iso3,year,level,climate_period,kg_code,group,sex)]
stopifnot(isTRUE(all.equal(before,after)))
# An available-but-undownloaded raster must stop, not silently shrink the population scope.
manifest<-fread(cfg$manifest,colClasses=list(character=c('age','sex')))
manifest[iso3=='GHA' & product=='AgeSex_Global2_R2025A_UA_1km' & year==2015 & sex=='f' & age=='00',local_path:='missing.tif']
fwrite(manifest,cfg$manifest)
error<-tryCatch({source(file.path(here,'52_demographic_heatwave_exposure.R'));FALSE},error=function(e)grepl('not downloaded',conditionMessage(e)))
stopifnot(error,!file.exists(file.path(cfg$out,'RUN_COMPLETE.json')))
cat('PASS: parsing, UA filename selection, pixel-centre conservation, missing heat, no-event zeros, fixed country scope, age-group membership, benchmarks, pregnancy labels, TIFF generation, cache resume and missing-download stop.\n')
cat('Synthetic output folder:',cfg$out,'\n')
