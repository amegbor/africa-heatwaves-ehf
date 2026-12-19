# Age-sex and pregnancy residential exposure, using existing v3 calendar HWF.
(function() {
  of <- unlist(lapply(sys.frames(),function(f)if(!is.null(f$ofile))f$ofile else NULL))
  here <- if(length(of))dirname(normalizePath(tail(of,1),mustWork=TRUE)) else Sys.getenv('DEMOG_SCRIPTS',getwd())
  source(file.path(here,'50_demographic_helpers.R'),local=TRUE)
  wpd_need(c('data.table','terra','ncdf4','jsonlite'));library(data.table)
  cfg <- wpd_config(); requested <- wpd_scope(cfg)$iso
  dir.create(cfg$out,recursive=TRUE,showWarnings=FALSE)
  success <- file.path(cfg$out,'RUN_COMPLETE.json');if(file.exists(success))unlink(success)
  if(!file.exists(cfg$manifest))stop('Run stage 51 first')
  m <- fread(cfg$manifest,colClasses=list(character=c('sex','age')))[iso3 %in% requested]
  m <- m[(product!='Pregnancies_v3_1km' & year %in% cfg$age_years) |
           (product=='Pregnancies_v3_1km' & cfg$include_pregnancy & year %in% cfg$pregnancy_years)]
  if(!nrow(m))stop('No selected inventory rows')
  if(anyDuplicated(m[,.(product,iso3,year,sex,age)]))stop('Duplicate inventory keys')
  missing <- m[available==TRUE & (!nzchar(local_path) | !file.exists(local_path))]
  wpd_write(missing,file.path(cfg$out,'missing_downloads.csv'))
  if(nrow(missing))stop(nrow(missing),' available rasters are not downloaded. Resume stage 51. See missing_downloads.csv.')
  # Consistent national scope for all years and all age-sex groups; catalogue absences are not zeros.
  scope_rows <- list();age_iso <- character();preg_iso <- character()
  for(cc in requested) {
    good <- TRUE
    for(yy in cfg$age_years) {
      a <- m[iso3==cc & year==yy & product=='AgeSex_Global2_R2025A_UA_1km' & available==TRUE]
      b <- m[iso3==cc & year==yy & product=='Population_Global2_R2025A_UA_1km' & available==TRUE]
      expected <- CJ(sex=c('f','m'),age=wpd_age_codes)
      ok <- nrow(a)==40L && nrow(b)==1L &&
        nrow(merge(expected,a[,.(sex,age)],by=c('sex','age')))==40L
      good <- good && ok
      scope_rows[[length(scope_rows)+1L]] <- data.table(product='age_sex',iso3=cc,year=yy,available=ok)
    }
    if(good)age_iso<-c(age_iso,cc)
    if(cfg$include_pregnancy) {
      good <- TRUE
      for(yy in cfg$pregnancy_years) {
        ok <- nrow(m[iso3==cc & year==yy & product=='Pregnancies_v3_1km' & available==TRUE])==1L
        good <- good && ok
        scope_rows[[length(scope_rows)+1L]] <- data.table(product='pregnancy',iso3=cc,year=yy,available=ok)
      }
      if(good)preg_iso<-c(preg_iso,cc)
    }
  }
  scope <- rbindlist(scope_rows)
  scope[,included_all_requested_years:=ifelse(product=='age_sex',iso3 %in% age_iso,iso3 %in% preg_iso)]
  wpd_write(scope,file.path(cfg$out,'country_year_scope.csv'))
  wpd_write(scope[included_all_requested_years==FALSE],file.path(cfg$out,'excluded_country_years.csv'))
  if(!length(age_iso))stop('No country has all required age-sex and benchmark files across requested years; inspect country_year_scope.csv')
  message('Age-sex: ',length(age_iso),' countries; pregnancy: ',length(preg_iso),'. Results describe the covered domain.')
  domain_file <- file.path(cfg$spatial,'Africa_cells.csv');template_file <- file.path(cfg$spatial,'template.tif')
  domain <- fread(domain_file);template <- terra::rast(template_file)
  stopifnot(all(c('cell','kg_1961_1990','kg_1991_2020') %in% names(domain)),!anyDuplicated(domain$cell),
    all(domain$cell>=1 & domain$cell<=terra::ncell(template)))
  domain[,`:=`(kg_1961_1990=as.integer(kg_1961_1990),kg_1991_2020=as.integer(kg_1991_2020))]
  for(field in c('kg_1961_1990','kg_1991_2020'))
    if(any(!is.na(domain[[field]]) & !domain[[field]] %in% 1:30))stop('Unexpected Koppen class in ',field)
  nc <- ncdf4::nc_open(cfg$heat);on.exit(ncdf4::nc_close(nc),add=TRUE)
  units <- ncdf4::ncatt_get(nc,'HWF_EHF','units')$value
  if(!grepl('day',units,ignore.case=TRUE))stop('HWF is not documented in days')
  version <- ncdf4::ncatt_get(nc,0,'product_version')
  if(isTRUE(version$hasatt) && !grepl('v3',version$value,ignore.case=TRUE))stop('Expected v3 heat product')
  lon<-ncdf4::ncvar_get(nc,'lon');lat<-ncdf4::ncvar_get(nc,'lat');years<-as.integer(ncdf4::ncvar_get(nc,'year'))
  dims<-vapply(nc$var[['HWF_EHF']]$dim,function(d)d$name,character(1))
  stopifnot(identical(unname(dims),c('lon','lat','time')),
    length(lon)==ncol(template),length(lat)==nrow(template),
    max(abs(lon-terra::xFromCol(template,seq_along(lon))))<1e-5,
    max(abs(lat-terra::yFromRow(template,seq_along(lat))))<1e-5)
  need_years <- sort(unique(c(cfg$age_years,if(length(preg_iso))cfg$pregnancy_years)))
  if(any(!need_years %in% years))stop('Requested exposure year absent from NetCDF')
  heat <- setNames(lapply(need_years,function(yy) {
    v <- as.vector(ncdf4::ncvar_get(nc,'HWF_EHF',start=c(1,1,match(yy,years)),count=c(-1,-1,1)))
    if(any(v[is.finite(v)]<0))stop('Unexpected negative HWF value; use corrected v3 file')
    v
  }),need_years)
  cache <- file.path(cfg$out,'cell_count_cache');dir.create(cache,showWarnings=FALSE)
  geometry_signature <- unname(tools::md5sum(c(domain_file,template_file)))
  block <- as.integer(Sys.getenv('DEMOG_BLOCK_ROWS','128'))
  if(is.na(block)||block<1)stop('Invalid DEMOG_BLOCK_ROWS')
  aggregate_raster <- function(rec) {
    path<-rec$local_path
    cp<-file.path(cache,paste(rec$product,rec$iso3,rec$year,rec$sex,rec$age,'rds',sep='.'))
    signature<-list(path=normalizePath(path,mustWork=TRUE),size=file.info(path)$size,
       mtime=as.numeric(file.info(path)$mtime),geometry=geometry_signature,algorithm='pixel_centres_v1')
    if(file.exists(cp)) {
      saved<-readRDS(cp)
      if(identical(signature,saved$signature))return(saved)
    }
    r<-wpd_validate_raster(path,scan=FALSE)
    parts<-list();total<-0;outside<-0;seen<-0
    terra::readStart(r)
    tryCatch({for(row in seq.int(1L,nrow(r),by=block)) {
      val<-as.numeric(terra::readValues(r,row=row,nrows=min(block,nrow(r)-row+1L),mat=FALSE))
      if(any(is.infinite(val)) || any(val[is.finite(val)]<0))stop('Invalid count in ',path)
      good<-which(is.finite(val));seen<-seen+length(good);total<-total+sum(val[good])
      pos<-good[val[good]>0];if(!length(pos))next
      xy<-terra::xyFromCell(r,(row-1)*ncol(r)+pos)
      dest<-terra::cellFromXY(template,xy)
      use<-!is.na(dest) & dest %in% domain$cell
      outside<-outside+sum(val[pos[!use]])
      if(any(use))parts[[length(parts)+1L]]<-data.table(cell=dest[use],count=val[pos[use]])[,.(count=sum(count)),by=cell]
    }},finally=terra::readStop(r))
    if(!seen)stop('Raster contains no valid pixels: ',path)
    cells<-if(length(parts))rbindlist(parts)[,.(count=sum(count)),by=cell] else data.table(cell=numeric(),count=numeric())
    assigned<-sum(cells$count)
    if(abs(total-assigned-outside)>max(1e-5,total*1e-8))stop('Count conservation failed: ',path)
    ans<-list(signature=signature,cells=cells,source_count=total,count_outside_domain=outside)
    tmp<-paste0(cp,'.tmp');saveRDS(ans,tmp)
    if(!file.rename(tmp,cp))stop('Cannot commit cell aggregation cache')
    ans
  }
  summarise_file <- function(rec) {
    z<-aggregate_raster(rec);d<-copy(z$cells)
    h<-heat[[as.character(rec$year)]]
    d[,hwf:=h[cell]]
    d<-merge(d,domain[,.(cell,kg_1961_1990,kg_1991_2020)],by='cell',all.x=TRUE)
    f<-function(x) {
      ok<-is.finite(x$hwf)
      data.table(source_count=NA_real_,count_assigned=sum(x$count),count_outside_domain=NA_real_,
        count_with_valid_heat=sum(x$count[ok]),count_without_valid_heat=sum(x$count[!ok]),
        count_in_heatwave_cells=sum(x$count[ok & x$hwf>0]),weighted_day_sum=sum(x$count[ok]*x$hwf[ok]))
    }
    country<-f(d);country[,`:=`(source_count=z$source_count,count_outside_domain=z$count_outside_domain,
                              level='covered_country',climate_period='none',kg_code=NA_integer_)]
    rows<-list(country)
    for(period in c('1961_1990','1991_2020')) {
      field<-paste0('kg_',period)
      # Preserve zero-count groups, and retain unclassified cells as NA.
      for(code in sort(unique(domain[[field]]),na.last=TRUE)) {
        ix<-if(is.na(code))is.na(d[[field]]) else !is.na(d[[field]]) & d[[field]]==code
        b<-f(d[ix]);b[,`:=`(level='climate_zone',climate_period=period,kg_code=code)]
        rows[[length(rows)+1L]]<-b
      }
    }
    out<-rbindlist(rows);out[,`:=`(iso3=rec$iso3,year=rec$year,band_sex=rec$sex,age=rec$age)]
    out
  }
  result<-list();qa<-list();mapping<-wpd_groups()
  groupby<-c('iso3','year','level','climate_period','kg_code','group','sex')
  for(cc in age_iso)for(yy in cfg$age_years) {
    message('Age-sex exposure: ',cc,' ',yy)
    band<-m[iso3==cc & year==yy & product=='AgeSex_Global2_R2025A_UA_1km']
    primitive<-rbindlist(lapply(seq_len(nrow(band)),function(i)summarise_file(band[i])))
    joined<-merge(primitive,mapping,by=c('band_sex','age'),allow.cartesian=TRUE)
    a<-wpd_sum(joined,groupby)
    benchmark<-summarise_file(m[iso3==cc & year==yy & product=='Population_Global2_R2025A_UA_1km'])
    benchmark[,`:=`(group='all_ages_benchmark',sex='both')]
    benchmark[,c('band_sex','age'):=NULL]
    # No rescaling. Differences between the sum of age bands and total population are reported.
    q<-merge(a[group=='all_ages' & sex=='both'],benchmark,
      by=c('iso3','year','level','climate_period','kg_code'),suffixes=c('_bands','_benchmark'))
    q[,assigned_relative_difference:=ifelse(count_assigned_benchmark>0,
      (count_assigned_bands-count_assigned_benchmark)/count_assigned_benchmark,
      ifelse(count_assigned_bands==0,0,Inf))]
    q[,HWF_difference:=ifelse(count_with_valid_heat_bands>0 & count_with_valid_heat_benchmark>0,
      weighted_day_sum_bands/count_with_valid_heat_bands-weighted_day_sum_benchmark/count_with_valid_heat_benchmark,NA_real_)]
    qa[[length(qa)+1L]]<-q
    result[[length(result)+1L]]<-rbindlist(list(a,benchmark),use.names=TRUE)
  }
  q<-rbindlist(qa);wpd_write(q,file.path(cfg$out,'age_sum_vs_total_population_audit.csv'))
  tolerance<-as.numeric(Sys.getenv('DEMOG_TOTAL_TOLERANCE','0.005'))
  if(!is.finite(tolerance)||tolerance<0)stop('Invalid DEMOG_TOTAL_TOLERANCE')
  if(any(abs(q[level=='covered_country']$assigned_relative_difference)>tolerance))
    stop('Age bands differ from total population by more than ',100*tolerance,'%; inspect age_sum_vs_total_population_audit.csv. No rescaling was applied.')
  age<-rbindlist(result);age<-wpd_ratios(age)
  finish <- function(d,pregnancy=FALSE) {
    # Africa means only the fixed, product-specific set of countries with complete input coverage.
    all<-wpd_sum(d,c('year','level','climate_period','kg_code','group','sex'))
    n<-d[,.(countries_represented=uniqueN(iso3)),by=.(year,level,climate_period,kg_code,group,sex)]
    all<-merge(all,n,by=c('year','level','climate_period','kg_code','group','sex'))
    all[,iso3:='COVERED_AFRICA'];all[level=='covered_country',level:='covered_Africa']
    d[,countries_represented:=1L]
    x<-rbindlist(list(d,all),fill=TRUE);x<-wpd_ratios(x,pregnancy)
    kg<-c('Af','Am','Aw','BWh','BWk','BSh','BSk','Csa','Csb','Csc','Cwa','Cwb','Cwc','Cfa','Cfb','Cfc','Dsa','Dsb','Dsc','Dsd','Dwa','Dwb','Dwc','Dwd','Dfa','Dfb','Dfc','Dfd','ET','EF')
    x[,kg_class:=kg[kg_code]]
    x[level=='climate_zone' & is.na(kg_code),kg_class:='Unclassified']
    x[,count_unit:=if(pregnancy)'estimated annual pregnancies' else 'residents']
    x
  }
  age<-finish(age)
  # Use the matching total-population raster as the all-age comparator at each location/year.
  ref<-age[group=='all_ages_benchmark',.(iso3,year,level,climate_period,kg_code,benchmark_HWF=weighted_HWF,
                                       benchmark_population=count_with_valid_heat)]
  age<-merge(age,ref,by=c('iso3','year','level','climate_period','kg_code'),all.x=TRUE)
  age[,HWF_difference_vs_all_ages:=weighted_HWF-benchmark_HWF]
  age[,HWF_ratio_vs_all_ages:=ifelse(benchmark_HWF>0,weighted_HWF/benchmark_HWF,NA_real_)]
  age[,group_share_of_population:=ifelse(benchmark_population>0,count_with_valid_heat/benchmark_population,NA_real_)]
  # Zone representation: group share in a zone divided by that group's share in the covered country/continent.
  totals<-age[level %in% c('covered_country','covered_Africa'),.(iso3,year,group,sex,
                  overall_group_share=group_share_of_population)]
  age<-merge(age,totals,by=c('iso3','year','group','sex'),all.x=TRUE)
  age[,zone_representation_ratio:=ifelse(level=='climate_zone' & overall_group_share>0,
                                         group_share_of_population/overall_group_share,NA_real_)]
  age[,product:='Global2_R2025A_UA_1km']
  wpd_write(age,file.path(cfg$out,'age_sex_exposure_annual.csv'))
  pregnancy_written<-FALSE
  if(length(preg_iso)) {
    pr<-list()
    for(cc in preg_iso)for(yy in cfg$pregnancy_years) {
      message('Pregnancy-weighted exposure: ',cc,' ',yy)
      p<-summarise_file(m[iso3==cc & year==yy & product=='Pregnancies_v3_1km'])
      p[,`:=`(group='pregnancies',sex='not_applicable')];p[,c('band_sex','age'):=NULL]
      pr[[length(pr)+1L]]<-p
    }
    pregnancy<-finish(rbindlist(pr),TRUE)
    # The numerator is a weighting sum, deliberately never called pregnant-woman person-days.
    setnames(pregnancy,'weighted_day_sum','pregnancy_weighting_sum')
    pregnancy[,product:='WorldPop_pregnancies_v3_1km']
    wpd_write(pregnancy,file.path(cfg$out,'pregnancy_weighted_exposure_snapshots.csv'))
    pregnancy_written<-TRUE
  }
  methods<-c('Age-sex residential exposure extension to the existing Africa EHF v3 analysis.',
    paste('Calendar heatwave input:',cfg$heat),
    'Global2 R2025A v1 UN-adjusted constrained 30 arc-second age-sex counts; same-release total-population raster as benchmark.',
    'All 20 age bands for females and males are used. Under 5 = 00 + 01. Age 65+ includes 90+.',
    'Four age categories (0-4, 5-14, 15-64, 65+) are disjoint. Women 15-49 is an overlapping additional group; never add it to age-category totals.',
    'Source pixel centres assigned to containing native heat cells, exactly as stage 25. Counts are summed; no bilinear interpolation, area-fraction multiplication or redistribution outside the supported domain.',
    'Country attribution follows WorldPop rasters. Climate membership follows the saved Africa_cells.csv class for the receiving heat cell.',
    'Fixed 1961-1990 zones are primary; fixed 1991-2020 zones are a sensitivity. All classes retained; no claim that small unsupported classes are manuscript-ready.',
    'Person-days = sum(N_i * HWF_i). Weighted HWF = that sum / population with valid HWF. Residentially exposed count = sum(N_i where HWF_i > 0).',
    'Missing heat is excluded from exposure denominators; valid no-event years remain zero. Annual population is treated as constant within year.',
    'National scope is fixed across all requested years, separately for each demographic product. See country_year_scope.csv and excluded_country_years.csv.',
    'Group exposure differs through residential distributions, not measured personal exposure or biological susceptibility. Sex labels follow the source data.',
    'Zone representation ratio = group share of a zone population / group share of covered national or Africa population, using populations with valid heat.',
    'Age-sex weighted HWF contrasts use matching-year all-age Global2 total-population benchmarks; no comparison of counts across incompatible releases.',
    'Pregnancy version 3 DOI 10.5258/SOTON/WP00719: annual pregnancy estimates at selected reference years, not an annual time series or daily pregnancy stock.',
    'Pregnancy-weighted annual HWF = sum(Q_i * HWF_i) / sum(Q_i), for valid HWF. It does not measure heatwave days experienced during pregnancy or trimester-specific exposure.',
    'Pregnancy person_days is intentionally NA. Counts in heatwave cells indicate estimated pregnancies associated with residential locations with HWF>0, not confirmed exposed pregnancies.',
    'No inference about occupation, fertility, health outcomes or intervention effectiveness. No long-term trend test is fitted to the nine-year demographic series.',
    paste('Age-sex years:',paste(cfg$age_years,collapse=', ')),paste('Pregnancy reference years:',paste(cfg$pregnancy_years,collapse=', ')))
  writeLines(methods,file.path(cfg$out,'METHODS_demographic_exposure.txt'))
  writeLines(capture.output(sessionInfo()),file.path(cfg$out,'R_sessionInfo.txt'))
  jsonlite::write_json(list(completed_utc=format(Sys.time(),tz='UTC',usetz=TRUE),age_years=cfg$age_years,
    pregnancy_years=cfg$pregnancy_years,age_countries=age_iso,pregnancy_countries=preg_iso,
    pregnancy_written=pregnancy_written,heat_file=cfg$heat,heat_md5=unname(tools::md5sum(cfg$heat)),
    geometry_md5=geometry_signature,manifest_md5=unname(tools::md5sum(cfg$manifest))),success,pretty=TRUE,auto_unbox=TRUE)
  message('52 complete: ',cfg$out)
})()
