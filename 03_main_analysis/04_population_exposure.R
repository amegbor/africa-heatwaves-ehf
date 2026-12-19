# Calendar-year residential population exposure, preserving counts by pixel-centre assignment.
# No interpolation of counts; no multiplication by administrative area fractions.
# Country labels come from the WorldPop country rasters, not the older boundary polygons.
(function() {
  for (pkg in c('terra','ncdf4','data.table'))
    if (!requireNamespace(pkg, quietly=TRUE)) stop('Install R package: ',pkg)
  library(data.table)
  project <- Sys.getenv('HEATWAVE_PROJECT','/scratch/pma311/Heatwave_SSA')
  inventory <- file.path(project,'Data','WorldPop','Inventory')
  manifest <- Sys.getenv('WP_MANIFEST',file.path(inventory,'worldpop_manifest_Africa.csv'))
  if (!file.exists(manifest)) stop('Run stage 24 first, or explicitly set WP_MANIFEST.')
  run <- Sys.getenv('EHF_RUN', 'v3'); if (!run %in% c('v2', 'v3')) stop("EHF_RUN must be 'v2' or 'v3'")
  analysis_dir <- Sys.getenv('EHF_ANALYSIS_DIR', file.path(project, if (run == 'v3') 'Analysis_Africa_v3' else 'Analysis_Africa_corrected_v2'))
  calendar_nc <- file.path(Sys.getenv('EHF_INPUT_DIR', file.path(project, if (run == 'v3') 'EHF_v3_output' else 'EHF_corrected_v2_output')),
    if (run == 'v3') 'EHF_yearly_calendar.nc' else 'EHF_corrected_yearly_calendar.nc')
  message('EHF run ', run, ': ', calendar_nc, ' -> ', analysis_dir)
  spatial <- file.path(analysis_dir,'spatial')
  out <- file.path(analysis_dir,'population_exposure')
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  cache <- file.path(out,'cell_population_cache_v1')
  dir.create(cache,showWarnings=FALSE)
  m <- fread(manifest)
  m[,selected:=tolower(as.character(selected)) %in% c('true','1','yes')]
  products <- c('Population_Global1_UNadj_1km','Population_Global2_R2025A_1km')
  pop <- m[selected & product %in% products & year>=2000 & year<=2023]
  if (!nrow(pop)) stop('No selected population rasters')
  if (anyDuplicated(pop[,.(product,iso3,year)])) stop('Duplicate population country-years')
  missing <- pop[!file.exists(local_path)]
  fwrite(missing,file.path(out,'missing_population_files.csv'))
  if (nrow(missing)) stop(nrow(missing),' selected population files are missing; see missing_population_files.csv. Resume downloader first.')
  scope <- unique(pop[,.(product,iso3,year)])
  fwrite(scope,file.path(out,'population_scope.csv'))
  domain <- fread(file.path(spatial,'Africa_cells.csv'))
  template <- terra::rast(file.path(spatial,'template.tif'))
  stopifnot(!anyDuplicated(domain$cell))
  nc <- ncdf4::nc_open(calendar_nc)
  on.exit(ncdf4::nc_close(nc),add=TRUE)
  years <- as.integer(ncdf4::ncvar_get(nc,'year'))
  lon <- ncdf4::ncvar_get(nc,'lon'); lat <- ncdf4::ncvar_get(nc,'lat')
  stopifnot(length(lon)==ncol(template),length(lat)==nrow(template),
    max(abs(terra::xFromCol(template,seq_along(lon))-lon))<1e-5,
    max(abs(terra::yFromRow(template,seq_along(lat))-lat))<1e-5)
  dims <- vapply(nc$var[['HWF_EHF']]$dim,function(d)d$name,character(1))
  stopifnot(identical(unname(dims),c('lon','lat','time')))
  heat <- function(year) {
    k <- match(year,years);stopifnot(!is.na(k))
    as.vector(ncdf4::ncvar_get(nc,'HWF_EHF',start=c(1,1,k),count=c(-1,-1,1)))
  }
  dug <- m[selected & product=='Urbanisation_Global2_R2025A' &
    grepl('_GRID_L1_',filename,fixed=TRUE)]
  if(anyDuplicated(dug[,.(iso3,year)])) stop('Duplicate L1 urbanisation rasters')
  block_rows <- max(1L,as.integer(Sys.getenv('WP_BLOCK_ROWS','64')))
  summarize <- function(x,by) {
    x[,{
      ok <- is.finite(hwf)
      denominator <- sum(population[ok])
      pd <- if(denominator>0) sum(population[ok]*hwf[ok]) else NA_real_
      exposed <- if(denominator>0) sum(population[ok & hwf>0]) else NA_real_
      list(population_assigned=sum(population),population_with_valid_heat=denominator,
        population_without_valid_heat=sum(population[!ok]),
        exposed_people=exposed, person_days=pd,
        exposed_pct=if(denominator>0)100*exposed/denominator else NA_real_,
        population_weighted_HWF=if(denominator>0)pd/denominator else NA_real_)
    },by=by]
  }
  country <- list(); climate <- list(); urban <- list(); audit <- list()
  # One population raster at a time. Cache aggregation; all exposure summaries rebuilt each run.
  for(i in seq_len(nrow(pop))) {
    rec <- pop[i]; message(i,'/',nrow(pop),': ',rec$product,' ',rec$iso3,' ',rec$year)
    source <- rec$local_path
    u <- dug[iso3==rec$iso3 & year==rec$year]
    urban_path <- if(rec$product=='Population_Global2_R2025A_1km' && nrow(u)==1 &&
      file.exists(u$local_path)) u$local_path else ''
    signature <- list(population=file.info(source)[,c('size','mtime')],
      urban_path=urban_path,
      urban_info=if(nzchar(urban_path))file.info(urban_path)[,c('size','mtime')] else NULL,
      domain_md5=unname(tools::md5sum(file.path(spatial,'Africa_cells.csv'))),
      template_md5=unname(tools::md5sum(file.path(spatial,'template.tif'))))
    cp <- file.path(cache,paste(rec$product,rec$iso3,rec$year,'rds',sep='.'))
    saved <- if(file.exists(cp))readRDS(cp) else NULL
    if(!is.null(saved) && identical(saved$signature,signature)) {
      z <- as.data.table(saved$cells); totals <- saved$totals
    } else {
      r <- terra::rast(source)
      stopifnot(terra::nlyr(r)==1,terra::is.lonlat(r))
      d <- if(nzchar(urban_path))terra::rast(urban_path) else NULL
      chunks <- list(); total <- 0; assigned <- 0; outside <- 0
      terra::readStart(r)
      tryCatch({
        for(row in seq.int(1L,nrow(r),by=block_rows)) {
          nr <- min(block_rows,nrow(r)-row+1L)
          val <- as.numeric(terra::readValues(r,row=row,nrows=nr,mat=FALSE))
          good <- which(is.finite(val) & val>=0)
          total <- total+sum(val[good])
          positive <- good[val[good]>0]
          if(!length(positive)) next
          src_cells <- (row-1)*ncol(r)+positive
          xy <- terra::xyFromCell(r,src_cells)
          dest <- terra::cellFromXY(template,xy)
          keep <- !is.na(dest) & dest %in% domain$cell
          outside <- outside+sum(val[positive[!keep]])
          if(!any(keep)) next
          people <- val[positive[keep]]; assigned <- assigned+sum(people)
          uc <- rep(NA_integer_,length(people))
          if(!is.null(d)) {
            pts <- terra::vect(xy[keep,,drop=FALSE],type='points',crs=terra::crs(r))
            pts <- terra::project(pts,terra::crs(d))
            uc <- as.integer(terra::extract(d,pts,ID=FALSE)[[1]])
          }
          part <- data.table(cell=dest[keep],urban_code=uc,population=people)
          chunks[[length(chunks)+1L]] <- part[,.(population=sum(population)),by=.(cell,urban_code)]
        }
      },finally=terra::readStop(r))
      z <- if(length(chunks))rbindlist(chunks)[,.(population=sum(population)),by=.(cell,urban_code)] else
        data.table(cell=numeric(),urban_code=integer(),population=numeric())
      if(abs(total-assigned-outside)>max(1e-5,total*1e-8)) stop('Population conservation failed')
      totals <- list(source_population=total,assigned_population=assigned,outside_domain_population=outside)
      stage <- paste0(cp,'.tmp');saveRDS(list(signature=signature,cells=z,totals=totals),stage)
      if(!file.rename(stage,cp))stop('Cannot save aggregation cache')
    }
    audit[[i]] <- cbind(rec[,.(product,iso3,year)],as.data.table(totals))
    audit[[i]][,urbanisation_file_available:=nzchar(urban_path)]
    if(!nrow(z)) next
    h <- heat(rec$year)
    z[,hwf:=h[cell]]
    z <- merge(z,domain[,.(cell,kg_1961_1990,kg_1991_2020)],by='cell',all.x=TRUE)
    z[,`:=`(product=rec$product,iso3=rec$iso3,year=rec$year)]
    country[[i]] <- summarize(z,c('product','iso3','year'))
    for(period in c('1961_1990','1991_2020')) {
      z[,kg_code:=get(paste0('kg_',period))]
      b <- summarize(z,c('product','iso3','year','kg_code'))
      b[,climate_period:=period];climate[[length(climate)+1L]]<-b
    }
    # Code NA explicitly retains people without a classified urbanisation pixel.
    urban[[i]] <- summarize(z,c('product','iso3','year','urban_code'))
    fwrite(rbindlist(audit,fill=TRUE),file.path(out,'population_coverage.csv'))
  }
  combine <- function(parts,path,groups) {
    x <- rbindlist(parts,fill=TRUE)
    if(!nrow(x))return(invisible(NULL))
    fwrite(x,file.path(out,paste0(path,'_country.csv')))
    # Aggregate additive quantities; recalculate ratios, never average country percentages.
    sums <- c('population_assigned','population_with_valid_heat','population_without_valid_heat',
              'exposed_people','person_days')
    a <- x[,lapply(.SD,function(v)if(all(is.na(v)))NA_real_ else sum(v,na.rm=TRUE)),
      by=groups,.SDcols=sums]
    a[,exposed_pct:=ifelse(population_with_valid_heat>0,100*exposed_people/population_with_valid_heat,NA_real_)]
    a[,population_weighted_HWF:=ifelse(population_with_valid_heat>0,person_days/population_with_valid_heat,NA_real_)]
    represented <- x[,.(countries_represented=uniqueN(iso3)),by=groups]
    a <- merge(a,represented,by=groups,all.x=TRUE)
    fwrite(a,file.path(out,paste0(path,'_covered_Africa.csv')))
  }
  combine(country,'exposure',c('product','year'))
  combine(climate,'exposure_climate',c('product','year','climate_period','kg_code'))
  combine(urban,'exposure_urbanisation',c('product','year','urban_code'))
  fwrite(rbindlist(audit,fill=TRUE),file.path(out,'population_coverage.csv'))
  writeLines(c(
    'Scope: countries and years in population_scope.csv; unavailable catalogue entries are not zero population.',
    'Do not describe totals as complete Africa without reviewing population_scope.csv and population_coverage.csv.',
    'Country attribution follows each WorldPop national raster; disputed territories are not reassigned to old administrative polygons.',
    'Population counts assigned by source-pixel centre to the containing heat grid cell; counts preserved within covered domain.',
    'Population outside the supported heat domain is reported, not redistributed or extrapolated.',
    'exposed_people = residents assigned to cells with HWF > 0; a residential exposure proxy, not tracked individuals.',
    'person_days = sum(population * HWF); population_weighted_HWF = person_days / population with valid HWF.',
    'Annual population is treated as constant within each reporting year. No claim about movement or actual individual exposure.',
    'Missing heat is excluded from denominators and reported separately; no-event HWF remains zero.',
    'Global1 and Global2 are separate series. Urbanisation uses only Global2 with matching-year L1 maps.',
    'Urban codes are retained as supplied; NA means no available classification. No bilinear interpolation of classes.',
    'Koppen codes 1-30 follow spatial/Koppen_legend.csv; NA is unclassified. Fixed maps reported separately.',
    'Age-sex and pregnancy exposure are analysed separately in 07_demographic_exposure/ (Supplementary Figs S9-S12, Tables S15-S17).',
    'No population estimates are extrapolated back to 1961.'),file.path(out,'METHODS.txt'))
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  message('25 complete: ',out)
})()
