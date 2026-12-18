# 02_download_worldpop.R
# Standalone: does not source 00_config_helpers.R or require the heatwave files.
# Default: inventory only. Download uses the saved editable manifest.
# Example:
# Sys.setenv(WP_MODE='inventory', WP_ISO3='GHA')
# source('/scratch/pma311/Heatwave_SSA/Heatwave_Africa_scripts/02_download_worldpop.R')
# Sys.setenv(WP_MODE='download') ; source(same_path)
# Unset WP_ISO3 to inventory the 52 country/territory ISO3 candidates; audit unavailable Western Sahara records.
# API/source metadata and release snapshots are saved for reproducibility.

main <- function() {
  required <- c('curl','jsonlite','data.table','terra')
  for (p in required) if (!requireNamespace(p, quietly=TRUE)) stop('Install package: ',p)
  ROOT <- Sys.getenv('HEATWAVE_PROJECT', '/scratch/pma311/Heatwave_SSA')
  BASE <- file.path(ROOT,'Data','WorldPop')
  META <- file.path(BASE,'Inventory')
  CACHE <- file.path(META,'api_cache')
  for (d in c(BASE,META,CACHE,file.path(ROOT,'Logs'))) dir.create(d,recursive=TRUE,showWarnings=FALSE)
  MODE <- Sys.getenv('WP_MODE','inventory')
  if (!MODE %in% c('inventory','download')) stop('WP_MODE must be inventory or download')
  API <- 'https://hub.worldpop.org/rest/data'
  REFRESH <- tolower(Sys.getenv('WP_REFRESH','false'))=='true'
  manifest_path <- file.path(META,'worldpop_manifest_Africa.csv')
  country_path <- file.path(META,'country_scope_Africa.csv')
  # Three zero-coverage islands omitted: CPV, MUS, SYC.
  # Disputed boundary units have no independent ISO3 here. Audit territorial mismatches
  # before joining population to disputed polygons; never silently assign sovereignty.
  iso <- c('AGO','BEN','BWA','BFA','BDI','CMR','CAF','TCD','COM','COG','CIV',
           'COD','DJI','GNQ','ERI','SWZ','ETH','GAB','GMB','GHA','GIN','GNB',
           'KEN','LSO','LBR','MDG','MWI','MLI','MRT','MOZ','NAM','NER','NGA',
           'RWA','STP','SEN','SLE','SOM','ZAF','SSD','TGO','UGA','TZA','ZMB','ZWE',
           'DZA','EGY','LBY','MAR','SDN','TUN','ESH')
  if (nzchar(Sys.getenv('WP_ISO3'))) {
    iso <- unique(toupper(trimws(strsplit(Sys.getenv('WP_ISO3'),',',fixed=TRUE)[[1]])))
    if(any(!grepl('^[A-Z]{3}$',iso))) stop('WP_ISO3 must contain comma-separated ISO3 codes')
  }
  scalar <- function(x, default='') {
    if(is.null(x)||!length(x)) return(default)
    z <- as.character(unlist(x,use.names=FALSE)); if(!length(z)) default else z[1]
  }
  failures <- list()
  fail <- function(url,reason) {
    failures[[length(failures)+1L]] <<- data.table::data.table(url=url,reason=reason,time=as.character(Sys.time()))
    warning(reason,': ',url,call.=FALSE)
  }
  get_json <- function(url,key) {
    file <- file.path(CACHE,paste0(gsub('[^A-Za-z0-9_-]','_',key),'.json'))
    if(file.exists(file)&&!REFRESH) return(jsonlite::fromJSON(file,simplifyVector=FALSE))
    last <- ''
    for(attempt in 1:3) {
      answer <- tryCatch({
        h <- curl::new_handle(timeout=120,connecttimeout=30,useragent='Heatwave_SSA research inventory')
        r <- curl::curl_fetch_memory(url,handle=h)
        if(r$status_code!=200) stop('HTTP ',r$status_code)
        txt <- rawToChar(r$content); j <- jsonlite::fromJSON(txt,simplifyVector=FALSE)
        if(is.null(j$data)) stop('API response lacks data field')
        # Never silently accept paginated/truncated responses.
        if(!is.null(j[["next"]]) || !is.null(j$next_page) || isTRUE(j$has_more)) stop('Pagination detected: requires API adaptation')
        writeLines(txt,file,useBytes=TRUE); j
      },error=function(e){last <<- conditionMessage(e);NULL})
      if(!is.null(answer)) {Sys.sleep(0.3);return(answer)}
      Sys.sleep(attempt)
    }
    fail(url,last); NULL
  }
  dat <- function(j) if(is.null(j)) list() else j$data
  rows <- list()
  if(MODE=='inventory') {
    data.table::fwrite(data.table::data.table(iso3=iso),country_path)
    root <- get_json(API,'root_projects')
    if(is.null(root)) stop('WorldPop root API unavailable; see warning. No download attempted.')
    pop <- get_json(paste0(API,'/pop'),'population_products')
    preg <- get_json(paste0(API,'/pregnancies'),'pregnancy_products')
    dug <- get_json(paste0(API,'/dug'),'urbanisation_products')
    # Verified current aliases. Fail visibly rather than substituting another release.
    specs <- list(
      list(project='pop',alias='wpicuadj1km',product='Population_Global1_UNadj_1km',years=2000:2020),
      list(project='pop',alias='G2_CN_POP_R25A_1km',product='Population_Global2_R2025A_1km',years=2015:2023),
      list(project='dug',alias='dug_g2_v1',product='Urbanisation_Global2_R2025A',years=2015:2023)
    )
    preg_alias <- vapply(dat(preg),function(z)scalar(z$alias),character(1))
    for(a in preg_alias[nzchar(preg_alias)]) specs[[length(specs)+1L]] <- list(project='pregnancies',alias=a,product='Pregnancies',years=1960:2023)
    catalog <- list(pop=pop,dug=dug,pregnancies=preg)
    for(sp in specs) {
      aliases <- vapply(dat(catalog[[sp$project]]),function(z)scalar(z$alias),character(1))
      if(!sp$alias%in%aliases) {fail(paste0(API,'/',sp$project),'Required product alias not exposed: missing inventory');next}
      for(cc in iso) {
        message('Inventory: ',sp$product,' / ',cc)
        url <- paste0(API,'/',sp$project,'/',sp$alias,'?iso3=',cc)
        j <- get_json(url,paste(sp$project,sp$alias,cc,sep='_'))
        records <- dat(j)
        if(!length(records)) {fail(url,'No country records returned');next}
        for(rec in records) {
          if(toupper(scalar(rec$iso3))!=cc) {fail(url,'Country filter mismatch; record ignored');next}
          if(is.null(rec$files)) {fail(url,'Dataset lacks explicit files links; ignored');next}
          urls <- unique(as.character(unlist(rec$files,use.names=FALSE)))
          text <- paste(scalar(rec$title),scalar(rec$desc),scalar(rec$citation))
          yr <- suppressWarnings(as.integer(scalar(rec$popyear,NA_character_)))
          year_source <- 'popyear'
          if(is.na(yr)) {
            yy <- unique(regmatches(text,gregexpr('(?<![0-9])(?:19|20)[0-9]{2}(?![0-9])',text,perl=TRUE))[[1]])
            # Single-year inference only for explicit 2015 version-2 pregnancy product.
            if(sp$project=='pregnancies' && grepl('Version 2[.]0 2015 estimates',text,ignore.case=TRUE)) {
              yr<-2015L;year_source<-'explicit version-2 2015 description'
            } else {year_source<-'unresolved or multiple years'}
          }
          for(link in urls) {
            if(!grepl('^(https?|ftp)://',link)) {fail(url,'Nonabsolute file link ignored');next}
            fname <- basename(sub('[?#].*$','',link))
            if(!nzchar(fname)) next
            tif <- grepl('[.]tiff?$',fname,ignore.case=TRUE)
            archive <- grepl('[.](zip|7z|gz)$',fname,ignore.case=TRUE)
            selected <- FALSE; why <- 'Inventory only'
            if(sp$project=='pop') {
              selected <- !is.na(yr)&&yr%in%sp$years&&tif
              why <- if(selected) 'Selected population count GeoTIFF' else 'Outside years or non-GeoTIFF alternative'
            } else if(sp$project=='dug') {
              selected <- !is.na(yr)&&yr%in%sp$years&&tif&&grepl('_GRID_L[12]_',fname)
              why <- if(selected) 'Selected L1/L2 classification raster' else 'Outside years or ancillary output'
            } else {
              why <- 'Pregnancy metadata requires release/coverage review; set selected=TRUE manually if needed'
            }
            format <- if(tif)'GeoTIFF' else if(archive)'archive' else 'other'
            year_dir <- if(is.na(yr)) 'year_unresolved' else as.character(yr)
            folder <- if(sp$project=='pop') 'Population' else if(sp$project=='dug') 'Urbanisation' else 'Pregnancies'
            safe <- gsub('[^A-Za-z0-9_.-]','_',fname)
            id <- scalar(rec$id)
            local <- file.path(BASE,folder,sp$alias,cc,year_dir,paste0(id,'_',safe))
            rows[[length(rows)+1L]] <- data.table::data.table(
              product=sp$product,project=sp$project,alias=sp$alias,dataset_id=id,
              iso3=cc,country=scalar(rec$country),year=yr,year_source=year_source,
              title=scalar(rec$title),category=scalar(rec$category),doi=scalar(rec$doi),
              citation=scalar(rec$citation),description=scalar(rec$desc),
              release_date=scalar(rec$date),license=scalar(rec$license),
              source_url=link,catalog_url=scalar(rec$url_summary),api_url=url,
              file_format=format,filename=fname,local_path=local,
              selected=selected,selection_reason=why,
              inventory_timestamp=as.character(Sys.time()))
          }
        }
      }
    }
    if(!length(rows)) stop('No inventory rows obtained; inspect API failures')
    m <- unique(data.table::rbindlist(rows,fill=TRUE),by=c('dataset_id','source_url'))
    # Protect manually edited selection from a new inventory run.
    if(file.exists(manifest_path)) {
      copy <- paste0(manifest_path,'.backup_',format(Sys.time(),'%Y%m%d_%H%M%S'))
      if(!file.copy(manifest_path,copy)) stop('Cannot back up existing manifest')
    }
    data.table::fwrite(m,manifest_path)
    f <- if(length(failures)) data.table::rbindlist(failures) else data.table::data.table(url=character(),reason=character(),time=character())
    data.table::fwrite(f,file.path(META,'api_failures_Africa.csv'))
    # Explicit expected annual combinations; absence does not mean zero population.
    expected <- data.table::rbindlist(lapply(specs[1:3],function(sp)data.table::CJ(product=sp$product,iso3=iso,year=sp$years)))
    found <- unique(m[selected==TRUE,.(product,iso3,year)])
    missing <- expected[!found,on=c('product','iso3','year')]
    data.table::fwrite(missing,file.path(META,'missing_country_years_Africa.csv'))
    summary <- m[,.(files=.N,selected=sum(selected)),by=.(product,iso3)]
    data.table::fwrite(summary,file.path(META,'inventory_summary_Africa.csv'))
    print(summary)
    message('Inventory saved: ',manifest_path,'\nSelected files: ',sum(m$selected),
            '\nMissing expected country-years: ',nrow(missing),
            '\nAPI failures: ',nrow(f),
            '\nNo raster downloads in inventory mode. Set WP_MODE=download to download the saved selection.')
    return(invisible(m))
  }

  if(!file.exists(manifest_path)) stop('Run inventory mode first: ',manifest_path)
  m <- data.table::fread(manifest_path)
  required_cols <- c('selected','source_url','local_path','file_format','product','iso3','year','dataset_id')
  if(!all(required_cols%in%names(m))) stop('Manifest lacks required columns')
  m[,selected:=tolower(as.character(selected))%in%c('true','1','yes')]
  m <- m[selected==TRUE]
  if(!nrow(m)) stop('No selected files in manifest')
  if(nzchar(Sys.getenv('WP_ISO3'))) m <- m[iso3%in%iso]
  if(!nrow(m)) stop('No selected files match WP_ISO3')
  if(anyDuplicated(m$local_path)) stop('Duplicate destination paths; review manifest')
  # No broad FTP rewriting. Retain actual catalogue links, including legacy protocols.
  max_files <- suppressWarnings(as.integer(Sys.getenv('WP_MAX_FILES','0')))
  if(!is.na(max_files)&&max_files>0) m <- head(m,max_files)
  hroot <- normalizePath(BASE,mustWork=TRUE)
  validation <- function(path,format) {
    if(!file.exists(path)||is.na(file.info(path)$size)||file.info(path)$size==0) stop('Empty or absent file')
    if(format=='GeoTIFF') {
      r <- terra::rast(path)
      if(terra::ncell(r)==0||!nzchar(terra::crs(r))) stop('Raster geometry or CRS absent')
      # Full streamed scan exercises pixel reads; header-only opening is insufficient.
      stats <- terra::global(r,c('min','max'),na.rm=TRUE)
      if(!any(is.finite(as.matrix(stats)))) stop('Raster has no finite values')
      return(paste0('Raster pixel scan passed; ',nrow(r),' x ',ncol(r)))
    }
    if(grepl('[.]zip$',sub('[.]part$','',path),ignore.case=TRUE)) {
      bin<-Sys.which('unzip'); if(!nzchar(bin)) stop('unzip required to validate ZIP')
      status<-system2(bin,c('-tqq',shQuote(path)),stdout=FALSE,stderr=FALSE)
      if(status!=0) stop('ZIP integrity test failed')
      return('Archive integrity passed; extraction and year/content validation still required')
    }
    if(grepl('[.]7z$',sub('[.]part$','',path),ignore.case=TRUE)) {
      bin<-Sys.which('7z'); if(!nzchar(bin))bin<-Sys.which('7zz')
      if(!nzchar(bin)) stop('7z or 7zz required to validate pregnancy archive')
      status<-system2(bin,c('t',shQuote(path)),stdout=FALSE,stderr=FALSE)
      if(status!=0) stop('7z integrity test failed')
      return('Archive integrity passed; extraction and year/content validation still required')
    }
    stop('Unsupported selected file format: ',format)
  }
  logpath <- file.path(META,'download_log.csv')
  old <- if(file.exists(logpath))data.table::fread(logpath) else data.table::data.table()
  results<-list()
  for(i in seq_len(nrow(m))) {
    row <- m[i]; dest <- row$local_path
    dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
    # Prevent an accidentally edited manifest from writing outside the data directory.
    parent<-normalizePath(dirname(dest),mustWork=TRUE)
    if(!startsWith(paste0(parent,'/'),paste0(hroot,'/'))) stop('Destination outside WorldPop directory: ',dest)
    message('Download ',i,'/',nrow(m),': ',row$product,' ',row$iso3,' ',row$year)
    result <- tryCatch({
      if(file.exists(dest)) {
        note<-validation(dest,row$file_format)
        status<-'existing_validated'
      } else {
        part<-paste0(dest,'.part'); last<-''; success<-FALSE
        for(attempt in 1:3) {
          # Failed partial transfers are restarted; completed valid files are skipped.
          if(file.exists(part))unlink(part)
          good<-tryCatch({
            h<-curl::new_handle(timeout=7200,connecttimeout=60,failonerror=TRUE,
                                useragent='Heatwave_SSA research download')
            curl::curl_download(row$source_url,part,quiet=FALSE,handle=h)
            note<-validation(part,row$file_format)
            if(!file.rename(part,dest))stop('Cannot finalize download')
            TRUE
          },error=function(e){last<<-conditionMessage(e);FALSE})
          if(good){success<-TRUE;break}
          Sys.sleep(attempt*2)
        }
        if(!success)stop(last)
        status<-'downloaded_validated'
      }
      data.table::data.table(product=row$product,iso3=row$iso3,year=row$year,
        dataset_id=row$dataset_id,source_url=row$source_url,local_path=dest,status=status,
        bytes=file.info(dest)$size,md5=unname(tools::md5sum(dest)),validation=note,
        error='',time=as.character(Sys.time()))
    },error=function(e)data.table::data.table(product=row$product,iso3=row$iso3,year=row$year,
        dataset_id=row$dataset_id,source_url=row$source_url,local_path=dest,status='failed',
        bytes=NA_real_,md5='',validation='',error=conditionMessage(e),time=as.character(Sys.time())))
    results[[i]]<-result
    # Checkpoint after every file. Existing invalid files are reported, never overwritten.
    data.table::fwrite(data.table::rbindlist(c(list(old),results),fill=TRUE),logpath)
  }
  result<-data.table::rbindlist(results)
  print(result[,.(files=.N),by=status])
  writeLines(capture.output(sessionInfo()),file.path(META,'download_sessionInfo.txt'))
  if(any(result$status=='failed')) warning('Some downloads failed; inspect download_log.csv',call.=FALSE)
  invisible(result)
}
main()
