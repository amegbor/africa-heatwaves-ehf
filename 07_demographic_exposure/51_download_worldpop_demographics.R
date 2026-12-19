# Inventory/download only. Source this file; do not source the helper separately.
(function() {
  of <- unlist(lapply(sys.frames(),function(f)if(!is.null(f$ofile))f$ofile else NULL))
  here <- if(length(of))dirname(normalizePath(tail(of,1),mustWork=TRUE)) else Sys.getenv('DEMOG_SCRIPTS',getwd())
  source(file.path(here,'50_demographic_helpers.R'),local=TRUE)
  wpd_need(c('data.table','jsonlite','curl','terra')); library(data.table)
  cfg <- wpd_config(); scope <- wpd_scope(cfg)
  for (p in c(cfg$base,cfg$meta,file.path(cfg$meta,'api_cache'))) dir.create(p,recursive=TRUE,showWarnings=FALSE)
  mode <- Sys.getenv('DEMOG_MODE','inventory')
  if (!mode %in% c('inventory','download','both')) stop('DEMOG_MODE must be inventory, download or both')
  refresh <- tolower(Sys.getenv('DEMOG_REFRESH','false'))=='true'
  get_text <- function(url, key) {
    cp <- file.path(cfg$meta,'api_cache',paste0(key,'.txt'))
    if (file.exists(cp) && !refresh) return(paste(readLines(cp,warn=FALSE),collapse='\n'))
    last <- ''
    for (attempt in 1:4) {
      txt <- tryCatch({
        h <- curl::new_handle(timeout=180,connecttimeout=30,useragent='Africa EHF demographic exposure research')
        z <- curl::curl_fetch_memory(url,handle=h)
        if (z$status_code!=200) stop('HTTP ',z$status_code)
        rawToChar(z$content)
      },error=function(e){last<<-conditionMessage(e);NULL})
      if(!is.null(txt)) {writeLines(txt,cp,useBytes=TRUE);return(txt)}
      Sys.sleep(attempt)
    }
    stop('Catalogue request failed; this is not a missing-country result: ',url,' / ',last)
  }
  get_json <- function(url,key) {
    j <- jsonlite::fromJSON(get_text(url,key),simplifyVector=FALSE)
    if(is.null(j$data)) stop('Catalogue response has no data field: ',url)
    for(k in c('next','next_page','has_more')) {
      v <- j[[k]]
      if(!is.null(v) && length(v) && !identical(v,FALSE) && !identical(v,'') && !identical(v,0L))
        stop('Pagination detected; catalogue adapter needs updating: ',url)
    }
    j$data
  }
  scalar <- function(x) if(is.null(x)||!length(x)) '' else as.character(unlist(x))[1]
  api <- 'https://hub.worldpop.org/rest/data'
  if(mode %in% c('inventory','both')) {
    rows <- list()
    for(cc in scope$iso) {
      message('Age-sex catalogue: ',cc)
      recs <- get_json(paste0(api,'/age_structures/G2_CN_Age_R25A_1km?iso3=',cc),paste0('age_',cc))
      found <- list()
      for(rec in recs) {
        if(toupper(scalar(rec$iso3)) != cc) stop('Country-filter mismatch in age catalogue')
        if(!as.integer(scalar(rec$popyear)) %in% cfg$age_years) next
        for(url in unique(as.character(unlist(rec$files)))) {
          p <- wpd_parse_age(url); if(is.null(p)) next
          if(p$iso3!=cc || p$year!=as.integer(scalar(rec$popyear))) stop('Filename/catalogue year or country mismatch')
          if(!p$age %in% wpd_age_codes) stop('Unexpected age code: ',p$age)
          found[[length(found)+1L]] <- data.table(iso3=cc,year=p$year,sex=p$sex,age=p$age,url=url)
        }
      }
      f <- if(length(found))rbindlist(found) else data.table(iso3=character(),year=integer(),sex=character(),age=character(),url=character())
      if(anyDuplicated(f[,.(iso3,year,sex,age)]))stop('Duplicate age/sex links for ',cc)
      e <- CJ(iso3=cc,year=cfg$age_years,sex=c('f','m'),age=wpd_age_codes)
      e <- merge(e,f,by=c('iso3','year','sex','age'),all.x=TRUE)
      e[,`:=`(product='AgeSex_Global2_R2025A_UA_1km',doi='10.5258/SOTON/WP00842')]
      rows[[length(rows)+1L]] <- e
      message('Total-population benchmark catalogue: ',cc)
      recs <- get_json(paste0(api,'/pop/G2_CN_POP_R25A_1km?iso3=',cc),paste0('total_',cc))
      for(yy in cfg$age_years) {
        links <- character()
        for(rec in recs) {
          if(toupper(scalar(rec$iso3))!=cc)stop('Country-filter mismatch in population catalogue')
          if(!as.integer(scalar(rec$popyear)) %in% yy)next
          urls <- as.character(unlist(rec$files))
          links <- c(links,urls[grepl(paste0('^',tolower(cc),'_pop_',yy,'_CN_1km_R2025A_UA_v1[.]tif$'),basename(urls),ignore.case=TRUE)])
        }
        links <- unique(links)
        if(length(links)>1L)stop('Duplicate benchmark population files')
        rows[[length(rows)+1L]] <- data.table(iso3=cc,year=yy,sex='t',age='all',
          url=if(length(links))links else NA_character_,product='Population_Global2_R2025A_UA_1km',doi='10.5258/SOTON/WP00840')
      }
    }
    if(cfg$include_pregnancy)for(yy in cfg$pregnancy_years) {
      if(!yy %in% c(2000,2005,2010,2015,2017,2020))stop('Unsupported pregnancy reference year: ',yy)
      base <- paste0('https://data.worldpop.org/GIS/Pregnancies/Malaria_project/v3/',yy,'/')
      html <- get_text(base,paste0('pregnancy_',yy))
      href <- regmatches(html,gregexpr('href=["\x27][^"\x27]+["\x27]',html,perl=TRUE))[[1]]
      href <- sub('^href=["\x27]','',href);href <- sub('["\x27]$','',href)
      href <- unique(href[grepl(paste0('^[A-Z]{3}_P_1km_',yy,'[.]TIF$'),href,ignore.case=TRUE)])
      for(cc in scope$iso) {
        target <- href[toupper(substr(href,1,3))==cc]
        if(length(target)>1L)stop('Duplicate pregnancy raster: ',cc,' ',yy)
        rows[[length(rows)+1L]] <- data.table(iso3=cc,year=yy,sex='na',age='na',
          url=if(length(target))paste0(base,target) else NA_character_,
          product='Pregnancies_v3_1km',doi='10.5258/SOTON/WP00719')
      }
    }
    m <- rbindlist(rows,fill=TRUE)
    m[,available:=!is.na(url) & nzchar(url)]
    m[,filename:=ifelse(available,basename(url),'')]
    m[,local_path:=ifelse(available,file.path(cfg$base,product,iso3,year,filename),'')]
    # Reuse exactly matching files in the existing population manifest, where present.
    for(i in which(m$product=='Population_Global2_R2025A_UA_1km' & m$available)) {
      old <- scope$old[iso3==m$iso3[i] & year==m$year[i]]
      old <- old[basename(local_path)==m$filename[i] & file.exists(local_path)]
      if(nrow(old)>1L)stop('Ambiguous existing benchmark path')
      if(nrow(old)==1L)m$local_path[i] <- old$local_path[1]
    }
    m[,catalogue_note:=ifelse(available,'Explicit catalogue link','No matching raster in this product catalogue')]
    m[,inventory_time_utc:=format(Sys.time(),tz='UTC',usetz=TRUE)]
    setorder(m,product,iso3,year,sex,age)
    wpd_write(m,cfg$manifest)
    wpd_write(m[available==FALSE],file.path(cfg$meta,'unavailable_catalogue_entries.csv'))
    jsonlite::write_json(list(age_years=cfg$age_years,pregnancy_years=cfg$pregnancy_years,
      include_pregnancy=cfg$include_pregnancy,iso3=scope$iso),file.path(cfg$meta,'inventory_config.json'),auto_unbox=TRUE,pretty=TRUE)
    print(m[,.(expected=.N,available=sum(available)),by=product])
    message('Inventory saved: ',cfg$manifest)
  }
  if(mode=='inventory') {message('No rasters downloaded. Set DEMOG_MODE=download and source again.');return(invisible(NULL))}
  if(!file.exists(cfg$manifest))stop('Run DEMOG_MODE=inventory first')
  m <- fread(cfg$manifest,colClasses=list(character=c('sex','age')))
  m <- m[available==TRUE & iso3 %in% scope$iso &
    ((product!='Pregnancies_v3_1km' & year %in% cfg$age_years) |
     (product=='Pregnancies_v3_1km' & cfg$include_pregnancy & year %in% cfg$pregnancy_years))]
  cap <- Sys.getenv('DEMOG_MAX_FILES','')
  if(nzchar(cap)) {cap<-as.integer(cap);if(is.na(cap)||cap<1)stop('Invalid DEMOG_MAX_FILES');m<-head(m,cap)}
  log_path <- file.path(cfg$meta,'demographic_download_log.csv')
  log <- if(file.exists(log_path))fread(log_path) else data.table()
  previous <- new.env(parent=emptyenv())
  if(nrow(log)) {
    good <- log[status %in% c('downloaded_validated','existing_validated'),.SD[.N],by=local_path]
    for(j in seq_len(nrow(good)))assign(good$local_path[j],good[j],envir=previous)
  }
  failed <- 0L
  for(i in seq_len(nrow(m))) {
    rec <- m[i];p <- rec$local_path
    message(i,'/',nrow(m),' ',rec$product,' ',rec$iso3,' ',rec$year,' ',rec$sex,' ',rec$age)
    status <- 'failed';err <- '';hash <- '';bytes <- NA_real_
    tryCatch({
      if(file.exists(p)) {
        prev <- if(exists(p,envir=previous,inherits=FALSE))get(p,envir=previous) else data.table()
        hash <- unname(tools::md5sum(p))
        if(!nrow(prev) || is.na(prev$md5[1]) || hash!=prev$md5[1])wpd_validate_raster(p)
        status <- 'existing_validated'
      } else {
        dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE)
        part <- paste0(p,'.partial');last <- ''
        for(attempt in 1:4) {
          ok <- tryCatch({
            curl::curl_download(rec$url,part,quiet=TRUE,handle=curl::new_handle(timeout=1800,connecttimeout=30,failonerror=TRUE))
            wpd_validate_raster(part);TRUE
          },error=function(e){last<<-conditionMessage(e);FALSE})
          if(ok)break
          Sys.sleep(attempt)
        }
        if(!ok)stop(last)
        hash <- unname(tools::md5sum(part))
        if(!file.rename(part,p))stop('Could not commit validated download')
        status <- 'downloaded_validated'
      }
      bytes <- file.info(p)$size
    },error=function(e){err<<-conditionMessage(e);failed<<-failed+1L})
    entry <- data.table(product=rec$product,iso3=rec$iso3,year=rec$year,sex=rec$sex,age=rec$age,
       local_path=p,url=rec$url,status=status,bytes=bytes,md5=hash,error=err,time_utc=format(Sys.time(),tz='UTC',usetz=TRUE))
    fwrite(entry,log_path,append=file.exists(log_path),col.names=!file.exists(log_path),na='')
    if(status!='failed')assign(p,entry,envir=previous)
    if(status=='failed')warning(err,call.=FALSE)
  }
  if(failed)stop(failed,' downloads failed; see demographic_download_log.csv. Resume by sourcing again.')
  message('Download pass finished. Existing validated files were retained.')
})()
