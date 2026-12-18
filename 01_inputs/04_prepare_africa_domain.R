# Run once. Exact fractional administrative areas, native grid and categorical KG.
script_dir <- Sys.getenv('EHF_TREND_SCRIPTS',file.path(Sys.getenv('HEATWAVE_PROJECT','/scratch/pma311/Heatwave_SSA'),'Africa_corrected_trends_v2'))
source(file.path(script_dir,'01_config_helpers.R'))
need(c('ncdf4','terra','sf','data.table'))
prepare_domain <- function() {
  nc<-ncdf4::nc_open(input_file('calendar'));on.exit(ncdf4::nc_close(nc))
  a<-get_axes(nc);k<-match(1961,a$years)
  native<-ncdf4::ncvar_get(nc,'HWF_EHF',start=c(1,1,k),count=c(-1,-1,1))
  dx<-median(diff(a$lon));dy<-abs(median(diff(a$lat)))
  template<-terra::rast(nrows=length(a$lat),ncols=length(a$lon),xmin=min(a$lon)-dx/2,xmax=max(a$lon)+dx/2,
    ymin=min(a$lat)-dy/2,ymax=max(a$lat)+dy/2,crs='EPSG:4326')
  area<-terra::cellSize(template,unit='km');names(area)<-'cell_area_km2'
  archive<-file.path(ROOT,'Data','Boundaries','afr_g2014_2013_1.zip')
  stopifnot(file.exists(archive))
  message('Repairing ADM1 geometries in equal-area coordinates')
  b<-sf::st_read(paste0('/vsizip/',archive,'/afr_g2014_2013_1.shp'),quiet=TRUE)
  b<-b[!is.na(b$CONTINENT)&b$CONTINENT=='Africa',]
  b<-sf::st_transform(sf::st_make_valid(sf::st_transform(b,6933)),4326)
  b<-b[!sf::st_is_empty(b),]
  message('Calculating exact cell intersections; this may take several minutes')
  raw<-data.table::as.data.table(terra::extract(area,terra::vect(b),cells=TRUE,exact=TRUE))
  stopifnot(all(c('ID','cell','fraction','cell_area_km2') %in% names(raw)))
  raw<-raw[is.finite(cell)&is.finite(fraction)&fraction>0&is.finite(cell_area_km2)]
  raw<-raw[is.finite(as.vector(native)[cell])]
  raw[,country_code:=as.character(b$ADM0_CODE[ID])]
  raw[,country_name:=as.character(b$ADM0_NAME[ID])]
  raw[,weight_km2:=fraction*cell_area_km2]
  weights<-raw[,list(weight_km2=sum(weight_km2)),by=list(cell,country_code,country_name)]
  sums<-weights[,list(sum_admin_km2=sum(weight_km2)),by=cell]
  sums[,cell_area_km2:=as.vector(terra::values(area,mat=FALSE))[cell]]
  sums[,overlap_km2:=pmax(0,sum_admin_km2-cell_area_km2)]
  write_csv(sums[overlap_km2>0],file.path(OUT,'qc','administrative_overlap.csv'))
  # Cap summed administrative area per cell to its physical area, preserving shares.
  weights<-merge(weights,sums[,list(cell,scale=pmin(1,cell_area_km2/sum_admin_km2))],by='cell')
  weights[,weight_km2:=weight_km2*scale];weights[,scale:=NULL]
  cells<-weights[,list(Africa_km2=sum(weight_km2)),by=cell];data.table::setorder(cells,cell)
  xy<-terra::xyFromCell(template,cells$cell);cells[,lon:=xy[,1]];cells[,lat:=xy[,2]]
  for(period in c('1961_1990','1991_2020')) {
    kgpath<-file.path(ROOT,paste0('koppen_geiger_',period,'_0p1.tif'));stopifnot(file.exists(kgpath))
    kg<-terra::resample(terra::rast(kgpath),template,method='near')
    values<-as.numeric(terra::values(kg,mat=FALSE))[cells$cell]
    stopifnot(all(is.na(values)|values %in% 1:30))
    cells[,(paste0('kg_',period)):=values]
    kgmask<-template;vv<-rep(NA_real_,terra::ncell(template));vv[cells$cell]<-values;terra::values(kgmask)<-vv
    terra::writeRaster(kgmask,file.path(OUT,'spatial',paste0('Koppen_',period,'.tif')),overwrite=TRUE)
  }
  write_csv(weights,file.path(OUT,'spatial','country_cell_weights.csv'))
  write_csv(cells,file.path(OUT,'spatial','Africa_cells.csv'))
  terra::values(template)<-NA_real_
  terra::writeRaster(template,file.path(OUT,'spatial','template.tif'),overwrite=TRUE)
  saveRDS(a,file.path(OUT,'spatial','axes.rds'))
  write_csv(legend_kg,file.path(OUT,'spatial','Koppen_legend.csv'))
  support<-data.table::rbindlist(lapply(c('1961_1990','1991_2020'),function(p){
    x<-cells[,list(cells=.N,area_km2=sum(Africa_km2)),by=list(code=get(paste0('kg_',p)))];x[,period:=p];x
  }))
  support<-merge(support,legend_kg,by='code',all.x=TRUE)
  write_csv(support,file.path(OUT,'qc','climate_support.csv'))
  writeLines(c('Domain: African ADM1 intersections with finite corrected 1961 HWF.',
    'Not all land within the NetCDF extent is Africa; Arabian and European cells are excluded.',
    'Koppen membership is nearest-neighbour categorical assignment on the heat grid, not subcell class fractions.',
    'Admin overlaps are proportionally capped per cell; inspect administrative_overlap.csv.',
    'Country boundary edition is fixed; disputed units retain the source attribution.',
    'No-data islands and offshore parts outside the heat grid remain excluded.'),file.path(OUT,'spatial','domain_notes.txt'))
  message('Domain prepared: ',nrow(cells),' supported cells; ',round(sum(cells$Africa_km2)),' km2')
}
prepare_domain()
