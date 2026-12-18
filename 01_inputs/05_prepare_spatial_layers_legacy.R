# Updated for /scratch/pma311/Heatwave_SSA and categorical 0.1-degree GeoTIFFs.
# Standalone; compatible filenames/schema for stages 02 and 03.
# Do not run old analyses until this stage completes and QC is reviewed.
main <- function() {
 for(pkg in c('ncdf4','terra','sf','data.table')) if(!requireNamespace(pkg,quietly=TRUE)) stop('Missing package: ',pkg)
 ROOT <- Sys.getenv('HEATWAVE_PROJECT','/scratch/pma311/Heatwave_SSA')
 OUT <- file.path(ROOT,'Analysis_Africa_v1')
 for(d in c('qc','spatial','tables','trends','figures','cache')) dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
 # Align subsequent original scripts' configuration with this project.
 Sys.setenv(HEATWAVE_ROOT=ROOT,HEATWAVE_SCRIPTS=file.path(ROOT,'Heatwave_Africa_scripts'))
 terra::terraOptions(memfrac=0.3,tempdir=file.path(OUT,'cache'))
 boundary <- file.path(ROOT,'Data','Boundaries','afr_g2014_2013_1.zip')
 ehf <- file.path(ROOT,'EHF_heatwaves____yearly_summer.nc')
 periods <- c('1961_1990','1991_2020')
 kgpaths <- file.path(ROOT,paste0('koppen_geiger_',periods,'_0p1.tif'))
 required <- c(boundary,ehf,kgpaths)
 if(any(!file.exists(required))) stop('Missing inputs: ',paste(required[!file.exists(required)],collapse='; '))
 if(length(list.files(file.path(OUT,'trends'),pattern='[.]csv$'))) stop('Existing trend results found. Use a fresh output directory or relocate old results before rebuilding spatial inputs.')
 old_s2 <- sf::sf_use_s2(); on.exit(sf::sf_use_s2(old_s2),add=TRUE)
 # Planar repair after projection avoids previously observed spherical edge errors.
 sf::sf_use_s2(FALSE)
 nc <- ncdf4::nc_open(ehf)
 g <- tryCatch({
  lon<-ncdf4::ncvar_get(nc,'lon'); lat<-ncdf4::ncvar_get(nc,'lat'); years<-ncdf4::ncvar_get(nc,'time')
  dx<-median(diff(sort(lon))); dy<-median(diff(sort(lat)))
  if(any(abs(diff(sort(lon))-dx)>1e-4)||any(abs(diff(sort(lat))-dy)>1e-4)) stop('Nonregular grid')
  template<-terra::rast(ncols=length(lon),nrows=length(lat),xmin=min(lon)-dx/2,xmax=max(lon)+dx/2,ymin=min(lat)-dy/2,ymax=max(lat)+dy/2,crs='EPSG:4326')
  ix<-order(lon); iy<-order(lat,decreasing=TRUE)
  years[!is.finite(years)|abs(years)>1e6]<-NA_real_
  keep<-which(!is.na(years)&years>=1960&years<=2023)
  if(!identical(as.integer(years[keep]),1960:2023)) stop('Unexpected time labels')
  x<-ncdf4::ncvar_get(nc,'HWF_EHF',start=c(1,1,keep[1]),count=c(-1,-1,1))
  a<-ncdf4::ncatt_get(nc,'HWF_EHF');x[!is.finite(x)|abs(x)>1e20]<-NA_real_
  for(s in unlist(a[c('_FillValue','missing_value')],use.names=FALSE)) if(is.finite(s))x[which(x==s)]<-NA_real_
  if(any(x<0,na.rm=TRUE))stop('Negative HWF after missing-value cleanup')
  # lon varies fastest in both this array and terra row-major cell order.
  terra::values(template)<-as.vector(x[ix,iy])
  list(template=template,ix=ix,iy=iy,years=years,keep=keep)
 },finally=ncdf4::nc_close(nc))
 template<-g$template
 valid<-template;terra::values(valid)<-ifelse(is.na(terra::values(template,mat=FALSE)),NA_real_,1)
 names(valid)<-'valid'
 blank<-template;terra::values(blank)<-NA_real_
 terra::writeRaster(blank,file.path(OUT,'spatial','template.tif'),overwrite=TRUE)
 terra::writeRaster(valid,file.path(OUT,'spatial','valid_mask.tif'),overwrite=TRUE)
 metadata<-g;metadata$template<-NULL
 saveRDS(metadata,file.path(OUT,'spatial','grid_metadata.rds'))
 # Diagnostic orientation check: these HWF values must match the source array.
 data.table::fwrite(head(data.table::data.table(cell=seq_len(terra::ncell(template)),HWF_1960=terra::values(template,mat=FALSE))[!is.na(HWF_1960)],10),file.path(OUT,'qc','orientation_sample.csv'))
 message('Reading/repairing ADM1 boundaries')
 a<-sf::st_read(paste0('/vsizip/',normalizePath(boundary),'/afr_g2014_2013_1.shp'),quiet=TRUE)
 needed<-c('ADM0_CODE','ADM0_NAME','ADM1_CODE','ADM1_NAME','REGION')
 if(!all(needed%in%names(a)))stop('Boundary attributes differ from expected')
 regions<-c('Eastern Africa','Middle Africa','Southern Africa','Western Africa')
 a<-a[!is.na(a$CONTINENT) & trimws(a$CONTINENT)=='Africa',]
 if(!nrow(a)) stop('No African polygons selected')
 a$ADM0_NAME[a$ADM0_CODE==66]<-"Côte d'Ivoire"
 a$ADM0_NAME[a$ADM0_CODE==235]<-'Eswatini';a$ADM0_NAME[a$ADM0_CODE==47]<-'Cabo Verde'
 a<-sf::st_transform(sf::st_make_valid(sf::st_transform(a,6933)),4326)
 if(any(sf::st_is_empty(a))) stop('Empty ADM1 geometries after repair')
 sf::st_write(a,file.path(OUT,'spatial','adm1_ssa.gpkg'),delete_dsn=TRUE,quiet=TRUE)
 lookup<-unique(sf::st_drop_geometry(a)[,c('ADM0_CODE','ADM0_NAME','REGION')])
 data.table::fwrite(lookup,file.path(OUT,'tables','country_lookup.csv'))
 message('Extracting fractional administrative intersections')
 area<-terra::cellSize(valid,unit='km');names(area)<-'cell_km2'
 ex<-data.table::as.data.table(terra::extract(c(valid,area),terra::vect(a),exact=TRUE,cells=TRUE))
 if(!'fraction'%in%names(ex))stop('terra extraction did not provide fractional coverage')
 ex<-ex[!is.na(valid)&!is.na(cell)&fraction>0]
 ex[,country_code:=a$ADM0_CODE[ID]];ex[,adm1_code:=a$ADM1_CODE[ID]]
 ex[,weight_km2:=cell_km2*fraction]
 data.table::fwrite(ex[,.(ID,cell,country_code,adm1_code,weight_km2)],file.path(OUT,'spatial','admin_cell_weights.csv'))
 w<-ex[,.(raw_km2=sum(weight_km2)),by=cell];av<-terra::values(area,mat=FALSE)
 w[,cell_km2:=av[cell]];w[,overlap_excess_km2:=pmax(0,raw_km2-cell_km2)]
 data.table::fwrite(w[overlap_excess_km2>0.01],file.path(OUT,'qc','admin_overlap_cells.csv'))
 # Africa union approximation caps overlapping administrative fragments per cell.
 w[,ssa_km2:=pmin(raw_km2,cell_km2)]
 data.table::fwrite(w[,.(cell,ssa_km2)],file.path(OUT,'spatial','ssa_cell_weights.csv'))
 data.table::fwrite(ex[,.(covered_km2=sum(weight_km2)),by=country_code],file.path(OUT,'qc','covered_area_by_country.csv'))
 country_audit<-merge(data.table::as.data.table(lookup),ex[,.(covered_km2=sum(weight_km2)),by=country_code],by.x='ADM0_CODE',by.y='country_code',all.x=TRUE)
 country_audit[is.na(covered_km2),covered_km2:=0]
 data.table::fwrite(country_audit,file.path(OUT,'qc','all_country_coverage.csv'))
 ssa<-valid;z<-rep(NA_real_,terra::ncell(ssa));z[w$cell]<-1;terra::values(ssa)<-z
 terra::writeRaster(ssa,file.path(OUT,'spatial','ssa_valid_mask.tif'),overwrite=TRUE)
 kglabels<-c('Af','Am','Aw','BWh','BWk','BSh','BSk','Csa','Csb','Csc','Cwa','Cwb','Cwc','Cfa','Cfb','Cfc','Dsa','Dsb','Dsc','Dsd','Dwa','Dwb','Dwc','Dwd','Dfa','Dfb','Dfc','Dfd','ET','EF')
 data.table::fwrite(data.table::data.table(code=1:30,class=kglabels),file.path(OUT,'tables','koppen_legend.csv'))
 kgvals<-list();counts<-list()
 for(j in seq_along(periods)) {
  period<-periods[j];message('Aligning categorical Koppen map: ',period)
  r<-terra::rast(kgpaths[j])
  if(terra::nlyr(r)!=1||!nzchar(terra::crs(r)))stop('Koppen must be one layer with known CRS')
  data.table::fwrite(data.table::data.table(period=period,x_resolution=terra::res(r)[1],y_resolution=terra::res(r)[2],crs=terra::crs(r)),file.path(OUT,'qc',paste0('koppen_input_',period,'.csv')))
  r<-terra::crop(r,terra::ext(template),snap='out')
  # Nearest category at heatwave centre: no invented subcell climate fractions.
  aligned<-terra::project(r,template,method='near')
  kv<-terra::values(aligned,mat=FALSE)
  bad<-!is.na(kv)&(!kv%in%1:30 | abs(kv-round(kv))>1e-6)
  if(any(bad))stop('Unexpected Koppen codes: ',paste(unique(kv[bad]),collapse=','))
  terra::values(aligned)<-kv;names(aligned)<-'kg_class'
  terra::writeRaster(aligned,file.path(OUT,'spatial',paste0('kg_class_',period,'.tif')),overwrite=TRUE)
  kgvals[[period]]<-kv
  d<-w[,.(cell,ssa_km2)];d[,code:=kv[cell]];d[,class:=kglabels[code]]
  counts[[period]]<-d[,.(cells=.N,area_km2=sum(ssa_km2)),by=.(code,class)][,period:=period]
  data.table::fwrite(d,file.path(OUT,'spatial',paste0('ssa_cell_climate_',period,'.csv')))
  # Backward-compatible 30-layer membership stack for original 03.
  # 0/1 indicators here are CLASS MEMBERSHIP, not fine-resolution fractions.
  files<-character(30)
  for(code in 1:30) {
   binary<-aligned;terra::values(binary)<-ifelse(is.na(kv),NA_real_,as.numeric(kv==code));names(binary)<-paste0('KG',code)
   files[code]<-file.path(OUT,'cache',paste0('membership_',period,'_',code,'.tif'))
   terra::writeRaster(binary,files[code],overwrite=TRUE)
  }
  stack<-terra::rast(files)
  terra::writeRaster(stack,file.path(OUT,'spatial',paste0('kg_fractions_',period,'.tif')),overwrite=TRUE)
  support<-data.table::data.table(period=period,ssa_cells=nrow(w),unclassified_cells=sum(is.na(kv[w$cell])),unclassified_km2=sum(w$ssa_km2[is.na(kv[w$cell])]))
  data.table::fwrite(support,file.path(OUT,'qc',paste0('climate_support_',period,'.csv')))
  png(file.path(OUT,'figures',paste0('QC_koppen_',period,'.png')),width=1600,height=1200,res=150)
  tryCatch({terra::plot(terra::mask(aligned,ssa),main=paste('Assigned Koppen class:',period));terra::plot(terra::vect(a),add=TRUE,border='grey40',lwd=0.2)},finally=dev.off())
 }
 summary<-data.table::rbindlist(counts);data.table::fwrite(summary,file.path(OUT,'tables','koppen_area_summary.csv'))
 change<-w[,.(cell,ssa_km2)]
 change[,baseline:=kgvals[['1961_1990']][cell]];change[,recent:=kgvals[['1991_2020']][cell]]
 transition<-change[!is.na(baseline)&!is.na(recent),.(cells=.N,area_km2=sum(ssa_km2)),by=.(baseline,recent)]
 data.table::fwrite(transition,file.path(OUT,'tables','koppen_transition_areas.csv'))
 writeLines(c('Climate assignment: nearest category at heatwave grid centre.',
 'kg_fractions files contain 0/1 membership, NOT subcell fractions.',
 'Administrative areas use fractional intersections; region uses capped summed fractions.',
 'Inspect admin_overlap_cells.csv before country/ADM1 interpretation.',
 'Scope: every African boundary unit intersecting valid EHF cells; legacy ssa filenames now contain Africa-wide weights.',
 'Classification changes compare two fixed maps, not annual zone trajectories.',
 'Daily EHF and WorldPop inputs are not read by this stage.'),file.path(OUT,'qc','spatial_method_notes.txt'))
 writeLines(capture.output(sessionInfo()),file.path(OUT,'qc','spatial_sessionInfo.txt'))
 print(summary)
 message('01 complete: ',OUT,'\nInspect QC_koppen PNGs, climate support, and overlap audit before stage 02.')
 invisible(summary)
}
main()
