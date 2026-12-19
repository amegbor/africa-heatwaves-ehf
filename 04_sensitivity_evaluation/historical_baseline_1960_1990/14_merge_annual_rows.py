#!/usr/bin/env python3
"""Merge completed native-latitude row shards into annual NetCDFs; keep daily shards."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
spec=importlib.util.spec_from_file_location('core',Path(__file__).with_name('12_corrected_EHF.py'))
c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)

def merge(source,root):
    root=Path(root)
    with Dataset(source) as ds:
        _,years,_,lat,lon=c.load_axes(ds)
    unique=np.unique(years);paths=[root/'rows'/f'row_{i:04d}.nc' for i in range(len(lat))]
    missing=[str(p) for p in paths if not p.exists()]
    if missing:raise ValueError(f'{len(missing)} rows missing; first: {missing[:5]}')
    prov=c.provenance(source)
    for i,p in enumerate(paths):
        with Dataset(p) as ds:
            if json.loads(ds.provenance)!=prov:raise ValueError(f'Provenance mismatch: {p}')
            if ds.latitude!=lat[i]:raise ValueError(f'Latitude mismatch: {p}')
            np.testing.assert_equal(ds.variables['lon'][:],lon)
            np.testing.assert_equal(ds.variables['year'][:],unique)
    for season,label in enumerate(('calendar','summer')):
        final=root/f'EHF_corrected_yearly_{label}.nc'
        if final.exists():raise FileExistsError(f'Refusing to overwrite: {final}')
        temporary=Path(str(final)+'.partial')
        with Dataset(temporary,'w') as out:
            out.setncatts(dict(provenance=json.dumps(prov,sort_keys=True),Conventions='CF-1.8',
                reporting_window=label,season_note='Summer: May-Sep north of equator; Nov-Mar at/south of equator, year of start',
                event_definition='At least 3 consecutive days with finite EHF>0; globally detected before window clipping',
                metric_note='HWN counts overlapping event fragments; HWN_start counts known starts; HWD is clipped within-window duration',
                intensity_note='HWM is mean of fragment means; HWA peak of fragment with highest mean; no-event intensity missing',
                calendar_note='February 29 removed; 365_day calendar; first 32 EHF days unknown',
                missing_policy='Metrics missing unless every reporting-window day has known EHF and event membership'))
            for name,size in [('time',len(unique)),('lat',len(lat)),('lon',len(lon))]:out.createDimension(name,size)
            v=out.createVariable('lat','f8',('lat',));v[:]=lat;v.units='degrees_north';v.standard_name='latitude'
            v=out.createVariable('lon','f8',('lon',));v[:]=lon;v.units='degrees_east';v.standard_name='longitude'
            v=out.createVariable('time','i4',('time',));v[:]=(unique-unique[0])*365;v.units=f'days since {int(unique[0])}-01-01';v.calendar='365_day';v.standard_name='time'
            v=out.createVariable('year','i4',('time',));v[:]=unique;v.long_name='Reporting year; for summer, year season starts'
            for name,units in zip(c.METRICS,c.UNITS):
                v=out.createVariable(name,'f4',('time','lat','lon'),zlib=True,complevel=1,fill_value=np.nan,chunksizes=(1,1,len(lon)));v.units=units
            out.createVariable('valid_days','i2',('time','lat','lon'),zlib=True,chunksizes=(1,1,len(lon)))
            for i,p in enumerate(paths):
                with Dataset(p) as row:
                    for name in (*c.METRICS,'valid_days'):out.variables[name][:,i,:]=row.variables[name][season]
        os.replace(temporary,final)
        print('Created:',final,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',default=c.DEFAULT_ROOT+'/Data/Temperature/Africa_Temp.nc');p.add_argument('--out',default=c.DEFAULT_ROOT+'/EHF_corrected_v2_output');a=p.parse_args();merge(a.input,a.out)
