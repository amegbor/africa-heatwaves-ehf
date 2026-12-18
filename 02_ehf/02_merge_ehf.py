#!/usr/bin/env python3
"""Merge v3 latitude-row files into yearly NetCDFs with the same layout the R stages read.

Writes, in --out:
  EHF_yearly_calendar.nc, EHF_yearly_summer.nc : HWN/HWF/HWD/HWM/HWA/HWN_start + valid_days,
      dims (time, lat, lon) with a 'year' variable on 'time'; lat decreasing, as in v2.
  EHF_annual_QC.nc : annual mean Tmean and diurnal range per cell (from the row files).
Stops if any row is missing, if provenance differs between rows, or if row latitudes do
not match the temperature input. Usage:
  python 02_merge_ehf.py --out /scratch/pma311/Heatwave_SSA/EHF_v3_output
"""
import argparse
import json
from pathlib import Path
import numpy as np
from netCDF4 import Dataset, num2date

METRICS = ('HWN_EHF', 'HWF_EHF', 'HWD_EHF', 'HWM_EHF', 'HWA_EHF', 'HWN_start_EHF')
DEFAULT_ROOT = '/scratch/pma311/Heatwave_SSA'


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input', default=DEFAULT_ROOT + '/Data/Temperature/Africa_Temp.nc')
    ap.add_argument('--out', default=DEFAULT_ROOT + '/EHF_v3_output')
    ap.add_argument('--overwrite', action='store_true', help='Explicitly permit replacing existing merged outputs')
    a = ap.parse_args()
    rows_dir = Path(a.out) / 'rows'
    with Dataset(a.input) as src:
        lat = np.asarray(src.variables['lat'][:], dtype='f8')
        lon = np.asarray(src.variables['lon'][:], dtype='f8')
        tv=src.variables['time']
        expected_years=np.unique([d.year for d in num2date(tv[:],tv.units,calendar=getattr(tv,'calendar','standard'))])
    nlat = len(lat)
    paths = [rows_dir / f'row_{r:04d}.nc' for r in range(nlat)]
    missing = [p.name for p in paths if not p.exists()]
    if missing:
        raise SystemExit(f'{len(missing)} row files missing, e.g. {missing[:10]}. Re-run those array tasks.')
    # Output latitude order: decreasing (north first), matching the v2 yearly files and template.
    order = np.argsort(-lat)
    with Dataset(paths[0]) as d:
        years = np.asarray(d.variables['year'][:], dtype='i4')
        prov0 = json.loads(d.provenance)
        attrs = {k: d.getncattr(k) for k in d.ncattrs() if k not in ('provenance', 'latitude')}
        if len(d.dimensions['lon']) != len(lon) or not np.allclose(d.variables['lon'][:], lon):
            raise SystemExit('Row longitudes do not match the input file')
    if not np.array_equal(years, expected_years):
        raise SystemExit('Row years do not match input dates')
    st=Path(a.input).stat()
    if (prov0.get('input') != str(Path(a.input).resolve()) or
        prov0.get('input_bytes') != st.st_size or prov0.get('input_mtime_ns') != st.st_mtime_ns):
        raise SystemExit('Row provenance does not match the supplied temperature input')
    for r,path in enumerate(paths):
        with Dataset(path) as d:
            if json.loads(d.provenance) != prov0:
                raise SystemExit(f'Provenance differs in {path.name}')
            if not np.isclose(float(d.latitude),lat[r],rtol=0,atol=1e-8):
                raise SystemExit(f'Latitude mismatch in {path.name}')
            if not np.array_equal(d['lon'][:],lon):
                raise SystemExit(f'Longitude mismatch in {path.name}')
            if not np.array_equal(d['year'][:],years):
                raise SystemExit(f'Year mismatch in {path.name}')
    for filename in ['EHF_yearly_calendar.nc','EHF_yearly_summer.nc','EHF_annual_QC.nc']:
        if (Path(a.out)/filename).exists() and not a.overwrite:
            raise SystemExit(f'Refusing overwrite: {filename}; use --overwrite explicitly if intended')
    ny, nx = len(years), len(lon)
    for season, name in ((0, 'calendar'), (1, 'summer')):
        print('Merging', name, flush=True)
        data = {m: np.full((ny, nlat, nx), np.nan, dtype='f4') for m in METRICS}
        valid = np.zeros((ny, nlat, nx), dtype='i2')
        qc_t = np.full((ny, nlat, nx), np.nan, dtype='f4') if season == 0 else None
        qc_d = np.full((ny, nlat, nx), np.nan, dtype='f4') if season == 0 else None
        for out_i, r in enumerate(order):
            with Dataset(paths[r]) as d:
                if json.loads(d.provenance) != prov0:
                    raise SystemExit(f'Provenance differs in {paths[r].name}; all rows must come from one run')
                if abs(float(d.latitude) - lat[r]) > 1e-6:
                    raise SystemExit(f'Latitude mismatch in {paths[r].name}')
                for m in METRICS:
                    data[m][:, out_i, :] = d.variables[m][season, :, :]
                valid[:, out_i, :] = d.variables['valid_days'][season, :, :]
                if season == 0:
                    qc_t[:, out_i, :] = d.variables['qc_tmean_annual'][:]
                    qc_d[:, out_i, :] = d.variables['qc_dtr_annual'][:]
            if out_i % 100 == 0:
                print(f'  {out_i}/{nlat}', flush=True)
        target = Path(a.out) / f'EHF_yearly_{name}.nc'
        tmp = Path(str(target) + '.partial')
        with Dataset(tmp, 'w') as o:
            o.setncatts(attrs)
            o.setncattr('provenance', json.dumps(prov0, sort_keys=True))
            o.setncattr('reporting_window', 'calendar year' if season == 0 else
                        'hemispheric summer: NH May-Sep, SH Nov-Mar (labelled by start year); equator uses SH')
            o.createDimension('time', ny); o.createDimension('lat', nlat); o.createDimension('lon', nx)
            v = o.createVariable('time', 'i4', ('time',)); v[:] = (years-years[0])*365; v.units = f'days since {int(years[0])}-01-01'; v.calendar = '365_day'; v.standard_name = 'time'
            o.createVariable('year', 'i4', ('time',))[:] = years
            v = o.createVariable('lat', 'f8', ('lat',)); v[:] = lat[order]; v.units = 'degrees_north'
            v = o.createVariable('lon', 'f8', ('lon',)); v[:] = lon; v.units = 'degrees_east'
            units = dict(HWN_EHF='count', HWF_EHF='days', HWD_EHF='days', HWM_EHF='degC2', HWA_EHF='degC2', HWN_start_EHF='count')
            for m in METRICS:
                v = o.createVariable(m, 'f4', ('time', 'lat', 'lon'), zlib=True, complevel=4,
                                     chunksizes=(1, nlat, nx), fill_value=np.nan)
                v[:] = data[m]; v.units = units[m]
            v = o.createVariable('valid_days', 'i2', ('time', 'lat', 'lon'), zlib=True, complevel=4, chunksizes=(1, nlat, nx))
            v[:] = valid
        tmp.replace(target)
        print('Wrote', target, flush=True)
        if season == 0:
            qtarget = Path(a.out) / 'EHF_annual_QC.nc'
            with Dataset(str(qtarget) + '.partial', 'w') as o:
                o.setncattr('provenance', json.dumps(prov0, sort_keys=True))
                o.createDimension('time', ny); o.createDimension('lat', nlat); o.createDimension('lon', nx)
                o.createVariable('year', 'i4', ('time',))[:] = years
                o.createVariable('lat', 'f8', ('lat',))[:] = lat[order]
                o.createVariable('lon', 'f8', ('lon',))[:] = lon
                for vn, arr in (('tmean_annual', qc_t), ('dtr_annual', qc_d)):
                    v = o.createVariable(vn, 'f4', ('time', 'lat', 'lon'), zlib=True, complevel=4,
                                         chunksizes=(1, nlat, nx), fill_value=np.nan)
                    v[:] = arr; v.units = 'degC'
            Path(str(qtarget) + '.partial').replace(qtarget)
            print('Wrote', qtarget, flush=True)
        del data, valid


if __name__ == '__main__':
    main()
