"""06_merge_temperature.py

Merges the yearly ERA5-Land files written by 01_download_era5land_temperature.py
(era5land_tmin_YYYY.nc and era5land_tmax_YYYY.nc) into the single input file read by
02_ehf/01_compute_ehf.py (Africa_Temp.nc), and checks the result.

The Africa_Temp.nc used in the study was assembled on Torch before this repository was collected.
This script reproduces that step from the downloaded files and checks the output against the
requirements of 01_compute_ehf.py; it has been tested on small synthetic files, not on the full record.

Output layout (what 01_compute_ehf.py expects):
  - variables tmin and tmax, dimensions (time, lat, lon), units K, float32
  - time: consecutive daily values, 'days since 1960-01-01 00:00:00', standard (Gregorian) calendar,
    from 1 January of the first year to 31 December of the last year, no gaps or duplicates
  - lat and lon: the native ERA5-Land 0.1-degree coordinates, copied unchanged (strictly monotonic)

Checks after writing:
  - number of days (23,742 for 1960-2024), first and last date, no gaps or duplicates
  - identical lat/lon grids in every yearly file
  - tmin <= tmax wherever both are finite (checked one year at a time)

Usage:
  python 06_merge_temperature.py --raw /path/to/Data/Temperature/raw --out /path/to/Data/Temperature/Africa_Temp.nc
  python 06_merge_temperature.py --raw ... --out ... --years 1960 2024     # first and last year
"""
import argparse
import datetime as dt
from pathlib import Path

import numpy as np
from netCDF4 import Dataset, date2num, num2date

TIME_UNITS = 'days since 1960-01-01 00:00:00'
VAR_CANDIDATES = ('t2m', '2t', 'tmin', 'tmax', 'mn2t', 'mx2t')
TIME_CANDIDATES = ('valid_time', 'time')
LAT_CANDIDATES = ('latitude', 'lat')
LON_CANDIDATES = ('longitude', 'lon')


def pick(ds, candidates, what):
    for name in candidates:
        if name in ds.variables:
            return name
    raise KeyError(f'{what}: none of {candidates} found in {ds.filepath()}')


def read_year(path):
    """Return dates, lat, lon and the temperature array (time, lat, lon) of one yearly file, in K."""
    with Dataset(path) as ds:
        tname = pick(ds, TIME_CANDIDATES, 'time')
        vname = pick(ds, VAR_CANDIDATES, 'temperature variable')
        latn, lonn = pick(ds, LAT_CANDIDATES, 'latitude'), pick(ds, LON_CANDIDATES, 'longitude')
        t = ds.variables[tname]
        dates = num2date(t[:], t.units, calendar=getattr(t, 'calendar', 'standard'),
                         only_use_cftime_datetimes=False, only_use_python_datetimes=True)
        dates = [dt.date(d.year, d.month, d.day) for d in dates]
        v = ds.variables[vname]
        dims = v.dimensions
        if len(dims) != 3 or dims[0] != tname or dims[1] != latn or dims[2] != lonn:
            raise ValueError(f'{path.name}: expected {vname}({tname},{latn},{lonn}), found {dims}')
        units = getattr(v, 'units', '')
        if units != 'K':
            raise ValueError(f'{path.name}: expected units K for {vname}, found {units!r}')
        data = np.ma.filled(v[:], np.nan).astype('float32')
        return dates, np.asarray(ds.variables[latn][:]), np.asarray(ds.variables[lonn][:]), data


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--raw', required=True, help='folder holding era5land_tmin_YYYY.nc and era5land_tmax_YYYY.nc')
    ap.add_argument('--out', required=True, help='path of the merged file (Africa_Temp.nc)')
    ap.add_argument('--years', type=int, nargs=2, default=[1960, 2024], metavar=('FIRST', 'LAST'))
    a = ap.parse_args()
    raw, out = Path(a.raw), Path(a.out)
    years = list(range(a.years[0], a.years[1] + 1))
    missing = [f'era5land_{s}_{y}.nc' for y in years for s in ('tmin', 'tmax') if not (raw / f'era5land_{s}_{y}.nc').exists()]
    if missing:
        raise FileNotFoundError(f'{len(missing)} yearly files missing, e.g. {missing[:4]}')
    expected = (dt.date(years[-1], 12, 31) - dt.date(years[0], 1, 1)).days + 1
    if out.exists():
        raise FileExistsError(f'{out} exists; remove it or choose another --out')
    tmp = out.with_suffix(out.suffix + '.part')
    lat0 = lon0 = None
    pos = 0
    with Dataset(tmp, 'w', format='NETCDF4') as dst:
        for y in years:
            d_lo, lat, lon, lo = read_year(raw / f'era5land_tmin_{y}.nc')
            d_hi, lat_h, lon_h, hi = read_year(raw / f'era5land_tmax_{y}.nc')
            if d_lo != d_hi or not (np.array_equal(lat, lat_h) and np.array_equal(lon, lon_h)):
                raise ValueError(f'{y}: tmin and tmax files differ in dates or grid')
            first, last = dt.date(y, 1, 1), dt.date(y, 12, 31)
            full = [first + dt.timedelta(days=i) for i in range((last - first).days + 1)]
            if d_lo != full:
                raise ValueError(f'{y}: dates are not the complete, ordered days of the year')
            both = np.isfinite(lo) & np.isfinite(hi)
            if np.any(lo[both] > hi[both]):
                raise ValueError(f'{y}: tmin > tmax in {int(np.sum(lo[both] > hi[both]))} values')
            if lat0 is None:
                for a_ in (lat, lon):
                    if not np.isfinite(a_).all() or not (np.all(np.diff(a_) > 0) or np.all(np.diff(a_) < 0)):
                        raise ValueError('lat/lon must be finite and strictly monotonic')
                lat0, lon0 = lat, lon
                dst.createDimension('time', None)
                dst.createDimension('lat', len(lat))
                dst.createDimension('lon', len(lon))
                tv = dst.createVariable('time', 'f8', ('time',))
                tv.units, tv.calendar, tv.standard_name = TIME_UNITS, 'standard', 'time'
                v = dst.createVariable('lat', 'f8', ('lat',)); v[:] = lat
                v.units, v.standard_name = 'degrees_north', 'latitude'
                v = dst.createVariable('lon', 'f8', ('lon',)); v[:] = lon
                v.units, v.standard_name = 'degrees_east', 'longitude'
                for name, stat in (('tmin', 'daily minimum'), ('tmax', 'daily maximum')):
                    v = dst.createVariable(name, 'f4', ('time', 'lat', 'lon'), zlib=True, complevel=1,
                                           chunksizes=(1, 1, len(lon)), fill_value=np.float32(np.nan))
                    v.units = 'K'
                    v.long_name = f'2 m air temperature, {stat} (ERA5-Land daily statistics, 6-hourly sampling, UTC days)'
                dst.source = 'ERA5-Land post-processed daily statistics, doi:10.24381/cds.e9c9c792'
                dst.history = f'{dt.datetime.now(dt.timezone.utc):%Y-%m-%d} merged from yearly files by 06_merge_temperature.py'
            elif not (np.array_equal(lat, lat0) and np.array_equal(lon, lon0)):
                raise ValueError(f'{y}: grid differs from {years[0]}')
            n = len(full)
            dst.variables['time'][pos:pos + n] = date2num(
                [dt.datetime(d.year, d.month, d.day) for d in full], TIME_UNITS, calendar='standard')
            dst.variables['tmin'][pos:pos + n] = lo
            dst.variables['tmax'][pos:pos + n] = hi
            pos += n
            print(f'{y}: {n} days written', flush=True)
    # final checks on the written file
    with Dataset(tmp) as ds:
        t = ds.variables['time']
        days = np.asarray(t[:])
        if len(days) != expected:
            raise ValueError(f'{len(days)} days written; expected {expected}')
        if not np.all(np.diff(days) == 1):
            raise ValueError('time is not consecutive daily values')
        d0, d1 = num2date([days[0], days[-1]], t.units, calendar=t.calendar)
        print(f'Checked: {len(days)} days, {d0:%Y-%m-%d} to {d1:%Y-%m-%d}; '
              f'grid {ds.dimensions["lat"].size} x {ds.dimensions["lon"].size}; tmin <= tmax')
    tmp.rename(out)
    print(f'Wrote {out}')


if __name__ == '__main__':
    main()
