#!/usr/bin/env python3
"""Project implementation v3: explicit EHF, native coordinates, bounded-memory rows.
Changes from v2 (africa-ehf-v2.0): the percentile baseline is configurable and defaults to
1971-2000, because ERA5-Land shows an abrupt 1964-1967 warm artefact over ~5-13 N
(Central African Republic to Ethiopia) that inflated v2's 1960-1990 thresholds there.
Each row file also stores annual mean Tmean and diurnal range per cell for quality control.
Definitions are otherwise unchanged from v2. Requires numpy>=1.22 and netCDF4.
Original inputs are opened read-only. Run one latitude row per task (see job_ehf_rows.sh).
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import warnings
import numpy as np

VERSION = 'africa-ehf-v3.0'
METRICS = ('HWN_EHF', 'HWF_EHF', 'HWD_EHF', 'HWM_EHF', 'HWA_EHF', 'HWN_start_EHF')
UNITS = ('count', 'days', 'days', 'degC2', 'degC2', 'count')
DEFAULT_ROOT = '/scratch/pma311/Heatwave_SSA'


def thresholds(temp, years, doy, base_start=1971, base_end=2000):
    """15-day circular DOY window, inclusive baseline years, R type 8 quantile."""
    nyears = base_end - base_start + 1
    base = (years >= base_start) & (years <= base_end)
    if np.unique(years[base]).size != nyears or base.sum() != nyears*365:
        raise ValueError(f'Complete baseline {base_start}-{base_end} required')
    out = np.full((365, temp.shape[1]), np.nan)
    for day in range(365):
        dist = (doy - day + 182) % 365 - 182
        subset = temp[base & (np.abs(dist) <= 7)]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            q = np.nanquantile(subset, .9, axis=0, method='median_unbiased')
        q[np.isfinite(subset).sum(axis=0) < int(np.ceil(.9*nyears*15))] = np.nan
        out[day] = q
    return out


def ehf_values(temp, threshold, doy):
    """Trailing 3-day mean minus previous 30-day mean; require all 33 days."""
    valid = np.isfinite(temp)
    total = np.vstack([np.zeros((1, temp.shape[1])), np.cumsum(np.where(valid, temp, 0), axis=0)])
    count = np.vstack([np.zeros((1, temp.shape[1])), np.cumsum(valid, axis=0)])
    out = np.full(temp.shape, np.nan)
    i = np.arange(32, len(temp))
    mean3 = (total[i+1] - total[i-2])/3
    mean30 = (total[i-2] - total[i-32])/30
    significance = mean3 - threshold[doy[i]]
    # Suppress floating-point cancellation at the exact percentile threshold.
    significance[np.abs(significance) < 1e-8] = 0.
    z = significance * np.maximum(1., mean3-mean30)
    good = (count[i+1]-count[i-32]) == 33
    out[i] = np.where(good, np.maximum(z, 0.), np.nan)
    return out


def identify(ehf):
    """Explicit finite EHF>0 runs >=3. Unknown values remain NaN in indicators.
    A short positive run touching missing data or an observation edge has unknown
    event membership; it cannot be declared a definite non-event.
    """
    event = np.where(np.isfinite(ehf), 0., np.nan)
    duration = event.copy()
    for j in range(ehf.shape[1]):
        positive = np.isfinite(ehf[:, j]) & (ehf[:, j] > 0)
        transitions = np.diff(np.r_[False, positive, False].astype(np.int8))
        for s, e in zip(np.flatnonzero(transitions == 1), np.flatnonzero(transitions == -1)):
            if e-s >= 3:
                event[s:e, j] = 1
                # True start is unknown if adjacent to missing data / left edge.
                duration[s, j] = e-s if s > 0 and np.isfinite(ehf[s-1, j]) else np.nan
            elif s == 0 or e == len(ehf) or not np.isfinite(ehf[s-1, j]) or not np.isfinite(ehf[e, j]):
                event[s:e, j] = np.nan
                duration[s:e, j] = np.nan
    return event, duration


def summarize(ehf, event, lo, hi):
    """Summarize globally detected events, clipped to [lo,hi). Strict completeness."""
    n = ehf.shape[1]
    result = np.full((len(METRICS), n), np.nan)
    support = np.sum(np.isfinite(ehf[lo:hi]) & np.isfinite(event[lo:hi]), axis=0)
    for j in range(n):
        if support[j] != hi-lo:
            continue
        flag = event[lo:hi, j] == 1
        change = np.diff(np.r_[False, flag, False].astype(np.int8))
        starts, ends = np.flatnonzero(change == 1), np.flatnonzero(change == -1)
        result[:3, j] = (len(starts), flag.sum(), max(ends-starts, default=0))
        # Separate count of true starts within window (boundary can be unknown).
        starts_count = 0
        starts_known = True
        means, peaks = [], []
        for s, e in zip(starts, ends):
            absolute = lo+s
            if absolute == 0 or not np.isfinite(event[absolute-1, j]):
                starts_known = False
            elif event[absolute-1, j] == 0:
                starts_count += 1
            fragment = ehf[lo+s:lo+e, j]
            means.append(float(np.mean(fragment)))
            peaks.append(float(np.max(fragment)))
        result[5, j] = starts_count if starts_known else np.nan
        if means:
            result[3, j] = np.mean(means)
            result[4, j] = peaks[int(np.argmax(means))]
    return result, support


def load_axes(ds):
    from netCDF4 import num2date
    time = ds.variables['time']
    raw = np.asarray(time[:])
    calendar = getattr(time, 'calendar', 'standard')
    if calendar not in ('standard', 'gregorian', 'proleptic_gregorian'):
        raise ValueError('This implementation requires a Gregorian daily input')
    dates = num2date(raw, time.units, calendar=calendar)
    from datetime import timedelta
    if any(dates[i+1]-dates[i] != timedelta(days=1) for i in range(len(dates)-1)):
        raise ValueError('Input must have consecutive daily dates without duplicates')
    keep = np.array([not (d.month == 2 and d.day == 29) for d in dates])
    dates = np.array(dates)[keep]
    year = np.array([d.year for d in dates])
    if (dates[0].month, dates[0].day, dates[-1].month, dates[-1].day) != (1,1,12,31):
        raise ValueError('Input must start January 1 and end December 31')
    if any(np.sum(year == y) != 365 for y in np.unique(year)):
        raise ValueError('Incomplete year after removing February 29')
    doy = np.tile(np.arange(365), len(np.unique(year)))
    for name in ('tmin', 'tmax'):
        if ds.variables[name].dimensions != ('time', 'lat', 'lon'):
            raise ValueError(f'{name}: expected native dimensions (time,lat,lon)')
        if getattr(ds.variables[name], 'units', '') != 'K':
            raise ValueError(f'{name}: expected Kelvin input')
    lat, lon = (np.asarray(ds.variables[v][:]) for v in ('lat','lon'))
    for a in (lat,lon):
        if not np.isfinite(a).all() or not (np.all(np.diff(a)>0) or np.all(np.diff(a)<0)):
            raise ValueError('Spatial coordinates must be finite and strictly monotonic')
    return keep, year, doy, lat, lon


def read_temperature(ds, row, keep, columns=None, with_dtr=False):
    # Read full longitude row: matches source chunks (one day, one latitude).
    low, high = (np.ma.filled(ds.variables[v][:,row,:], np.nan).astype('float64') for v in ('tmin','tmax'))
    if np.any(np.isfinite(low) & np.isfinite(high) & (low > high)):
        raise ValueError(f'Tmin>Tmax found in latitude row {row}')
    temp = ((low+high)/2 - 273.15)[keep]
    dtr = (high-low)[keep]
    if columns is not None:
        temp, dtr = temp[:,columns], dtr[:,columns]
    return (temp, dtr) if with_dtr else temp


def annual_qc(temp, dtr, years):
    """Annual mean Tmean and diurnal range per cell (QC only; requires >= 330 valid days)."""
    unique = np.unique(years)
    tm = np.full((len(unique), temp.shape[1]), np.nan); dr = tm.copy()
    for k, year in enumerate(unique):
        sel = years == year
        ok = np.isfinite(temp[sel]).sum(axis=0) >= 330
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            tm[k] = np.where(ok, np.nanmean(temp[sel], axis=0), np.nan)
            dr[k] = np.where(ok, np.nanmean(dtr[sel], axis=0), np.nan)
    return tm, dr


def compute(temp, years, doy, base_start=1971, base_end=2000):
    threshold = thresholds(temp, years, doy, base_start, base_end)
    ehf = ehf_values(temp, threshold, doy)
    event, duration = identify(ehf)
    return threshold, ehf, event, duration


def annual(ehf, event, years, latitude):
    unique = np.unique(years)
    output = np.full((2, len(unique), len(METRICS), ehf.shape[1]), np.nan)
    support = np.zeros((2, len(unique), ehf.shape[1]), dtype='int16')
    for k, year in enumerate(unique):
        start = int(np.flatnonzero(years == year)[0])
        for season, bounds in enumerate(((start, start+365), (start+120, start+273) if latitude>0 else (start+304, start+455))):
            lo, hi = bounds
            if hi > len(years):
                continue  # Southern 2024/25 season unavailable; leave missing.
            output[season,k], support[season,k] = summarize(ehf, event, lo, hi)
    return output, support


def provenance(source, base_start, base_end):
    st = Path(source).stat()
    return dict(version=VERSION, baseline=f'{base_start}-{base_end}', input=str(Path(source).resolve()), input_bytes=st.st_size,
                input_mtime_ns=st.st_mtime_ns,
                implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())


def write_row(path, latitude, lon, years, threshold, ehf, event, duration, output, support, prov, qc, baseline):
    from netCDF4 import Dataset
    temporary = Path(str(path)+'.partial')
    with Dataset(temporary, 'w') as ds:
        ds.setncatts(dict(provenance=json.dumps(prov, sort_keys=True), latitude=float(latitude),
                         calendar_policy='February 29 removed before thresholds and running means; 365_day',
                         baseline=f'{baseline} inclusive; DOY window +/-7; R quantile type 8',
                         boundary_policy='Global EHF runs >=3; metrics clip event fragments to each reporting window',
                         missing_policy='All window days must have known EHF and event membership',
                         HWA_definition='Peak EHF of event fragment with highest mean EHF in reporting window'))
        for name, size in [('time',len(years)),('lon',len(lon)),('year',len(np.unique(years))),('day',365),('season',2)]:
            ds.createDimension(name,size)
        v = ds.createVariable('time','i4',('time',));v[:] = np.arange(len(years))
        v.units=f'days since {int(years[0])}-01-01';v.calendar='365_day'
        v=ds.createVariable('lon','f8',('lon',));v[:]=lon;v.units='degrees_east'
        ds.createVariable('year','i4',('year',))[:] = np.unique(years)
        ds.createVariable('season','i1',('season',))[:] = [0,1]
        ds.variables['season'].description='0=calendar year; 1=NH May-Sep or SH Nov-Mar, year of start; equator uses SH'
        for name, data, units in [('EHF',ehf,'degC2'),('event',event,'1'),('ends',duration,'days')]:
            dtype = 'f4' if name=='EHF' else 'i2'
            fill = np.nan if dtype=='f4' else -32767
            v = ds.createVariable(name,dtype,('time','lon'),zlib=True,complevel=1,
                                  chunksizes=(min(365,len(years)),min(128,len(lon))),fill_value=fill)
            v.units=units
            v[:] = data if dtype=='f4' else np.where(np.isfinite(data),data,fill).astype('int16')
        ds.variables['ends'].description='Observed run duration at known start; may be right-censored at missing data/end of record'
        v=ds.createVariable('t90pct','f4',('day','lon'),zlib=True,fill_value=np.nan);v[:]=threshold;v.units='degC'
        for m,(name,units) in enumerate(zip(METRICS,UNITS)):
            v=ds.createVariable(name,'f4',('season','year','lon'),zlib=True,fill_value=np.nan)
            v[:]=output[:,:,m];v.units=units
        v=ds.createVariable('valid_days','i2',('season','year','lon'));v[:]=support
        for name,data,desc in [('qc_tmean_annual',qc[0],'Annual mean of daily mean temperature (QC)'),
                               ('qc_dtr_annual',qc[1],'Annual mean diurnal range Tmax-Tmin (QC)')]:
            v=ds.createVariable(name,'f4',('year','lon'),zlib=True,fill_value=np.nan);v[:]=data;v.units='degC'
            v.description=desc
    os.replace(temporary,path)


def run_row(args):
    from netCDF4 import Dataset
    dest=Path(args.out)/'rows';dest.mkdir(parents=True,exist_ok=True)
    path=dest/f'row_{args.row:04d}.nc'
    prov=provenance(args.input,args.base_start,args.base_end)
    if path.exists():
        with Dataset(path) as ds:
            if json.loads(ds.provenance) != prov:
                raise ValueError('Existing row provenance differs; use a new output directory')
        print('Completed row already exists:',path,flush=True);return
    with Dataset(args.input) as ds:
        keep, years, doy, lat, lon=load_axes(ds)
        if not 0<=args.row<len(lat): raise ValueError('row index out of range')
        print('Reading native latitude row',args.row,float(lat[args.row]),flush=True)
        temp,dtr=read_temperature(ds,args.row,keep,with_dtr=True)
    qc=annual_qc(temp,dtr,years);del dtr
    threshold,ehf,event,duration=compute(temp,years,doy,args.base_start,args.base_end)
    output,support=annual(ehf,event,years,float(lat[args.row]))
    write_row(path,lat[args.row],lon,years,threshold,ehf,event,duration,output,support,prov,qc,
              f'{args.base_start}-{args.base_end}')
    print('Completed:',path,flush=True)


def run_sample(args):
    from netCDF4 import Dataset
    dest=Path(args.out)/'sample_QC';dest.mkdir(parents=True,exist_ok=True)
    points=[('equator_south',25,-.1),('equator_north',25,.1),('below_2N',25,1.9),
            ('above_2N',25,2.1),('interior',25,1),('west',0,8),('north_desert',15,25),('south',25,-20)]
    records=[]
    with Dataset(args.input) as ds:
        keep,years,doy,lat,lon=load_axes(ds)
        for name,x,y in points:
            row,col=int(np.argmin(abs(lat-y))),int(np.argmin(abs(lon-x)))
            print('Sample:',name,float(lon[col]),float(lat[row]),flush=True)
            temp=read_temperature(ds,row,keep,[col])
            threshold,ehf,event,duration=compute(temp,years,doy,args.base_start,args.base_end)
            output,support=annual(ehf,event,years,float(lat[row]))
            np.savez_compressed(dest/f'{name}.npz',year=years,doy=doy,tmean=temp[:,0],t90pct=threshold[:,0],
                                EHF=ehf[:,0],event=event[:,0],ends=duration[:,0],latitude=lat[row],longitude=lon[col])
            for k,year in enumerate(np.unique(years)):
                for season in range(2):
                    record=dict(location=name,lon=float(lon[col]),lat=float(lat[row]),year=int(year),
                                window='calendar' if season==0 else 'summer',valid_days=int(support[season,k,0]))
                    record.update({m:float(output[season,k,i,0]) for i,m in enumerate(METRICS)})
                    records.append(record)
    with (dest/'sample_metrics.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    (dest/'provenance.json').write_text(json.dumps(provenance(args.input,args.base_start,args.base_end),indent=2))
    print('Sample complete:',dest,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=['sample','row'])
    parser.add_argument('--input',default=DEFAULT_ROOT+'/Data/Temperature/Africa_Temp.nc')
    parser.add_argument('--out',default=DEFAULT_ROOT+'/EHF_v3_output')
    parser.add_argument('--base-start',dest='base_start',type=int,default=1971)
    parser.add_argument('--base-end',dest='base_end',type=int,default=2000)
    parser.add_argument('--row',type=int)
    args=parser.parse_args()
    if args.mode=='row' and args.row is None:
        # SLURM array convenience: --row may come from SLURM_ARRAY_TASK_ID
        tid=os.environ.get('SLURM_ARRAY_TASK_ID')
        if tid is None:parser.error('row mode requires --row (zero-based native latitude index)')
        args.row=int(tid)+int(os.environ.get('EHF_ROW_OFFSET','0'))
    if args.base_end-args.base_start+1<20:parser.error('baseline must span at least 20 years')
    (run_sample if args.mode=='sample' else run_row)(args)

if __name__=='__main__': main()
