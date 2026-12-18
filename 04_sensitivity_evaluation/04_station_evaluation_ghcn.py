#!/usr/bin/env python3
"""Independent validation of the ERA5-Land EHF heatwaves against GHCN-Daily stations.

Station EHF is computed with exactly the same functions as the gridded product
(01_compute_ehf.py: 1971-2000 day-of-year 90th percentiles, 15-day window, type-8 quantile;
EHF; runs of >= 3 days; strict annual completeness). Each station is compared with the
ERA5-Land cell that contains it (or the nearest supported cell within one cell, for coastal
stations). Reads the v3 row files; changes nothing.

Steps
  fetch  Download the GHCN-Daily station list and inventory, select stations inside the
         analysis domain with TMAX and TMIN from 1971 or earlier to 2000 or later, and
         download their by_station files. Needs internet: run on a login node.
  run    Compute station EHF and metrics and compare with ERA5-Land. Run on a compute node.

Usage
  python 04_station_evaluation_ghcn.py fetch
  python 04_station_evaluation_ghcn.py run
Outputs in Analysis_Africa_v3/validation_ghcn/:
  stations_candidates.csv     selected from the inventory (fetch)
  station_summary.csv         one row per station: day-level agreement, annual HWF
                              correlation, trends from both sources, temperature checks
  station_annual.csv          station-year metrics from both sources
  network_series.csv          network-mean annual HWF, stations against ERA5-Land
  VALIDATION_SUMMARY.txt      numbers for the manuscript and Fig. S8
Data: GHCN-Daily (Menne et al. 2012), https://www.ncei.noaa.gov/pub/data/ghcn/daily/
"""
import argparse
import csv
import gzip
import importlib.util
import json
import math
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path('/scratch/pma311/Heatwave_SSA')
GHCN = 'https://www.ncei.noaa.gov/pub/data/ghcn/daily/'
FIRST, LAST = 1960, 2024
BOX = dict(lat=(-36.0, 38.0), lon=(-18.0, 53.0))
# GHCN station IDs start with a FIPS country code. The box and the one-cell coastal match can pick up
# stations outside Africa (e.g. Tarifa, Spain, across the Strait of Gibraltar); these are excluded.
NON_AFRICAN = {'SP', 'PO', 'IT', 'GR', 'MT', 'CY', 'TU', 'IS', 'JO', 'SY', 'LE', 'IZ', 'SA', 'YM', 'MU',
               'AE', 'QA', 'BA', 'KU', 'IR', 'GZ', 'WE', 'GI', 'AJ', 'AM', 'GG'}
BAD_Q = set('DGIKLMNORSTWXZ')        # any non-blank GHCN quality flag fails


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


def load_ehf_module(script_dir):
    p = Path(script_dir) / '01_compute_ehf.py'
    if not p.exists():
        sys.exit(f'Cannot find {p}; pass --scripts with the folder that holds it (02_ehf)')
    spec = importlib.util.spec_from_file_location('ehf_v3', p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def calendar():
    """365-day calendar 1960-2024 (Feb 29 removed): index by YYYYMMDD string, years, doy (0-364)."""
    import datetime as dt
    idx, years = {}, []
    d = dt.date(FIRST, 1, 1)
    while d.year <= LAST:
        if not (d.month == 2 and d.day == 29):
            idx[d.strftime('%Y%m%d')] = len(years)
            years.append(d.year)
        d += dt.timedelta(days=1)
    years = np.asarray(years, dtype=int)
    doy = np.tile(np.arange(365), LAST - FIRST + 1)
    assert len(years) == len(doy) == 365 * (LAST - FIRST + 1)
    return idx, years, doy


# ---------------------------------------------------------------- grid
class Grid:
    def __init__(self, a):
        from netCDF4 import Dataset
        with Dataset(a.input) as d:
            self.lat_in = np.asarray(d['lat'][:], dtype=float)
            self.lon = np.asarray(d['lon'][:], dtype=float)
        self.ny, self.nx = len(self.lat_in), len(self.lon)
        order = np.argsort(-self.lat_in)                 # template rows north -> south
        self.out_row = np.empty(self.ny, dtype=int)
        self.out_row[order] = np.arange(self.ny)
        cells = {}
        with open(Path(a.analysis) / 'spatial' / 'Africa_cells.csv', newline='') as f:
            rd = csv.DictReader(f)
            zone_col = next((c for c in rd.fieldnames if any(k in c.lower() for k in ('koppen_1961', 'kg_1961', 'climate_1961', 'kg1961'))), None)
            for r in rd:
                cells[int(float(r['cell']))] = r.get(zone_col, '') if zone_col else ''
        self.cells = cells
        self.rows = Path(a.ehf_dir) / 'rows'

    def cell_id(self, r, c):
        return int(self.out_row[r]) * self.nx + c + 1

    def locate(self, lat, lon):
        """The containing cell if it is in the supported domain, else the nearest supported neighbour."""
        r0 = int(np.argmin(np.abs(self.lat_in - lat)))
        c0 = int(np.argmin(np.abs(self.lon - lon)))
        if self.cell_id(r0, c0) in self.cells:
            return r0, c0, self.cell_id(r0, c0), haversine(lat, lon, self.lat_in[r0], self.lon[c0])
        best = None
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                r, c = r0 + dr, c0 + dc
                if (dr, dc) == (0, 0) or not (0 <= r < self.ny and 0 <= c < self.nx) or self.cell_id(r, c) not in self.cells:
                    continue
                dist = haversine(lat, lon, self.lat_in[r], self.lon[c])
                if best is None or dist < best[3]:
                    best = (r, c, self.cell_id(r, c), dist)
        return best


def haversine(la1, lo1, la2, lo2):
    p = math.pi / 180
    a = math.sin((la2 - la1) * p / 2) ** 2 + math.cos(la1 * p) * math.cos(la2 * p) * math.sin((lo2 - lo1) * p / 2) ** 2
    return 12742 * math.asin(math.sqrt(a))


# ---------------------------------------------------------------- fetch
def download(url, dest, tries=3):
    for k in range(tries):
        try:
            tmp = Path(str(dest) + '.partial')
            with urllib.request.urlopen(url, timeout=120) as r, open(tmp, 'wb') as f:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    f.write(b)
            tmp.replace(dest)
            return True
        except Exception as e:  # noqa: BLE001
            log(f'  retry {k + 1}/{tries} {url}: {e}')
            time.sleep(5 * (k + 1))
    return False


def fixed(line, a, b):
    return line[a - 1:b].strip()


def mode_fetch(a):
    gdir = Path(a.ghcn_dir); (gdir / 'by_station').mkdir(parents=True, exist_ok=True)
    for name in ('ghcnd-stations.txt', 'ghcnd-inventory.txt'):
        if not (gdir / name).exists() or a.refresh:
            log('Downloading', name)
            if not download(GHCN + name, gdir / name):
                sys.exit(f'Could not download {name}')
    inv = {}
    for line in open(gdir / 'ghcnd-inventory.txt'):
        sid, el = fixed(line, 1, 11), fixed(line, 32, 35)
        if el in ('TMAX', 'TMIN'):
            inv.setdefault(sid, {})[el] = (int(fixed(line, 37, 40)), int(fixed(line, 42, 45)))
    g = Grid(a)
    cand = []
    for line in open(gdir / 'ghcnd-stations.txt'):
        sid = fixed(line, 1, 11)
        lat, lon = float(fixed(line, 13, 20)), float(fixed(line, 22, 30))
        if not (BOX['lat'][0] <= lat <= BOX['lat'][1] and BOX['lon'][0] <= lon <= BOX['lon'][1]):
            continue
        if sid[:2] in NON_AFRICAN:
            continue
        e = inv.get(sid, {})
        if 'TMAX' not in e or 'TMIN' not in e:
            continue
        first = max(e['TMAX'][0], e['TMIN'][0]); last = min(e['TMAX'][1], e['TMIN'][1])
        if first > a.max_first or last < a.min_last:
            continue
        hit = g.locate(lat, lon)
        if hit is None:
            continue
        cand.append(dict(id=sid, country=sid[:2], name=fixed(line, 42, 71), lat=lat, lon=lon, elev=fixed(line, 32, 37),
                         wmo=fixed(line, 81, 85), first=first, last=last, cell=hit[2], dist_km=round(hit[3], 2)))
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    with open(out / 'stations_candidates.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(cand[0])); w.writeheader(); w.writerows(cand)
    log(f'{len(cand)} candidate stations (TMAX and TMIN from <= {a.max_first} to >= {a.min_last}, inside the domain, African countries only)')
    ok = 0
    for i, s in enumerate(cand):
        dest = gdir / 'by_station' / f'{s["id"]}.csv.gz'
        if dest.exists() and not a.refresh:
            ok += 1; continue
        if download(GHCN + f'by_station/{s["id"]}.csv.gz', dest):
            ok += 1
        if i % 25 == 0:
            log(f'  {i + 1}/{len(cand)} downloaded')
        time.sleep(a.pause)
    log(f'Downloaded {ok}/{len(cand)} station files to {gdir / "by_station"}')


# ---------------------------------------------------------------- statistics
def trend(y, t, min_n=20, min_span=20, h=3):
    """OLS slope per decade with Bartlett HAC standard error (calendar-year lags), as 01_config_helpers.R."""
    ok = np.isfinite(y) & np.isfinite(t)
    y, t = y[ok], t[ok]; n = len(y)
    if n < min_n or t.max() - t.min() < min_span:
        return np.nan, np.nan, np.nan, n
    tc = t - t.mean(); sxx = np.sum(tc ** 2)
    beta = np.sum(tc * (y - y.mean())) / sxx
    score = tc * (y - y.mean() - beta * tc)
    meat = np.sum(score ** 2)
    pos = {int(v): i for i, v in enumerate(t)}
    for k in range(1, h + 1):
        pairs = [(i, pos[int(v) + k]) for i, v in enumerate(t) if int(v) + k in pos]
        if pairs:
            ii, jj = np.array(pairs).T
            meat += 2 * (1 - k / (h + 1)) * np.sum(score[ii] * score[jj])
    se = math.sqrt(max(0.0, (n / (n - 2)) * meat / sxx ** 2))
    p = math.erfc(abs(beta / se) / math.sqrt(2)) if se > 0 else (1.0 if abs(beta) < 1e-14 else 0.0)
    return 10 * beta, 10 * se, p, n


def corr(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 10 or np.std(x[ok]) == 0 or np.std(y[ok]) == 0:
        return np.nan
    return float(np.corrcoef(x[ok], y[ok])[0, 1])


# ---------------------------------------------------------------- run
def read_station(path, idx, n):
    tx = np.full(n, np.nan); tn = np.full(n, np.nan)
    with gzip.open(path, 'rt') as f:
        for row in csv.reader(f):
            if len(row) < 6 or row[2] not in ('TMAX', 'TMIN'):
                continue
            k = idx.get(row[1])
            if k is None or row[5].strip() in BAD_Q:
                continue
            v = int(row[3]) / 10.0
            if not -30 <= v <= 60:
                continue
            (tx if row[2] == 'TMAX' else tn)[k] = v
    bad = np.isfinite(tx) & np.isfinite(tn) & (tx < tn)
    tx[bad] = np.nan; tn[bad] = np.nan
    return (tx + tn) / 2, tx - tn


def fill_short_gaps(x, maxlen):
    """Linear interpolation across runs of at most maxlen missing days with valid values on both sides.
    EHF needs 33 consecutive valid days, so isolated missing station days would otherwise remove about a
    month of EHF each. Longer gaps stay missing."""
    if maxlen <= 0:
        return x.copy(), 0
    y = x.copy(); miss = ~np.isfinite(y)
    change = np.diff(np.r_[0, miss.astype(np.int8), 0])
    filled = 0
    for s0, e0 in zip(np.flatnonzero(change == 1), np.flatnonzero(change == -1)):
        if e0 - s0 <= maxlen and s0 > 0 and e0 < len(y):
            y[s0:e0] = y[s0 - 1] + (y[e0] - y[s0 - 1]) * np.arange(1, e0 - s0 + 1) / (e0 - s0 + 1)
            filled += e0 - s0
    return y, filled


def read_era(g, r, c, cache):
    from netCDF4 import Dataset
    if r not in cache:
        cache.clear()
        with Dataset(g.rows / f'row_{r:04d}.nc') as d:
            d.set_auto_mask(True)
            cache[r] = dict(
                ehf=np.ma.filled(d['EHF'][:], np.nan).astype(float),
                event=np.ma.filled(d['event'][:].astype(float), np.nan),
                HWF=np.ma.filled(d['HWF_EHF'][0], np.nan), HWN=np.ma.filled(d['HWN_EHF'][0], np.nan),
                HWD=np.ma.filled(d['HWD_EHF'][0], np.nan),
                tmean=np.ma.filled(d['qc_tmean_annual'][:], np.nan), years=np.asarray(d['year'][:]))
    z = cache[r]
    return dict(ehf=z['ehf'][:, c], event=z['event'][:, c], HWF=z['HWF'][:, c], HWN=z['HWN'][:, c],
                HWD=z['HWD'][:, c], tmean=z['tmean'][:, c], years=z['years'])


def mode_run(a):
    E = load_ehf_module(a.scripts)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    cpath = out / 'stations_candidates.csv'
    if not cpath.exists():                      # e.g. a sensitivity run in its own --out folder
        cpath = Path(a.analysis) / 'validation_ghcn' / 'stations_candidates.csv'
    if not cpath.exists():
        sys.exit('No stations_candidates.csv: run the fetch step first')
    cand = list(csv.DictReader(open(cpath)))
    dropped = [c['id'] for c in cand if c['id'][:2] in NON_AFRICAN]
    if dropped:
        log(f'Excluding {len(dropped)} non-African station(s) from an older candidate list: {", ".join(dropped)}')
        cand = [c for c in cand if c['id'][:2] not in NON_AFRICAN]
    idx, years, doy = calendar()
    n = len(years); yrs = np.arange(FIRST, LAST + 1)
    base = (years >= 1971) & (years <= 2000)
    g = Grid(a)
    summary, annual_rows, cache = [], [], {}
    cand.sort(key=lambda s: (int(np.argmin(np.abs(g.lat_in - float(s['lat'])))), s['id']))   # group by row file
    for i, s in enumerate(cand):
        path = Path(a.ghcn_dir) / 'by_station' / f'{s["id"]}.csv.gz'
        rec = dict(id=s['id'], name=s['name'], lat=float(s['lat']), lon=float(s['lon']), elev=s['elev'],
                   cell=int(s['cell']), dist_km=float(s['dist_km']))
        if not path.exists():
            rec['status'] = 'no file'; summary.append(rec); continue
        tm, dtr = read_station(path, idx, n)
        rec['days_observed'] = int(np.isfinite(tm).sum())
        comp = float(np.isfinite(tm[base]).mean())          # completeness of OBSERVED days, before filling
        tm, nfill = fill_short_gaps(tm, a.fill_gaps)
        rec['days_interpolated'] = nfill
        rec['baseline_completeness'] = round(comp, 3)
        if comp < a.min_baseline:
            rec['status'] = f'baseline < {a.min_baseline:.0%} complete'; summary.append(rec); continue
        lat, lon = rec['lat'], rec['lon']
        hit = g.locate(lat, lon); r, c = hit[0], hit[1]
        rec['zone_1961_1990'] = g.cells.get(hit[2], '')
        # station EHF with the gridded product's own functions (thresholds, EHF, runs >= 3 days)
        threshold, ehf, event, _ = E.compute(tm[:, None], years, doy, 1971, 2000)
        tq, _ = E.annual_qc(tm[:, None], dtr[:, None], years)
        er = read_era(g, r, c, cache)
        assert np.array_equal(er['years'], yrs)
        ev_s, ev_e = event[:, 0], er['event']
        known = np.isfinite(ev_s) & np.isfinite(ev_e)
        # day-level agreement on days known in both, 1971-2023
        both = known & (years >= 1971) & (years <= 2023)
        hs, he = (ev_s == 1) & both, (ev_e == 1) & both
        nb = int(both.sum()); a11 = int((hs & he).sum()); a10 = int((hs & ~he).sum()); a01 = int((~hs & he).sum())
        a00 = nb - a11 - a10 - a01
        po = (a11 + a00) / nb if nb else np.nan
        pe = (((a11 + a10) * (a11 + a01) + (a00 + a10) * (a00 + a01)) / nb ** 2) if nb else np.nan
        rec.update(days_compared=nb, station_hw_days=a11 + a10, era_hw_days=a11 + a01,
                   POD=a11 / (a11 + a10) if a11 + a10 else np.nan,
                   FAR=a01 / (a11 + a01) if a11 + a01 else np.nan,
                   kappa=(po - pe) / (1 - pe) if nb and pe < 1 else np.nan,
                   daily_ehf_r=corr(ehf[:, 0][both], er['ehf'][both]))
        # Annual heatwave days counted on the SAME days in both sources (days with known status in both),
        # scaled to 365 days; a year is used when at least --min-year of its days are known in both.
        hwf_s = np.full(len(yrs), np.nan); hwf_e = np.full(len(yrs), np.nan); cover = np.zeros(len(yrs))
        for k, yv in enumerate(yrs):
            d = known & (years == yv)
            cover[k] = d.sum() / 365
            if cover[k] >= a.min_year:
                hwf_s[k] = 365 * np.sum(ev_s[d] == 1) / d.sum()
                hwf_e[k] = 365 * np.sum(ev_e[d] == 1) / d.sum()
        sel = (yrs >= 1971) & (yrs <= 2023)
        rec['HWF_years'] = int(np.isfinite(hwf_s[sel]).sum())
        rec['HWF_r'] = corr(hwf_s[sel], hwf_e[sel])
        rec['HWF_mean_station'] = float(np.nanmean(hwf_s[sel])) if np.isfinite(hwf_s[sel]).any() else np.nan
        rec['HWF_mean_era'] = float(np.nanmean(hwf_e[sel])) if np.isfinite(hwf_e[sel]).any() else np.nan
        for per, y0 in (('full', 1971), ('recent', 1991)):
            u = (yrs >= y0) & (yrs <= 2023)
            b1, s1, p1, n1 = trend(hwf_s[u], yrs[u].astype(float))
            b2, s2, p2, _ = trend(hwf_e[u], yrs[u].astype(float))
            rec.update({f'HWF_{per}_n': n1, f'HWF_{per}_station': b1, f'HWF_{per}_station_se': s1, f'HWF_{per}_station_p': p1,
                        f'HWF_{per}_era': b2, f'HWF_{per}_era_se': s2, f'HWF_{per}_era_p': p2})
        # ERA5-Land strict annual HWF at the cell (as in the paper), for reference
        b3, s3, p3, _ = trend(er['HWF'][sel], yrs[sel].astype(float))
        rec.update(HWF_full_era_allyears=b3, HWF_full_era_allyears_p=p3)
        # annual mean temperature (>= 330 valid days): correlation, bias and the 1964-1967 step
        x, y = tq[:, 0], er['tmean']
        ok = np.isfinite(x) & np.isfinite(y) & (yrs <= 2023)
        rec['tmean_years'] = int(ok.sum())   # annual means use observed plus interpolated days (>= 330 per year)
        rec['tmean_bias_era_minus_station'] = float(np.mean(y[ok] - x[ok])) if ok.any() else np.nan
        rec['tmean_r'] = corr(np.where(ok, x, np.nan), np.where(ok, y, np.nan))
        ref = ok & (yrs >= 1961) & (yrs <= 1990) & ~((yrs >= 1964) & (yrs <= 1967))
        stp = ok & (yrs >= 1964) & (yrs <= 1967)
        if ref.sum() >= 15 and stp.sum() >= 3:
            rec['step_1964_67_station'] = float(np.mean(x[stp]) - np.mean(x[ref]))
            rec['step_1964_67_era'] = float(np.mean(y[stp]) - np.mean(y[ref]))
        for k, yv in enumerate(yrs):
            annual_rows.append(dict(id=s['id'], year=int(yv), days_known_both=round(cover[k] * 365),
                                    HWF_station=hwf_s[k], HWF_era=hwf_e[k], tmean_station=x[k], tmean_era=y[k]))
        rec['status'] = 'ok'
        summary.append(rec)
        if i % 20 == 0:
            log(f'{i + 1}/{len(cand)} {s["id"]} {s["name"]}: baseline {comp:.0%}, matched years {rec["HWF_years"]}')
    write_csv(out / 'station_summary.csv', summary)
    write_csv(out / 'station_annual.csv', annual_rows)
    report(a, out, summary, annual_rows)


def write_csv(path, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
        for r in rows:
            w.writerow({k: ('' if isinstance(v, float) and not math.isfinite(v) else v) for k, v in r.items()})


def report(a, out, summary, annual_rows):
    ok = [r for r in summary if r.get('status') == 'ok']
    L = [f'GHCN-Daily validation of ERA5-Land EHF ({time.strftime("%Y-%m-%d %H:%M")})',
         f'Candidates: {len(summary)}; used: {len(ok)} (baseline 1971-2000 at least {a.min_baseline:.0%} complete).',
         f'Station gaps of up to {a.fill_gaps} days were linearly interpolated before computing EHF '
         f'(median {float(np.nanmedian([100 * r["days_interpolated"] / max(1, r["days_observed"]) for r in summary if r.get("status") == "ok"] or [np.nan])):.1f}% of observed days added).',
         'Status counts: ' + json.dumps({s: sum(r.get('status') == s for r in summary) for s in sorted({r.get('status') for r in summary})}), '']
    med = lambda k, rows=ok: float(np.nanmedian([r.get(k, np.nan) for r in rows])) if rows else np.nan
    L += ['Day-level heatwave agreement, 1971-2023 (median across stations):',
          f'  probability of detection {med("POD"):.2f}; false alarm ratio {med("FAR"):.2f}; kappa {med("kappa"):.2f}; daily EHF r {med("daily_ehf_r"):.2f}', '']
    for m in ('HWF',):
        L.append(f'{m} (counted on days known in both sources): median correlation of annual values {med(m + "_r"):.2f} '
                 f'(stations with >= 10 matched years: {sum(np.isfinite(r.get(m + "_r", np.nan)) for r in ok)})')
        for per, lab in (('full', '1971-2023'), ('recent', '1991-2023')):
            rows = [r for r in ok if np.isfinite(r.get(f'{m}_{per}_station', np.nan)) and np.isfinite(r.get(f'{m}_{per}_era', np.nan))]
            if not rows:
                L.append(f'  {lab}: no station with >= 20 matched years spanning >= 20 years'); continue
            s = np.array([r[f'{m}_{per}_station'] for r in rows]); e = np.array([r[f'{m}_{per}_era'] for r in rows])
            ps = np.array([r[f'{m}_{per}_station_p'] for r in rows])
            L.append(f'  {lab}: {len(rows)} stations; same sign {100 * np.mean(np.sign(s) == np.sign(e)):.0f}%; '
                     f'station trend positive {100 * np.mean(s > 0):.0f}% (p < 0.05: {100 * np.mean((s > 0) & (ps < .05)):.0f}%); '
                     f'median station {np.median(s):+.2f}, ERA5-Land {np.median(e):+.2f} per decade; '
                     f'cross-station r {corr(s, e):.2f}; median difference ERA5-Land minus station {np.median(e - s):+.2f}')
        L.append('')
    # network-mean series on stations with matched values in at least 80% of years of each period
    ann = {}
    for r in annual_rows:
        ann.setdefault(r['id'], []).append(r)
    net_rows = []
    for per, y0 in (('full', 1971), ('recent', 1991)):
        yy = np.arange(y0, 2024)
        keep = [sid for sid, rows in ann.items()
                if np.mean([np.isfinite(x['HWF_station']) for x in rows if y0 <= x['year'] <= 2023]) >= .8]
        if len(keep) < 5:
            L.append(f'Network mean {per}: fewer than 5 stations with 80% of years; not computed'); continue
        S = np.array([[x['HWF_station'] for x in ann[sid] if y0 <= x['year'] <= 2023] for sid in keep])
        R = np.array([[x['HWF_era'] for x in ann[sid] if y0 <= x['year'] <= 2023] for sid in keep])
        ms, me = np.nanmean(S, axis=0), np.nanmean(R, axis=0)
        b1, s1, _, _ = trend(ms, yy.astype(float)); b2, s2, _, _ = trend(me, yy.astype(float))
        bd, sd, pd_, _ = trend(me - ms, yy.astype(float))
        L.append(f'Network-mean HWF {y0}-2023 ({len(keep)} stations with >= 80% of years): station {b1:+.2f} ± {1.96 * s1:.2f}, '
                 f'ERA5-Land {b2:+.2f} ± {1.96 * s2:.2f} days per decade; difference {bd:+.2f} ± {1.96 * sd:.2f} (p = {pd_:.3f}); '
                 f'r of annual means {corr(ms, me):.2f}')
        net_rows += [dict(period=per, year=int(y), n_stations=int(np.isfinite(S[:, k]).sum()), HWF_station=ms[k], HWF_era=me[k])
                     for k, y in enumerate(yy)]
    if net_rows:
        write_csv(out / 'network_series.csv', net_rows)
    elif (out / 'network_series.csv').exists():
        (out / 'network_series.csv').unlink()
    band = [r for r in ok if 5 <= r['lat'] <= 13 and 20 <= r['lon'] <= 40 and np.isfinite(r.get('step_1964_67_station', np.nan))]
    rest = [r for r in ok if r not in band and np.isfinite(r.get('step_1964_67_station', np.nan))]
    L += ['', '1964-1967 step in annual mean temperature (mean 1964-67 minus mean 1961-90 excluding 1964-67):']
    for lab, rows in (('5-13 N, 20-40 E', band), ('elsewhere', rest)):
        if rows:
            L.append(f'  {lab}: {len(rows)} stations; median station {med("step_1964_67_station", rows):+.2f} °C, '
                     f'ERA5-Land {med("step_1964_67_era", rows):+.2f} °C')
        else:
            L.append(f'  {lab}: no station with data in 1964-1967 and the reference years')
    L += ['', f'Annual mean temperature: median anomaly correlation {med("tmean_r"):.2f}; '
              f'median bias ERA5-Land minus station {med("tmean_bias_era_minus_station"):+.2f} °C',
          '', 'Notes: stations are points and cells are 0.1° averages; station EHF uses each station\'s own 1971-2000 '
              'thresholds, so the comparison tests the timing and trend of exceedances, not absolute temperature.']
    (out / 'VALIDATION_SUMMARY.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('mode', choices=['fetch', 'run'])
    ap.add_argument('--input', default=str(ROOT / 'Data/Temperature/Africa_Temp.nc'))
    ap.add_argument('--ehf-dir', dest='ehf_dir', default=str(ROOT / 'EHF_v3_output'))
    ap.add_argument('--analysis', default=str(ROOT / 'Analysis_Africa_v3'))
    ap.add_argument('--ghcn-dir', dest='ghcn_dir', default=str(ROOT / 'Data/GHCN'))
    ap.add_argument('--out', default=str(ROOT / 'Analysis_Africa_v3/validation_ghcn'))
    ap.add_argument('--scripts', default=str(Path(__file__).resolve().parent.parent / '02_ehf'), help='folder holding 01_compute_ehf.py')
    ap.add_argument('--max-first', dest='max_first', type=int, default=1971, help='TMAX/TMIN must start by this year')
    ap.add_argument('--min-last', dest='min_last', type=int, default=2000, help='TMAX/TMIN must continue to at least this year')
    ap.add_argument('--min-baseline', dest='min_baseline', type=float, default=.85, help='required completeness of 1971-2000 daily Tmean')
    ap.add_argument('--min-year', dest='min_year', type=float, default=.8, help='share of a year with known status in both sources')
    ap.add_argument('--fill-gaps', dest='fill_gaps', type=int, default=3, help='interpolate station gaps up to this many days (0 = none)')
    ap.add_argument('--pause', type=float, default=0.5, help='seconds between downloads')
    ap.add_argument('--refresh', action='store_true')
    a = ap.parse_args()
    {'fetch': mode_fetch, 'run': mode_run}[a.mode](a)


if __name__ == '__main__':
    main()
