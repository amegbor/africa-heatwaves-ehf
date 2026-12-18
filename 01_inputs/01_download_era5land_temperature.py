"""01_download_era5land_temperature.py

Downloads the daily temperature input from the Copernicus Climate Data Store:
  - product: ERA5-Land post-processed daily statistics (derived-era5-land-daily-statistics, doi:10.24381/cds.e9c9c792)
  - variable: 2m_temperature, daily_minimum and daily_maximum
  - frequency: 6_hourly
  - time zone: utc+00:00 (UTC calendar days)
  - area: 38 N, 18 W, 36 S, 53 E (CDS order: north, west, south, east)
  - years: 1960-2024, one file per year and statistic

Requires a CDS account and API key (~/.cdsapirc) and the cdsapi package (cdsapi 0.7.6, Python 3.12).
Writes era5land_tmin_YYYY.nc and era5land_tmax_YYYY.nc to the output folder; existing files are skipped.
The yearly files are merged into one file (Africa_Temp.nc, variables tmin and tmax) before the EHF step.

Usage:
  python 01_download_era5land_temperature.py --out /path/to/Data/Temperature/raw
  python 01_download_era5land_temperature.py --out /path/to/Data/Temperature/raw --years 2023 2024
"""
import argparse
from pathlib import Path

import cdsapi

PRODUCT = 'derived-era5-land-daily-statistics'
AREA = [38, -18, -36, 53]                 # north, west, south, east
STATISTICS = {'tmin': 'daily_minimum', 'tmax': 'daily_maximum'}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', required=True, help='folder for the yearly NetCDF files')
    ap.add_argument('--years', type=int, nargs='+', default=list(range(1960, 2025)))
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    client = cdsapi.Client()
    for year in a.years:
        for short, statistic in STATISTICS.items():
            target = out / f'era5land_{short}_{year}.nc'
            if target.exists():
                print(f'{target.name} exists; skipping')
                continue
            print(f'Downloading {statistic} for {year} ...')
            request = {
                'variable': ['2m_temperature'],
                'year': str(year),
                'month': [f'{m:02d}' for m in range(1, 13)],
                'day': [f'{d:02d}' for d in range(1, 32)],
                'daily_statistic': statistic,
                'time_zone': 'utc+00:00',
                'frequency': '6_hourly',
                'area': AREA,
                'data_format': 'netcdf',
            }
            client.retrieve(PRODUCT, request, str(target))


if __name__ == '__main__':
    main()
