"""Exercise corrected v2 writers on a synthetic grid only. No project data are read."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile

import numpy as np
from netCDF4 import Dataset

HERE = Path(__file__).resolve().parent
METRICS = ('HWN_EHF', 'HWF_EHF', 'HWD_EHF', 'HWM_EHF', 'HWA_EHF', 'HWN_start_EHF', 'valid_days')


def main():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / '.synthetic-v2').touch()
        src = root / 'Data/Temperature/Africa_Temp.nc'
        src.parent.mkdir(parents=True)
        out = root / 'EHF_corrected_v2_output'
        env = dict(os.environ, HEATWAVE_PROJECT=tmp)
        def run(script, *args):
            subprocess.run([sys.executable, '-B', HERE / script, *args], env=env,
                           cwd=tmp, check=True)

        days = np.arange(23742)
        with Dataset(src, 'w') as ds:
            for axis, values in [('time', days), ('lat', [38, -36]), ('lon', [10, 11, 12])]:
                ds.createDimension(axis, len(values))
                ds.createVariable(axis, 'f8', (axis,))[:] = values
            ds['time'].units = 'days since 1960-01-01'
            ds['time'].calendar = 'proleptic_gregorian'
            temp = np.random.default_rng(8).normal(295, 3, (len(days), 2, 3))
            for name, offset in [('tmin', -5), ('tmax', 5)]:
                v = ds.createVariable(name, 'f4', ('time', 'lat', 'lon'))
                v.units = 'K'
                v[:] = temp + offset
        for i in range(2):
            run('12_corrected_EHF.py', 'row', '--row', str(i))
        run('14_merge_annual_rows.py')
        if '--check-r' in sys.argv:
            subprocess.run(['Rscript', '--vanilla', HERE / 'check_synthetic_readers.R'],
                           cwd=HERE.parents[1], env=env, check=True)
        for k, window in enumerate(('calendar', 'summer')):
            with Dataset(out / f'EHF_corrected_yearly_{window}.nc') as ds:
                np.testing.assert_array_equal(ds['year'][:], np.arange(1960, 2025))
                np.testing.assert_array_equal(ds['lat'][:], [38, -36])
                np.testing.assert_array_equal(ds['lon'][:], [10, 11, 12])
                for i in range(2):
                    with Dataset(out / 'rows' / f'row_{i:04d}.nc') as row:
                        assert row['t90pct'].dimensions == ('day', 'lon')
                        assert row['t90pct'].shape == (365, 3)
                        for name in METRICS:
                            assert ds[name].dimensions == ('time', 'lat', 'lon')
                            np.testing.assert_equal(ds[name][:, i, :].astype(float).filled(np.nan),
                                                    row[name][k].astype(float).filled(np.nan))
        print('Historical v2 synthetic row and annual file checks passed.')


if __name__ == '__main__':
    main()
