#!/usr/bin/env python3
"""Synthetic regression tests; optional QC of the eight real sample outputs."""
import argparse
import importlib.util
from pathlib import Path
import tempfile
import unittest
import numpy as np
spec=importlib.util.spec_from_file_location('core',Path(__file__).with_name('01_compute_ehf.py'))
c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)

class Validation(unittest.TestCase):
    def test_initial_missing_does_not_make_all_days_events(self):
        x=np.zeros((397,1));x[:32]=np.nan;x[100:103]=1
        e,d=c.identify(x)
        self.assertEqual(np.nansum(e),3);self.assertEqual(d[100,0],3)
        self.assertTrue(np.isnan(e[:32]).all())

    def test_missing_breaks_runs(self):
        x=np.array([0,1,1,np.nan,1,1,0,1,1,1,0.])[:,None]
        e,d=c.identify(x)
        self.assertTrue(np.isnan(e[1:6]).all())
        np.testing.assert_equal(e[7:10],1)
        self.assertEqual(d[7,0],3)

    def test_short_known_runs_are_not_events(self):
        e,_=c.identify(np.array([0,1,0,1,1,0.])[:,None])
        self.assertEqual(np.nansum(e),0)

    def test_edges(self):
        e,d=c.identify(np.array([1,1,1,0,1,1.])[:,None])
        np.testing.assert_equal(e[:3],1);self.assertTrue(np.isnan(d[0,0]))
        self.assertTrue(np.isnan(e[-2:]).all())

    def test_ehf_against_direct_formula(self):
        rng=np.random.default_rng(47);x=rng.normal(25,4,(800,3));x[97,1]=np.nan
        th=np.ones((365,3))*26;doy=np.arange(800)%365
        got=c.ehf_values(x,th,doy)
        expected=np.full_like(got,np.nan)
        for t in range(32,800):
            for j in range(3):
                if np.isfinite(x[t-32:t+1,j]).all():
                    m=x[t-2:t+1,j].mean();b=x[t-32:t-2,j].mean()
                    expected[t,j]=max(0,(m-26)*max(1,m-b))
        np.testing.assert_allclose(got,expected,atol=1e-10,equal_nan=True)

    def test_climpact_quantile_matches_uploaded_function(self):
        # Independent implementation of the supplied qclimpact interpolation.
        rng=np.random.default_rng(4);x=rng.normal(size=(30*365,2));x[100,0]=np.nan
        y=np.repeat(np.arange(1971,2001),365);d=np.tile(np.arange(365),30)
        got=c.thresholds(x,y,d)
        for day in (0,1,180,364):
            distance=(d-day+182)%365-182
            for j in range(2):
                v=x[abs(distance)<=7,j];v=np.sort(v[np.isfinite(v)])
                index=1/3+.9*(len(v)+1/3)-1
                left=int(np.floor(index));h=index-left
                expected=(1-h)*v[left]+h*v[left+1]
                self.assertAlmostEqual(got[day,j],expected,places=12)

    def test_early_record_cannot_change_new_thresholds(self):
        years=np.repeat(np.arange(1960,2001),365);doy=np.tile(np.arange(365),41)
        x=np.random.default_rng(21).normal(size=(len(years),1))
        original=c.thresholds(x,years,doy)
        x[(years>=1964)&(years<=1967)]+=100
        np.testing.assert_equal(original,c.thresholds(x,years,doy))

    def test_requires_1971_2000_baseline(self):
        years=np.repeat(np.arange(1960,1991),365);doy=np.tile(np.arange(365),31)
        with self.assertRaises(ValueError):c.thresholds(np.zeros((len(years),1)),years,doy)

    def test_cross_year_fragment_and_event_start_counts(self):
        x=np.zeros((730,1));x[363:368,0]=[1,2,3,4,5]
        e,_=c.identify(x)
        a,_=c.summarize(x,e,0,365);b,_=c.summarize(x,e,365,730)
        np.testing.assert_equal(a[:3,0],[1,2,2]);np.testing.assert_equal(b[:3,0],[1,3,3])
        self.assertEqual(a[5,0],1);self.assertEqual(b[5,0],0)
        self.assertEqual(b[3,0],4);self.assertEqual(b[4,0],5)

    def test_missing_window_is_not_zero(self):
        x=np.zeros((365,1));x[20]=np.nan;e,_=c.identify(x)
        a,s=c.summarize(x,e,0,365)
        self.assertTrue(np.isnan(a).all());self.assertEqual(s[0],364)

    def test_no_event_intensity_missing(self):
        x=np.zeros((365,1));e,_=c.identify(x);a,_=c.summarize(x,e,0,365)
        np.testing.assert_equal(a[:3],0);self.assertTrue(np.isnan(a[3:5]).all())

    def test_hemisphere_windows_keep_native_site(self):
        x=np.zeros((730,1));x[125:128]=2;x[310:315]=3
        e,_=c.identify(x);y=np.repeat([1961,1962],365)
        north,_=c.annual(x,e,y,38);south,_=c.annual(x,e,y,-36)
        self.assertEqual(north[1,0,1,0],3)
        self.assertEqual(south[1,0,1,0],5)
        self.assertTrue(np.isnan(south[1,-1]).all())

    def test_native_coordinates_and_netcdf_roundtrip(self):
        from netCDF4 import Dataset
        from datetime import date
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'input.nc'
            n=(date(2000,12,31)-date(1960,1,1)).days+1
            with Dataset(p,'w') as ds:
                for dim,size in [('time',n),('lat',2),('lon',1)]:ds.createDimension(dim,size)
                v=ds.createVariable('time','i4',('time',));v[:]=np.arange(n);v.units='days since 1960-01-01';v.calendar='proleptic_gregorian'
                ds.createVariable('lat','f8',('lat',))[:]=[38,-36]
                ds.createVariable('lon','f8',('lon',))[:]=[25]
                for name in ('tmin','tmax'):
                    v=ds.createVariable(name,'f4',('time','lat','lon'));v.units='K'
                    v[:,0,:]=280 if name=='tmin' else 290
                    v[:,1,:]=300 if name=='tmin' else 310
            with Dataset(p) as ds:
                keep,y,d,lat,lon=c.load_axes(ds)
                np.testing.assert_equal(lat,[38,-36]);self.assertEqual(keep.sum(),41*365)
                north=c.read_temperature(ds,0,keep);south=c.read_temperature(ds,1,keep)
                np.testing.assert_allclose(south-north,20)
            th,h,e,du=c.compute(north,y,d);out,sup=c.annual(h,e,y,38)
            q=Path(folder)/'row.nc';c.write_row(q,38,lon,y,th,h,e,du,out,sup,{'test':True},c.annual_qc(north,np.full_like(north,10),y),'1971-2000')
            with Dataset(q) as ds:
                self.assertEqual(ds.latitude,38);self.assertEqual(ds.variables['time'].calendar,'365_day')
                self.assertTrue(np.ma.getmaskarray(ds.variables['event'][:32]).all())
                self.assertTrue(np.ma.getmaskarray(ds.variables['HWN_EHF'][0,0]).all())
                np.testing.assert_equal(ds.variables['HWN_EHF'][0,1:],0)


def sample_qc(folder):
    files=sorted(Path(folder).glob('*.npz'))
    if len(files)!=8:raise ValueError('Expected eight sample NPZ files')
    for p in files:
        with np.load(p) as d:
            h=d['EHF'][:,None];e=d['event'][:,None]
            expected,_=c.identify(h)
            np.testing.assert_equal(e,expected)
            assert not np.any((e==1)&(~np.isfinite(h)|(h<=0)))
            good=np.isfinite(e)
            assert np.sum(good)>0
            print(p.stem,'event days=',int(np.nansum(e)),'unknown days=',int((~good).sum()))
    print('Real sample indicator checks passed. Inspect sample_metrics.csv before full run.')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--sample-dir');args=parser.parse_args()
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(Validation)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful():raise SystemExit(1)
    if args.sample_dir:sample_qc(args.sample_dir)
