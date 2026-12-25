"""Focused integration tests only; no previous atomic qualification replay."""
import os
import sys
import unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'examples'))
from m12_9_6_applications import fixture_bhw
from chianti_tools.rt.amr_applications import *
from chianti_tools.rt.sed import SED
from chianti_tools.rt.radial_transport import SphericalShellGrid

LIB=os.environ.get('CHIANTI_M1296_LIBRARY')
ATOMIC=ROOT/'atomic'
AB=np.array([1.,.082,.00049])

class Applications(unittest.TestCase):
    def test_coarse_conservation(self):
        m,h=fixture_bhw(2)
        self.assertEqual(h['native_count'].sum(),64)
        np.testing.assert_allclose(h['coarse_moments'].sum(axis=0)[:3],h['native_moments'][:3],rtol=2e-15)
        np.testing.assert_allclose(h['coarse_moments'][:,0],m.volume_cm3)
        self.assertTrue(np.all(h['temperature_K']>=10000))

    def test_temperature_guard_no_clipping(self):
        with self.assertRaises(ValueError):rate_table(ATOMIC,[1e3,1e8])
        r=rate_table(ATOMIC,[1e4,2e4])
        with self.assertRaises(ValueError):r.evaluate_balance([9999.])
        self.assertEqual(r.temperature_K[0],1e4)

    def test_extended_rate_regimes(self):
        t=np.array([1e3,1e4,2e4,1e8,3e8,1e9,1e10,2e10])
        r=rate_table(ATOMIC,t,extended=True)
        c,rr,dr=r.evaluate(t)
        self.assertTrue(np.isfinite(c+rr+dr).all())
        np.testing.assert_array_equal(rate_temperature_regime(t,True),[1,0,0,0,2,3,3,4])
        baseline=rate_table(ATOMIC,t[1:4]); b=baseline.evaluate(t[1:4])
        for x,y in zip((c,rr,dr),b):
            np.testing.assert_array_equal(x[1:4],y)
            np.testing.assert_array_equal(x[-1],x[-2])
        with self.assertRaises(ValueError):rate_table(ATOMIC,t,allow_legacy_outside=True,extended=True)

    @unittest.skipUnless(LIB,'native library required')
    def test_extended_cartesian_pipeline(self):
        m,h=fixture_bhw(2);T=np.array([1e3,1e4,2e4,1e8,3e8,1e9,1e10,2e10])
        r=rate_table(ATOMIC,T,extended=True)
        p,src=prepare(ATOMIC,SED.powerlaw(13.6,13600,-1.4,luminosity_erg_s=1e38),16,(13.6,13600),LIB)
        states,a,b=bhw_solve(m,T,h['hydrogen_density_cm3'],AB,r,p,src,np.zeros(3),LIB)
        self.assertLess(b['max_residual'],1e-7)
        self.assertLess(b['angular_energy_closure'],1e-12)
        np.testing.assert_array_equal(states[2].temperature_K,T)
        for i,j in zip(LAYOUT.offsets[:-1],LAYOUT.offsets[1:]):np.testing.assert_allclose(a['fractions'][:,:,i:j].sum(axis=2),1.)
        self.assertTrue(np.isfinite(a['fractions']).all())

    def test_thomson_support(self):
        f,ok=electron_scatter_partial([1e4,1e10],np.ones(2),np.array([1.,100.,1e4]),np.ones((2,2)))
        np.testing.assert_array_equal(ok,[[True,False],[False,False]])
        self.assertGreater(f[0],0);self.assertEqual(f[1],0)

    @unittest.skipUnless(LIB,'native library required')
    def test_cartesian_pipeline(self):
        m,h=fixture_bhw(2);T=h['temperature_K'];nh=h['hydrogen_density_cm3']
        r=rate_table(ATOMIC,T);p,src=prepare(ATOMIC,SED.powerlaw(13.6,13600,-1.4,luminosity_erg_s=1e38),16,(13.6,13600),LIB)
        states,a,b=bhw_solve(m,T,nh,AB,r,p,src,np.zeros(3),LIB)
        self.assertLess(b['max_residual'],1e-7);self.assertLess(b['angular_energy_closure'],1e-12)
        self.assertLess(b['pencil_unit_flux_closure'],1e-12);self.assertGreater(b['pencil_supported_groups'],0)
        np.testing.assert_array_equal(states[2].temperature_K,T)
        for i,j in zip(LAYOUT.offsets[:-1],LAYOUT.offsets[1:]):np.testing.assert_allclose(a['fractions'][:,:,i:j].sum(axis=2),1.)
        self.assertTrue(np.all(a['energy_flux']>=0))
        self.assertTrue(np.all(np.sum(a['force_absorption_dyn_cm3']*m.centers_cm,axis=1)>=0))
        l,meta=bhw_line(m,states[2],a['electron_density_cm3'][2],h['velocity_kms'],ATOMIC,LIB,None)
        self.assertTrue(l['complete'].all());self.assertEqual(meta['known_volume_fraction'],1)
        np.testing.assert_allclose(l['intrinsic_known'].sum()+l['intrinsic_tail_known'].sum(),l['power']@m.volume_cm3/(4*np.pi),rtol=1e-12)
        self.assertLessEqual(l['known_emergent'].sum(),l['intrinsic_known'].sum()*(1+1e-12))

    @unittest.skipUnless(LIB,'native library required')
    def test_spherical_pipeline(self):
        grid=SphericalShellGrid(np.linspace(1e18,1e19,9));radius=(grid.faces_cm[:-1]+grid.faces_cm[1:])/2
        T=np.linspace(1e4,2e4,8);nh=np.linspace(3,1,8)
        r=rate_table(ATOMIC,T);p,src=prepare(ATOMIC,SED.powerlaw(13.6,13600,-1.4,luminosity_erg_s=1e36),16,(13.6,13600),LIB)
        states,a,b=radial_solve(grid,radius,T,nh,AB,r,p,src,LIB)
        self.assertLess(b['max_residual'],1e-7);self.assertLess(b['energy_closure'],1e-12)
        self.assertTrue(np.all(np.diff(a['energy_faces_erg_s'],axis=1)<=1e-10*src.luminosity_erg_s))
        np.testing.assert_array_equal(states[2].temperature_K,T)
        l,meta=spherical_line(grid,states[2],a['electron_density_cm3'][2],np.linspace(100,400,8),ATOMIC,LIB,None)
        self.assertLess(meta['max_shell_volume_error'],1e-4);self.assertTrue(l['complete'].all())
        np.testing.assert_allclose(l['intrinsic_known'].sum()+l['intrinsic_tail_known'].sum(),l['power']@grid.volumes_cm3/(4*np.pi),rtol=1e-4)
        self.assertLessEqual(l['known_emergent'].sum(),l['intrinsic_known'].sum()*(1+1e-12))

if __name__=='__main__':unittest.main()
