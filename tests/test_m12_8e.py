"""Offline E controls; no external executable or previous qualification run."""
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
from qualify_m12_8e import select_cells,cases_from_profile,compare_refinement
from chianti_tools.rt.reference_models import Zone,moments
from chianti_tools.rt.state import IonLayout
from chianti_tools.rt.sed import SED
from chianti_tools.rt.superwind_audit import PC

class TestM128e(unittest.TestCase):
    def test_selection(self):
        r=np.arange(1.,10.)
        t=np.array([1e3,2e4,3e4,1e6,1e8,5e4,1e4,1e9,3e5])
        n=np.arange(1.,10.);v=n[::-1]
        s=select_cells(r,t,n,v)
        self.assertEqual(len(set(s.values())),6)
        self.assertEqual(s['inner_warm_domain'],1)
        self.assertEqual(s['hottest'],4)
        self.assertTrue(all(1e4<=t[i]<=1e8 for i in s.values()))
        self.assertEqual(s,select_cells(r,t,n,v))
    def test_invalid_profile(self):
        with self.assertRaises(ValueError):select_cells(np.arange(8.),np.ones(8)*1e4,np.ones(8),np.ones(8))
        with self.assertRaises(ValueError):select_cells(np.arange(1.,9.),np.ones(8)*1e3,np.ones(8),np.ones(8))
    def test_illumination(self):
        r=np.arange(1.,9.)
        layout=IonLayout((1,2,6,7,8,10,12,14,16,26))
        fs=np.zeros((8,layout.nstages));fs[:,layout.offsets[:-1]]=1
        p=SimpleNamespace(temperature_K=np.geomspace(1e4,1e7,8),hydrogen_density_cm3=np.arange(1.,9.),layout=layout,fractions=fs)
        abund=np.ones(30)*1e-4;abund[0]=1.;abund[1]=.1
        st=SimpleNamespace(plasma_state=p,radius_pc=r,inner_pc=r-.2,outer_pc=r+.2,velocity_km_s=np.column_stack([r,r*0,r*0]),abundance_30=abund,ne_historical_cm3=np.ones(8),volume_cm3=r,time_Myr=1.,cycles=2)
        sed=SED.powerlaw(1.,1e5,-1,luminosity_erg_s=1e38)
        cases,records,info=cases_from_profile(st,sed)
        self.assertEqual(len(cases),6)
        for c in cases:
            k=records[c.name]['index'];self.assertEqual(c.n_H,p.hydrogen_density_cm3[k]);self.assertEqual(c.temperature_K,p.temperature_K[k])
            self.assertAlmostEqual(moments(c.spectrum,c.n_H)['F_total_erg_cm2_s']/(1e38/(4*np.pi*(r[k]*PC)**2)),1.)
            self.assertEqual(c.abundance['Fe'],abund[25]);self.assertEqual(c.abundance['Li'],0.)
            self.assertEqual(c.identity,records[c.name]['case_sha256'])
            self.assertLessEqual(c.column_cm2,1e10)
    def test_refinement_gate(self):
        z=Zone(1.,.5,1e4,1.,1.,{'H':[.5,.5]})
        compare_refinement(z,z)
        with self.assertRaises(ValueError):compare_refinement(z,Zone(1.,.4,1e4,1.,1.,{'H':[.6,.4]}))

if __name__=='__main__':unittest.main()
