"""Independent manufactured adapter tests only; no Cloudy run."""
import math
from pathlib import Path
import tempfile
import unittest
import numpy as np
from chianti_tools.rt.reference_models import planned_cases, ReferenceCase
from chianti_tools.rt.cloudy_onezone import deck, rows, read_zone, audit_continuum
from chianti_tools.rt.sed import RYD_EV

class TestCloudyAdapter(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.root=Path(self.tmp.name)
        self.cases=planned_cases()
    def tearDown(self):self.tmp.cleanup()
    def put(self,name,text):(self.root/name).write_text(text)
    def test_decks(self):
        for c in self.cases:
            for col in (c.column_cm2,c.column_cm2/10):
                inp,shape,loss=deck(c,col)
                self.assertIn('stop zone 1',inp)
                self.assertIn('no molecules',inp)
                self.assertNotIn('extrapolate',shape)
                self.assertEqual('constant temperature' in inp,c.mode=='fixed_T')
                self.assertIn(f'set dr {math.log10(col/c.n_H):.16g}',inp)
                self.assertLessEqual(max(loss.values()),1e-12)
                a=np.array([[float(x) for x in l.split()] for l in shape.splitlines()])
                np.testing.assert_array_equal(a[:,0],c.spectrum.energy_eV[:len(a)]/RYD_EV)
                self.assertTrue(np.all(a[:,1]>0))
    def test_abundances(self):
        inp,_,_=deck(self.cases[0],1e10)
        self.assertIn('element helium off',inp)
        inp,_,_=deck(self.cases[1],1e10)
        self.assertIn('element helium abundance -1',inp)
        self.assertIn('element carbon off',inp)
    def test_unregistered(self):
        with self.assertRaises(ValueError):deck(self.cases[0],1e12)
        with self.assertRaises(ValueError):deck(self.cases[0],1e10,.7)
    def test_numeric_prefix(self):
        self.put('a','#depth\n1 2 3 extra words\n')
        np.testing.assert_array_equal(rows(self.root/'a',3,'depth',3),[[1,2,3]])
    def test_header_required(self):
        self.put('a','#wrong\n1 2 3\n')
        with self.assertRaises(ValueError):rows(self.root/'a',3,'depth',3)
    def test_bad_numeric(self):
        self.put('a','#depth\n1 NaN 3\n')
        with self.assertRaises(ValueError):rows(self.root/'a',3,'depth',3)
    def zone_fixture(self):
        self.put('overview.dat','#depth Te Htot hden eden\n5e7 1e4 100 100 90\n')
        self.put('cooling.dat','#depth Te Htot Ctot\n5e7 1e4 1e-20 2e-20 Fe II\n')
        self.put('radius.dat','#NZONE radius depth dr\n1 1e20 5e7 1e8\n')
        self.put('ion_H.dat','#depth H H+\n5e7 10 90 0\n')
    def test_zone(self):
        self.zone_fixture();z,d=read_zone(self.cases[0],self.root,1e10)
        np.testing.assert_allclose(z.fractions['H'],[.1,.9])
        self.assertAlmostEqual(d['charge_residual_per_H'],0)
    def test_bad_density(self):
        self.zone_fixture();self.put('ion_H.dat','#depth H H+\n5e7 5 90\n')
        with self.assertRaisesRegex(ValueError,'abundance closure'):read_zone(self.cases[0],self.root,1e10)
    def test_bad_charge(self):
        self.zone_fixture();self.put('ion_H.dat','#depth H H+\n5e7 20 80\n')
        with self.assertRaisesRegex(ValueError,'charge closure'):read_zone(self.cases[0],self.root,1e10)
    def test_bad_column(self):
        self.zone_fixture()
        with self.assertRaisesRegex(ValueError,'column'):read_zone(self.cases[0],self.root,1e9)
    def test_multiple_zones(self):
        self.zone_fixture()
        with (self.root/'overview.dat').open('a') as f:f.write('5e7 1e4 100 100 90\n')
        with self.assertRaisesRegex(ValueError,'exactly one'):read_zone(self.cases[0],self.root,1e10)
    def continuum_fixture(self,scale=1.,trans=1.,extra=False):
        c=self.cases[2]; s=c.spectrum
        # Exactly aligned support and common band with extra exterior bins.
        edge=np.r_[s.energy_eV[0]*.9,np.geomspace(*s.energy_eV[[0,-1]],2049),s.energy_eV[-1]*1.1]
        e=(edge[1:]+edge[:-1])/2; dw=np.diff(edge)
        y=s.evaluate(e)*e*scale
        b=np.c_[e/RYD_EV,e/RYD_EV,dw/RYD_EV]
        if extra:b=np.vstack([b,[b[-1,0]*2,b[-1,0]*2,b[-1,2]]])
        np.savetxt(self.root/'bins.dat',b,header='Cont bin Anu/Ryd Anu/Ryd d(anu)/Ryd')
        np.savetxt(self.root/'continuum.dat',np.c_[e/RYD_EV,y,y*trans],header='energy incident transmitted')
        return c
    def test_continuum(self):
        c=self.continuum_fixture(extra=True);r=audit_continuum(c,self.root)
        self.assertLess(r['energy_L1'],1e-4);self.assertEqual(r['trailing_check_bin'],1)
    def test_continuum_flux_mismatch(self):
        c=self.continuum_fixture(scale=1.02)
        with self.assertRaisesRegex(ValueError,'spectrum mismatch'):audit_continuum(c,self.root)
    def test_attenuation(self):
        c=self.continuum_fixture(trans=.95)
        with self.assertRaisesRegex(ValueError,'not optically thin'):audit_continuum(c,self.root)
    def test_misaligned_bins(self):
        c=self.continuum_fixture()
        b=np.loadtxt(self.root/'bins.dat');b[5,0]*=1.01
        np.savetxt(self.root/'bins.dat',b,header='Cont bin Ryd')
        with self.assertRaisesRegex(ValueError,'grid mismatch'):audit_continuum(c,self.root)
if __name__=='__main__':unittest.main()
