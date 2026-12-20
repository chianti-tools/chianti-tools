import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt import hot_emission_reference as h
class TestReference(unittest.TestCase):
    def test_table(self):
        f=h.read_table(Path(__file__).resolve().parents[1]/'atomic/rec/table1.dat')
        self.assertEqual(len(f),330);self.assertEqual(len(h.CHANNELS),19)
    def test_no_extrapolation(self):
        f=(1e-10,.7,10,1e6,0,0)
        y,m=h.total_rr([1e8,1e9],26,0,f)
        self.assertEqual(m.tolist(),[True,False]);self.assertTrue(np.isnan(y[1]))
    def test_low_z_no_hot_support(self):
        y,m=h.total_rr([1e8],1,0,(1e-10,.7,10,1e6,0,0))
        self.assertFalse(m[0]);self.assertTrue(np.isnan(y[0]))
    def test_formula(self):
        t=1e8;a,b,t0,t1,c,t2=f=(1e-10,.7,10,1e6,.1,1e8)
        b+=c*np.exp(-t2/t);u=np.sqrt(t/t0);v=np.sqrt(t/t1)
        y,m=h.total_rr([t],26,0,f)
        self.assertAlmostEqual(y[0]/(a/(u*(1+u)**(1-b)*(1+v)**(1+b))),1,places=13)
    def test_ee(self):
        self.assertGreater(h.ee_svensson([1e9])[0],h.ee_svensson([1e8])[0])
        with self.assertRaises(ValueError):h.ee_svensson([1e10])
    def test_bad_T(self):
        with self.assertRaises(ValueError):h.total_rr([np.nan],26,0,(1.,.5,1.,1.,0,0))
    def test_state(self):
        f=np.concatenate([np.eye(z+1)[-1] for z in h.Z_LIST])[None,:];ab=np.ones(10)
        ne=np.array([sum(h.Z_LIST)])
        v=h.state_em([1.],ne,[1.],f,ab)
        self.assertEqual(v.shape,(1,19));self.assertEqual(v[0,0],ne[0]);self.assertEqual(v[0,2],0)
        with self.assertRaises(ValueError):h.state_em([1.],ne+1,[1.],f,ab)
