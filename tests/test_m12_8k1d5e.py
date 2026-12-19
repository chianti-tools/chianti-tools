import unittest
import numpy as np
from scipy.integrate import quad
from chianti_tools.rt import bhw_xray_high_temperature as h
from chianti_tools.rt import bhw_xray_lines as x

class TestHighTemperature(unittest.TestCase):
    def test_reasons(self):
        t=np.array([1e5,1e8,1e8,5e8,5e8,2e9])
        s=np.array([[0],[1],[0],[0],[0],[0]])
        np.testing.assert_array_equal(h.classify('FeXXV',t,[1,1,1,1,101,1],s)[:,0],[2,0,6,5,4,3])
    def test_held(self):
        self.assertEqual(h.classify('SXVI',[1e8],[1],[[0]])[0,0],1)
        with self.assertRaises(ValueError):h.classify('SXVI',[1e8],[1],[[1]])
    def test_known_outside(self):
        with self.assertRaises(ValueError):h.classify('FeXXV',[5e8],[1],[[2]])
    def test_bounds(self):
        self.assertEqual(h.diagnostic_bounds('FeXXV')[1],1e9)
        self.assertIsNone(h.diagnostic_bounds('SiXIV'))
        self.assertIsNone(h.diagnostic_bounds('SXVI'))
    def test_juttner_momentum_reference(self):
        # Independent momentum-space integration of manufactured constant sigma.
        T=1e9;theta=x.K*T/8.1871057769e-7
        mc=8.1871057769e-7/1.602176634e-9
        e=np.geomspace(1.,5000.,200);s=np.full_like(e,2e-20)
        q=h.juttner_partial_rate(e,s,T,1.)
        def g(p):return p*p*np.exp(-(np.hypot(1,p)-1)/theta)
        norm=quad(g,0,np.inf,epsabs=1e-12)[0]
        a,b=np.sqrt((e[[0,-1]]/mc)*(2+e[[0,-1]]/mc))
        ref=quad(lambda p:g(p)*p/np.hypot(1,p),a,b,epsabs=1e-12)[0]/norm*2e-20*2.99792458e10
        self.assertAlmostEqual(q['partial_rate_cm3_s']/ref,1.,places=8)
        self.assertFalse(q['complete_rate'])
    def test_juttner_no_extrapolation(self):
        a=h.juttner_partial_rate([1,10],[1e-20,1e-20],1e9,1)
        b=h.juttner_partial_rate([1,10,100],[1e-20]*3,1e9,1)
        self.assertLess(a['partial_rate_cm3_s'],b['partial_rate_cm3_s'])
        self.assertGreater(a['omitted_above_grid_probability'],b['omitted_above_grid_probability'])
        with self.assertRaises(ValueError): h.juttner_partial_rate([2,10],[1,1],1e9,1)
    def test_invalid(self):
        with self.assertRaises(ValueError):h.classify('FeXXV',[np.nan],[1],[[0]])
        with self.assertRaises(ValueError):h.juttner_partial_rate([1,2],[1,-1],1e9,1)

if __name__=='__main__':unittest.main()
