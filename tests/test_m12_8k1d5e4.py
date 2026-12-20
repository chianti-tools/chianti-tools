import unittest
import numpy as np
from chianti_tools.rt import relativistic_continuum as e
class TestContinuum(unittest.TestCase):
    def setUp(self):
        self.a={k:np.zeros(s) for k,s in [('aII',(9,3)),('aIII',(9,3)),('bII',(9,2)),('bIII',(9,2)),('cII',(7,5)),('Gf1',(3,5)),('Gf2',(2,5))]}
        self.a['aII'][0,0]=self.a['aIII'][0,0]=2.
        self.m=e.ElectronElectron(self.a)
    def test_bolometric(self):
        t=np.array([1e8,1e10]);np.testing.assert_allclose(self.m.bolometric_fit(t),2*e.FACTOR*(e.K_EV*t/e.REST_EV)**1.5,rtol=1e-14)
    def test_band_analytic(self):
        t=np.array([1e8,1e9]);p,s=self.m.band(t,100.,10000.)
        x=100/(e.K_EV*t);y=10000/(e.K_EV*t)
        np.testing.assert_allclose(p,self.m.bolometric_fit(t)*(np.exp(-x)-np.exp(-y)),rtol=1e-13)
        np.testing.assert_array_equal(s,2)
    def test_partial_and_missing(self):
        t=np.array([1e8,1e9]);p,s=self.m.band(t,3.1,13.6)
        np.testing.assert_array_equal(s,[2,1]);p,s=self.m.band(t,1.5,3.1)
        np.testing.assert_array_equal(s,[2,0]);self.assertEqual(p[1],0)
    def test_domain(self):
        for t in [1e7,1e11,np.nan]:
            with self.assertRaises(ValueError):self.m.band(np.array([t]),100,10000)
        with self.assertRaises(ValueError):self.m.spectrum(1e8,1e-5)
    def test_density_scaling(self):
        p=np.zeros((2,3));v=p.copy();partial=p.copy()
        e.accumulate(p,v,partial,p.copy(),np.array([0,1]),np.array([1e8,1e8]),np.array([2.,4.]),np.array([3.,3.]),self.m)
        np.testing.assert_allclose(p[1],4*p[0]);np.testing.assert_allclose(v[0],v[1])
    def test_invalid_ids(self):
        p=np.zeros((2,3))
        with self.assertRaises(ValueError):e.accumulate(p,p.copy(),p.copy(),p.copy(),np.array([-1]),np.array([1e8]),np.array([2.]),np.array([3.]),self.m)
    def test_parser(self):
        parts=[]
        for k,v in self.a.items():
            dims=''.join('[%d]'%n for n in v.shape)
            parts.append('static const double '+k+dims+' = {'+','.join('%+.8e'%x for x in v.flat)+'};')
        a=e.read_coefficients('\n'.join(parts));np.testing.assert_array_equal(a['aII'],self.a['aII'])
        with self.assertRaises(ValueError):e.read_coefficients('bad')
if __name__=='__main__':unittest.main()
