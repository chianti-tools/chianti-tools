import unittest
import numpy as np
from chianti_tools.rt.extended_hot_cie import RateLink,solve
from chianti_tools.rt.state import IonLayout
from chianti_tools.rt.hot_ionization_reference import finite_rate,scalar_reference,mj_window_probability,rr_kinematic_factor

def link(z,q,c=2.,r=1.,enabled=(True,True),interval=True):
    return RateLink(z,q,[1e9,1e10],[c,c],[r,r],np.array(enabled),np.array([interval]),'synthetic fixture')
class Tests(unittest.TestCase):
    def test_chain(self):
        l=IonLayout((1,2));f,ne,s=solve(l,[1,.1],[2e9],[1],[link(1,0),link(2,0),link(2,1,3)])
        np.testing.assert_allclose(f[0],[1/3,2/3,1/9,2/9,6/9])
        np.testing.assert_allclose(ne,[2/3+.1*14/9]);self.assertTrue(s.all())
    def test_missing_element(self):
        f,ne,s=solve(IonLayout((1,2)),[1,.1],[2e9],[1],[link(1,0),link(2,1)])
        self.assertTrue(np.isnan(f[0,2:]).all());self.assertTrue(np.isnan(ne[0]));np.testing.assert_equal(s,[[1,0]])
    def test_empty(self):
        f,ne,s=solve(IonLayout((1,)),[1],[2e9],[1],[])
        self.assertTrue(np.isnan(f).all() and np.isnan(ne).all() and not s.any())
    def test_masks(self):
        f,ne,s=solve(IonLayout((1,)),[1],[1e9,2e9,1e10,2e10,2e9],[1,1,1,1,101],[link(1,0,interval=False)])
        np.testing.assert_equal(s[:,0],[0,0,1,0,0])
    def test_invalid(self):
        with self.assertRaises(ValueError):link(1,0,enabled=(True,False))
        with self.assertRaises(ValueError):solve(IonLayout((1,)),[1],[2e9],[1],[link(1,0),link(1,0)])
    def test_stiff(self):
        f,ne,s=solve(IonLayout((1,)),[1],[1e10],[1],[link(1,0,1e100,1e-100)])
        self.assertTrue(s[0,0]);self.assertAlmostEqual(f[0,1],1);self.assertTrue(f[0,0]>0)
    def test_independent_stationary(self):
        f,_,_=solve(IonLayout((1,2)),[1,.1],[3e9],[1],[link(1,0),link(2,0,4,3),link(2,1,7,5)])
        M=np.array([[-4,3,0],[4,-10,5],[1,1,1]],float)
        np.testing.assert_allclose(f[0,2:],np.linalg.solve(M,[0,0,1]))
    def test_window(self):
        e=[13000,20000,40000];s=np.array([1,2,3])*1e-22;u=s*.1
        for t in (1e9,1e10,2.6e10):
            v=finite_rate(t,e,s,u)
            self.assertAlmostEqual(v[1]/scalar_reference(t,e,s),1,places=12)
            self.assertAlmostEqual(v[0]/v[1],.9);self.assertAlmostEqual(v[2]/v[1],1.1)
            self.assertTrue(0<mj_window_probability(t,e[0],e[-1])<1)
    def test_rr_factor(self):
        f=rr_kinematic_factor([1e4,1e9,1e10]);self.assertTrue(np.all(np.diff(f)<0))
        self.assertAlmostEqual(f[0],1,places=5)
    def test_bad_beam(self):
        with self.assertRaises(ValueError):finite_rate(1e9,[1,2],[1,1],[0,2])
if __name__=='__main__':unittest.main()
