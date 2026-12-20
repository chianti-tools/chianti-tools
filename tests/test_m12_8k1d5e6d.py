import unittest
import numpy as np
from chianti_tools.rt import residual_hot_state as h

class Model:
    def band(self,t,lo,hi):
        return np.ones(len(t))*2e-24,np.where(t<2e9,2,1).astype(np.uint8)

class TestResidual(unittest.TestCase):
    def setUp(self):self.ab=np.ones(10)
    def test_ceiling(self):self.assertEqual(h.ceiling(self.ab),sum(h.Z))
    def test_mass(self):
        H,E,N=h.electron_inventory([2.,0.],[4.,0.],2.,self.ab)
        np.testing.assert_array_equal(H,[1,0]);self.assertEqual(E[0],sum(h.Z));self.assertEqual(N[0],.25);self.assertTrue(np.isnan(N[1]))
    def test_no_point(self):
        a=h.evaluate([1.1e9,1e10,1.01e10],[1,2,3],[1,2,3],self.ab,Model())
        self.assertTrue(np.isnan(a['point_ne_cm3']).all());self.assertFalse(a['element_supported'].any())
        self.assertTrue(np.isnan(a['conditional_ee_window_upper_power_erg_s'][2]).all())
        np.testing.assert_array_equal(a['ee_window_status'][:,0],[2,1,0])
    def test_conditional_power(self):
        a=h.evaluate([1.1e9],[2],[3],self.ab,Model())
        np.testing.assert_allclose(a['conditional_ee_window_upper_power_erg_s'],2e-24*(2*sum(h.Z))**2*3)
    def test_gate(self):
        for T in (1e9,0,np.nan):
            with self.assertRaises(ValueError):h.evaluate([T],[1],[1],self.ab,Model())
    def test_missing_window(self):
        class Empty:
            def band(self,t,lo,hi):return np.zeros(len(t)),np.zeros(len(t),int)
        a=h.evaluate([1.1e9],[1],[1],self.ab,Empty())
        self.assertTrue(np.isnan(a['conditional_ee_window_upper_power_erg_s']).all())
    def test_aggregate(self):
        v=np.array([1.,2.,3.]);a=h.evaluate([1.1e9,3e9,1.1e10],[1,1,1],v,self.ab,Model())
        p,s=h.aggregate([0,0,1],[0,0,1],v,a['conditional_ee_window_upper_power_erg_s'],a['ee_window_status'],2)
        np.testing.assert_allclose(p.sum((0,1)),np.nansum(a['conditional_ee_window_upper_power_erg_s'],axis=0))
        np.testing.assert_allclose(s.sum((0,1,3)),[6,6,6])
    def test_invalid_mass(self):
        with self.assertRaises(ValueError):h.electron_inventory([1],[0],1,self.ab)
    def test_false_zero_rejected(self):
        with self.assertRaises(ValueError):h.aggregate([0],[0],[1],np.zeros((1,3)),np.zeros((1,3),int),1)
