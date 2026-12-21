import unittest
import numpy as np
from scipy.special import ndtr
from chianti_tools.rt.bhw_velocity_profiles import profile,thermal_sigma,velocity_edges
class TestProfiles(unittest.TestCase):
    def test_gaussian(self):
        e=np.array([-3.,-1.,0.,1.,3.])
        p=profile([0],[1],[5],e)
        np.testing.assert_allclose(p['thermal'],5*np.diff(ndtr(e)),rtol=1e-14)
        np.testing.assert_allclose(p['thermal_tails'],[5*ndtr(-3)]*2)
    def test_delta_final_edge(self):
        p=profile([-2,0,2,3],[0]*4,[1,2,3,4],[-2,0,2])
        np.testing.assert_equal(p['bulk'],[1,5]);np.testing.assert_equal(p['thermal'],[1,5]);self.assertEqual(p['thermal_tails'],[0,4])
    def test_moments(self):
        p=profile([-10,10],[3,5],[1,3],[-100,100])
        self.assertEqual(p['centroid_km_s'],5);self.assertEqual(p['bulk_variance_km2_s2'],75);self.assertEqual(p['combined_variance_km2_s2'],96)
    def test_ion_mass(self):
        self.assertAlmostEqual(thermal_sigma([1e8],1)[0]/thermal_sigma([1e8],56)[0],np.sqrt(56))
    def test_nested(self):
        e=velocity_edges();v=[-12000,0,300,22000];s=[200,2,500,10000];p=[1,1e4,2e3,4]
        fine=profile(v,s,p,e);coarse=profile(v,s,p,e[::2])
        np.testing.assert_allclose(fine['thermal'].reshape(-1,2).sum(1),coarse['thermal'],atol=1e-9)
        np.testing.assert_allclose(fine['bulk'].reshape(-1,2).sum(1),coarse['bulk'])
    def test_empty(self):
        p=profile([0],[1],[0],[-1,1]);self.assertIsNone(p['centroid_km_s']);self.assertEqual(p['thermal'].sum(),0)
    def test_invalid(self):
        for a in [([0],[-1],[1]),([0],[1],[-1]),([np.nan],[1],[1])]:
            with self.assertRaises(ValueError):profile(*a,[-1,1])
    def test_extreme_tails(self):
        p=profile([100,-100],[1,1],[2,3],[-2,2])
        np.testing.assert_equal(p['thermal_tails'],[3,2]);self.assertEqual(p['thermal'].sum(),0)
