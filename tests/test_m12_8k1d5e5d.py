import unittest
import numpy as np
from chianti_tools.rt.bhw_coverage_recovery import ceiling_coefficients,reduce
class TestRecovery(unittest.TestCase):
    def test_component_limits(self):
        t=[2,3,4,5];ne=[1]*4
        c,e=ceiling_coefficients(t,ne,[1,3],[[2,4,np.nan],[3,np.nan,np.nan]])
        np.testing.assert_allclose(e,[3,1,np.nan])
        np.testing.assert_allclose(c,[[np.nan,4,np.nan],[np.nan,4,np.nan],[3,4,np.nan],[3,4,np.nan]])
    def test_no_gap_fill(self):
        c,e=ceiling_coefficients([2,3,4],[1,1,1],[1,2,3],[[1],[np.nan],[5]])
        np.testing.assert_allclose(c.ravel(),[np.nan,np.nan,5])
    def test_density(self):
        c,e=ceiling_coefficients([4,4],[100,101],[1,3],[[1],[2]])
        np.testing.assert_allclose(c.ravel(),[2,np.nan])
    def test_empty_table(self):
        c,e=ceiling_coefficients([4],[1],[],np.empty((0,2)))
        self.assertTrue(np.isnan(c).all())
    def test_zero_is_not_missing(self):
        p,v=reduce(np.array([0,0,1]),[1,2,3],[[0],[np.nan],[2]],2)
        np.testing.assert_array_equal(p[:,0],[0,2]);np.testing.assert_array_equal(v[:,0],[1,3])
    def test_bad_inputs(self):
        with self.assertRaises(ValueError):ceiling_coefficients([2],[1],[1],[[0]])
        with self.assertRaises(ValueError):reduce(np.array([0]),[1],[[-1]],1)
