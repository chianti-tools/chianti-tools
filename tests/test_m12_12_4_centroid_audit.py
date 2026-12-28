"""Regression for a cancellation-dominated audit centroid, not a new RT campaign."""
import unittest
from pathlib import Path
import importlib.util
import numpy as np
p=Path(__file__).resolve().parents[1]/"qualification/amr/qualify_m12_12_4.py"
spec=importlib.util.spec_from_file_location("audit",p)
audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)

class CentroidAuditTest(unittest.TestCase):
    def test_reported_near_zero(self):
        p=np.ones((2,2))
        e=np.array([-20.,0.,20.])
        a=np.array([-1.4481949950590914e-12,-1.3337231469506002e-12])
        b=np.array([-1.4464476883592864e-12,-1.3347843061544943e-12])
        with self.assertRaises(AssertionError):
            np.testing.assert_allclose(a,b,rtol=audit.RTOL,atol=0)
        self.assertLess(audit.centroid_parity(a,b,p,e),audit.RTOL)
    def test_real_discrepancy_rejected(self):
        with self.assertRaises(ValueError):
            audit.centroid_parity(np.array([0.]),np.array([1e-6]),np.ones((1,2)),[-20.,0.,20.])
    def test_zero_power_and_zero_scale(self):
        p=np.array([[0.],[1.]])
        e=np.array([-1.,1.])
        self.assertEqual(audit.centroid_parity(np.array([np.nan,0.]),np.array([np.nan,0.]),p,e),0.)
        with self.assertRaises(ValueError):
            audit.centroid_parity(np.array([np.nan,0.]),np.array([0.,0.]),p,e)
        with self.assertRaises(ValueError):
            audit.centroid_parity(np.array([np.nan,0.]),np.array([np.nan,1e-15]),p,e)
if __name__=="__main__":unittest.main()
