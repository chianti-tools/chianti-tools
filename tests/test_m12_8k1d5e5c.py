import unittest
import numpy as np
from chianti_tools.rt.hot_coefficient_table import compile_ion,evaluate
def fixture():
    def p(t,a,b):
        return dict(T_K=t,status='computed_finite_bound_model',coefficient_erg_cm3_s=[a,b],density_enabled=[True,True])
    return dict(label='FeXXV',status='sample_qualified_candidate',components=[dict(label='w'),dict(label='z')],
                points=[p(1e6,1e-20,0),p(2e6,2e-20,0),p(4e6,4e-20,1e-20)],
                intervals=[dict(lo_K=1e6,hi_K=2e6,enabled=[True,False],max_sample_relative=[.001,None]),
                           dict(lo_K=2e6,hi_K=4e6,enabled=[False,False],max_sample_relative=[.006,None])])
class Tests(unittest.TestCase):
    def test_exact(self):
        y,s=evaluate(compile_ion(fixture()),2e6,1)
        np.testing.assert_equal(s,[1,0]);self.assertEqual(y[0],2e-20);self.assertTrue(np.isnan(y[1]))
    def test_interpolate(self):
        y,s=evaluate(compile_ion(fixture()),[1.5e6,3e6],1)
        np.testing.assert_equal(s,[[2,0],[0,0]]);self.assertAlmostEqual(y[0,0]/1.5e-20,1)
    def test_outside_and_density(self):
        y,s=evaluate(compile_ion(fixture()),[1e9,1e6,1e5],[1,101,1])
        self.assertTrue(np.isnan(y).all());self.assertFalse(s.any())
    def test_broadcast(self):
        y,s=evaluate(compile_ion(fixture()),[[1e6],[2e6]],[0,101])
        self.assertEqual(y.shape,(2,2,2));self.assertFalse(s[:,1].any())
    def test_bad_interval(self):
        f=fixture();f['intervals'][0]['enabled'][1]=True
        with self.assertRaises(ValueError):compile_ion(f)
    def test_bad_temperature(self):
        with self.assertRaises(ValueError):evaluate(compile_ion(fixture()),np.nan,1)
    def test_missing_ion(self):
        f=fixture();f.update(label='SXVI',points=[],intervals=[])
        y,s=evaluate(compile_ion(f),1e8,1)
        self.assertTrue(np.isnan(y).all());self.assertFalse(s.any())
    def test_exact_missing_not_interpolated(self):
        f=fixture();f['points'].insert(1,dict(T_K=1.5e6,status='unsupported_SCUPS'))
        y,s=evaluate(compile_ion(f),1.5e6,1)
        self.assertTrue(np.isnan(y).all());self.assertFalse(s.any())
if __name__=='__main__':unittest.main()
