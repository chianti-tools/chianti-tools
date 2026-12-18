import unittest,tempfile
import numpy as np
from chianti_tools.rt import bhw_extreme_hot as x
from chianti_tools.rt.bhw_hot_metal_ff import ChargeGaunt,FF_CONSTANT,K_EV
from test_m12_8k1d3 import tables

class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        for z in x.CHARGES:tables(cls.tmp.name,z,1+z/10)
        ms=[ChargeGaunt(cls.tmp.name,z) for z in x.CHARGES]
        ep=np.array([[FF_CONSTANT*np.sqrt(1e9)*m.z**2*m.band(np.array([1e9]),b,8)[0] for b in x.BANDS] for m in ms])
        cls.model=x.ExtremeCoefficients(ms,ep,129)
    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()
    def test_boundaries(self):
        t=np.array([1,1e4,1e8,1e8+1,1e9,1e9+1,1e10,1e10+1,1e4])
        np.testing.assert_array_equal(x.classify(t,[0]*8+[1]),[4,0,0,1,1,2,2,3,5])
    def test_no_extrapolation(self):
        for t in [1e9-1,1e10+1,np.nan]:
            with self.assertRaises(ValueError):self.model.evaluate([t])
        with self.assertRaises(ValueError):x.residual_metal_power(self.model,[1e9],[1],[1],[1,.08]+[.001]*8)
    def test_coefficients(self):
        t=np.array([1e9,3e9,1e10]);c=self.model.evaluate(t)
        for i,z in enumerate(x.CHARGES):
            for j,b in enumerate(x.BANDS):
                lo,hi=np.array(b[1:])[:,None]/(K_EV*t)
                exact=FF_CONSTANT*np.sqrt(t)*z*z*(1+z/10)*np.exp(-lo)*(-np.expm1(lo-hi))
                np.testing.assert_allclose(c[:,i,j],exact,rtol=2e-5)
    def test_scaling(self):
        ab=np.array([1,.08]+[.001]*8);h,f=x.electron_factors(ab)
        self.assertAlmostEqual(h,1.16);self.assertAlmostEqual(f,h+sum(x.CHARGES)*.001)
        p=x.residual_metal_power(self.model,[2e9,2e9],[1,2],[1,3],ab)
        np.testing.assert_allclose(p[1],12*p[0])
    def test_partition_and_no_double_count(self):
        v=np.array([[2,0],[1,0],[1,0],[3,0.]])
        p=np.zeros((4,2,3));p[:,0,:]=np.arange(1,5)[:,None]
        d=dict(phase_term_volume_cm3=v,phase_volume_cm3=np.array([[2,0,4,2,0],[0,0,0,1,1]]),power_erg_s=p,conditional_power_erg_s=p.sum(0))
        np.testing.assert_array_equal(x.reason_volumes(d),[[2,1,3,2,0,0],[0,0,0,1,0,1]])
        m=np.array([[2,3,4],[0,0,0.]])
        ab=[1,.08]+[.001]*8
        c,total=x.conditional(d,m,ab)
        np.testing.assert_allclose(total,p.sum(0)+c+m)
        self.assertTrue(np.all(c[1]==0))
        m[1,0]=1
        with self.assertRaises(ValueError):x.conditional(d,m,ab)
    def test_nonfinite_states(self):
        for nh in [-1,np.nan,0]:
            with self.assertRaises(ValueError):x.residual_metal_power(self.model,[2e9],[nh],[1],[1,.08]+[.001]*8)
if __name__=='__main__':unittest.main()
