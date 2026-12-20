import unittest
import numpy as np
from chianti_tools.rt import independent_recombination as b

class Tests(unittest.TestCase):
    def test_ground_threshold_and_scaling(self):
        self.assertAlmostEqual(float(b.coulomb_1s_sigma(1,0))/6.30e-18,1)
        np.testing.assert_allclose(b.coulomb_1s_sigma(26,np.array([0,4.,100.])*26**2)*26**2,
                                   b.coulomb_1s_sigma(1,np.array([0,4.,100.])),rtol=1e-13)
    def test_ground_invalid(self):
        for z,E in ((0,1),(26,-1),(1,np.nan)):
            with self.assertRaises(ValueError):b.coulomb_1s_sigma(z,E)
    def test_finite_window(self):
        self.assertLess(b.finite_1s_mj(26,1e9,1000),b.finite_1s_mj(26,1e9,2000))
        with self.assertRaises(ValueError):b.finite_1s_mj(26,1e9,1e6)
    def test_classical_scaling(self):
        a=np.array([[0.,-40.],[.2,-41.],[2.,-46.],[8.,-60.]])
        h,_=b.classical_rr(1,2,1,10000,a)
        fe,_=b.classical_rr(26,2,1,10000*26**2,a)
        np.testing.assert_allclose(fe/h,26,rtol=1e-12)
    def test_classical_no_extrapolation(self):
        a=np.array([[0.,-40.],[.01,-41.]])
        v,window=b.classical_rr(1,2,1,10000,a)
        self.assertGreater(v,0);self.assertLess(window,48)
        with self.assertRaises(ValueError):b.classical_rr(1,2,1,1e9,a)
    def test_DR_resonance_units(self):
        # Nahar et al. selected unblended r satellite, logT=7.5.
        v=b.narrow_resonance_mb(4612.63,3.798e-20,10**7.5)
        self.assertLess(abs(float(v)/1.52e-14-1),.03)
        np.testing.assert_allclose(b.narrow_resonance_mb(4612.63,2*3.798e-20,10**7.5),2*v,rtol=1e-14,atol=0)
        np.testing.assert_allclose(b.narrow_resonance_mb(4612.63,3.798e-20,np.array([10**7.5,10**7.5])),[v,v],rtol=1e-14,atol=0)
    def test_DR_invalid(self):
        for E,S,T in ((-1,1,1e8),(1,-1,1e8),(1,1,1e10)):
            with self.assertRaises(ValueError):b.narrow_resonance_mb(E,S,T)
    def test_effective_partition(self):
        self.assertAlmostEqual(float(b.effective_partition(2.35e-13,3.29e-13))/9.4e-14,1)
        with self.assertRaises(ValueError):b.effective_partition(2,1)

if __name__=='__main__':unittest.main()
