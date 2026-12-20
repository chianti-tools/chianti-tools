import numpy as np
import unittest
from chianti_tools.rt import independent_excitation as b, hydrogenic_born as h

class Tests(unittest.TestCase):
    def test_sublevel_multiplicity(self):
        assert b.magnetic_total([1,2,3],2)==11
        np.testing.assert_equal(b.magnetic_total([[1,2],[3,4]],1),[5,11])
    
    def test_invalid_sublevel(self):
        for v in ([1],[-1,2],[1,np.nan]):
            with self.assertRaises(ValueError):b.magnetic_total(v,1)
    
    def test_upsilon_conversion(self):
        t=1e7;D=h.K_EV*t
        np.testing.assert_allclose(b.upsilon_rate(t,D,.1),8.629e-6*.1/(2*np.sqrt(t)*np.e))
        assert b.upsilon_rate(t,D,0)==0
    
    def test_invalid_upsilon(self):
        for t,d,y in [(0,1,1),(1,-1,1),(1,1,-1),(1,1,np.nan)]:
            with self.assertRaises(ValueError):b.upsilon_rate(t,d,y)
    
    def test_compare_does_not_activate(self):
        assert b.compare(1.1,1)['within_diagnostic_20pct']
        assert not b.compare(1.1,1)['production_activation']
        assert not b.compare(2,1)['within_diagnostic_20pct']
        with self.assertRaises(ValueError):b.compare(1,0)
    
    def test_mb_new_node_convergence(self):
        q=b.finite_mb_diagnostic(26,1,2.15e7)
        assert q>0
        np.testing.assert_allclose(q,b.finite_mb_diagnostic(26,1,2.15e7,192,192),rtol=1e-6,atol=0)
    
    def test_mb_reject_outside(self):
        for T in (0,1e9,np.nan):
            with self.assertRaises(ValueError):b.finite_mb_diagnostic(26,1,T)

if __name__=="__main__":unittest.main()
