import unittest
import numpy as np
from scipy.integrate import quad
from scipy.special import kve
from chianti_tools.rt import relativistic_total_rates as r
class Tests(unittest.TestCase):
    def test_flux_tail(self):
        for T in (1e6,1e9,2.558217176481781e10,3e10):
            kt=r.K_EV*T
            for x in (0,.01,2,10):
                v=quad(lambda y:r.flux_weight(y*kt,T)*kt,x,np.inf,epsrel=1e-10)[0]
                self.assertAlmostEqual(v/r.flux_tail(x*kt,T),1,places=9)
    def test_flux_mean_speed(self):
        for T in (1e6,1e9,3e10):
            theta=r.K_EV*T/r.REST_EV
            self.assertAlmostEqual(r.flux_tail(0,T)/r.C,2*theta*(theta+1)/kve(2,1/theta),places=13)
            self.assertLess(r.flux_tail(0,T),r.C)
    def test_constant_ionization(self):
        for T in (1e9,3e10):
            lo,hi=1e3,1e6;s=1e-20
            v=r.finite_ionization(T,lambda E:s,lo,hi)
            self.assertAlmostEqual(v/(s*(r.flux_tail(lo,T)-r.flux_tail(hi,T))),1,places=10)
    def test_rr_analytic(self):
        for T in (1e6,1e9,3e10):
            kt=r.K_EV*T;I=100.;g=2.;S=1e-18
            lo,hi=0.,4*kt
            v=r.finite_rr(T,lambda ph:S*(I/ph)**2,I,g,lo,hi)
            exact=r.C*g*S*(I/r.REST_EV)**2/kve(2,r.REST_EV/kt)*(-np.expm1(-4))
            self.assertAlmostEqual(v/exact,1,places=10)
    def test_rr_cross_section_equivalence(self):
        T=2e10;I=300.;g=3.;s=1e-20
        lo,hi=1.,2e6
        a=r.finite_rr(T,lambda ph:s,I,g,lo,hi)
        b=r.finite_ionization(T,lambda E:s*g*(I+E)**2/(E*(E+2*r.REST_EV)),lo,hi)
        self.assertAlmostEqual(a/b,1,places=9)
    def test_dr_bounds(self):
        for T in (1e9,3e10):
            kt=r.K_EV*T;lo,hi=.2*kt,4*kt;S=1e-20
            a,b=r.dr_window_bounds(T,lo,hi,S)
            actual=S*r.finite_ionization(T,lambda E:1/(hi-lo),lo,hi)
            self.assertLessEqual(a,actual);self.assertLessEqual(actual,b)
            self.assertLessEqual(a,r.narrow_dr(T,kt,S));self.assertLessEqual(r.narrow_dr(T,kt,S),b)
    def test_unknown_bounds(self):
        v=r.conditional_total(1e9,1e-12,100.,1e6,provenance='fixture')
        self.assertIsNone(v.upper_cm3_s);self.assertIsNone(v.relative_gap())
        v=r.conditional_total(1e9,1e-12,100.,1e6,high_sigma_bound=1e-20,provenance='fixture')
        self.assertIsNone(v.upper_cm3_s)
    def test_conditional_envelope(self):
        T=3e10;s=1e-20;lo,hi=100.,1e6
        val=r.finite_ionization(T,lambda E:s,lo,hi)
        v=r.conditional_total(T,val,lo,hi,low_sigma_bound=s,high_sigma_bound=s,provenance='analytic fixture')
        self.assertAlmostEqual(v.upper_cm3_s/(s*r.flux_tail(0,T)),1,places=10)
    def test_rr_dr_no_double_count(self):
        a=r.RateBounds(1.,2.,'RR');b=r.RateBounds(2.,3.,'DR')
        self.assertEqual(r.combine_rr_dr(a,b,Z=26,parent_charge=25).upper_cm3_s,5.)
        self.assertIsNone(r.combine_rr_dr(a,None,Z=26,parent_charge=25).upper_cm3_s)
        self.assertEqual(r.combine_rr_dr(a,None,Z=26,parent_charge=26),a)
        with self.assertRaises(ValueError):r.combine_rr_dr(a,b,Z=26,parent_charge=26)
        with self.assertRaises(ValueError):r.combine_rr_dr(a,b,Z=26,parent_charge=25,unified=True)
    def test_invalid(self):
        for f in [lambda:r.flux_weight(-1,1e9),lambda:r.flux_tail(1,4e10),lambda:r.finite_rr(1e9,lambda E:1,-1,2,0,10),lambda:r.finite_ionization(1e9,lambda E:-1,0,10),lambda:r.narrow_dr(1e9,1,-1),lambda:r.finite_ionization(1e9,lambda E:1,0,10,[20]),lambda:r.RateBounds(2.,1.,'fixture')]:
            with self.assertRaises(ValueError):f()
    def test_df_window(self):
        e=[4.,100.,50000.];s=[1e-18,1e-20,1e-24]
        a=r.rr_df_window(e,s,1e9,correct_transfer=False)
        b=r.rr_df_window(e,s,1e9)
        self.assertLess(b,a);self.assertGreaterEqual(b/a,1/(1+50000/(2*r.REST_EV)))
        with self.assertRaises(ValueError):r.rr_df_window(e,[1.,0.,1.],1e9)
    def test_df_table_identity(self):
        from pathlib import Path
        p=Path(__file__).resolve().parents[1]/'qualification/private/m12_8k1d5e6b/Fe_Dirac_Fock_RR.csv'
        a=np.loadtxt(p,delimiter=',',skiprows=1)
        self.assertEqual(a.shape,(41,6))
        self.assertEqual(a[0,0],4.);self.assertEqual(a[-1,0],50326.87)
        self.assertEqual(a[0,-1],1.523);self.assertEqual(a[-1,-1],7.427e-6)
        self.assertTrue(np.all(np.diff(a[:,0])>0));self.assertTrue(np.all(a[:,1:]>0))
if __name__=='__main__':unittest.main()
