import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt import high_temperature_policy as h
from chianti_tools import cie

class TestHighTemperaturePolicy(unittest.TestCase):
    def setUp(self):
        self.d=cie.read_atomic_fit_data(Path(__file__).resolve().parents[1]/'atomic')
        self.m=h.Model(h.IonLayout((1,2)),[1,.1],self.d,np.ones((30,30)))
        self.t=np.array([1.01e9,3e9,1e10,1.01e10])
        self.n=np.array([.1,.2,.3,.4])
        self.cap=(1e9,np.array([.01,.99,.01,.02,.97]))
    def test_strict(self):
        r=self.m.evaluate(self.t,self.n,'strict',self.cap)
        self.assertTrue(np.isnan(r.fractions).all() and np.isnan(r.electron_density_cm3).all())
        self.assertFalse(r.status.any())
    def test_extended(self):
        r=self.m.evaluate(self.t,self.n,'extended')
        np.testing.assert_array_equal(r.status[:3],2)
        self.assertTrue(np.isnan(r.fractions[-1]).all())
        np.testing.assert_allclose(r.electron_density_cm3[:3],self.n[:3]*(r.fractions[:3]@np.array([0,1,0,.1,.2])))
    def test_cap(self):
        r=self.m.evaluate(self.t,self.n,'capped',self.cap,above_limit_cap=True)
        np.testing.assert_array_equal(r.fractions,np.tile(self.cap[1],(4,1)))
        np.testing.assert_array_equal(r.atomic_temperature_K,1e9)
        np.testing.assert_array_equal(r.status,1)
    def test_extended_above_cap_opt_in(self):
        r=self.m.evaluate(self.t,self.n,'extended',self.cap,above_limit_cap=True)
        np.testing.assert_array_equal(r.status[-1],1)
        np.testing.assert_array_equal(r.fractions[-1],self.cap[1])
        np.testing.assert_array_equal(r.atomic_temperature_K[:3,0],self.t[:3])
    def test_missing_endpoint_is_unknown(self):
        r=self.m.evaluate(self.t,self.n,'capped')
        self.assertTrue(np.isnan(r.fractions).all())
    def test_incomplete_chain(self):
        m=h.Model(h.IonLayout((1,14)),[1,.0001],self.d,np.ones((30,30)))
        r=m.evaluate(self.t,self.n,'extended')
        self.assertTrue(np.isnan(r.fractions[:,2:]).all() and np.isnan(r.electron_density_cm3).all())
        self.assertTrue(np.all(r.electron_density_lower_cm3<=r.electron_density_upper_cm3))
    def test_fallback_whole_element(self):
        m=h.Model(h.IonLayout((1,14)),[1,.0001],self.d,np.ones((30,30)))
        p=np.r_[0,1,np.zeros(14),1]
        r=m.evaluate(self.t,self.n,'extended',(1e9,p))
        np.testing.assert_array_equal(r.status[:3],[[2,1]]*3)
        np.testing.assert_array_equal(r.fractions[:3,2:],np.tile(p[2:],(3,1)))
    def test_matrix_and_rates(self):
        t=np.array([1e9,2e9,1e10])
        for z in (1,2):
            f=self.m.element(z,t)
            for i,temp in enumerate(t):
                vals=[]
                for q in range(z):
                    c,r,d,k=self.m.links[z,q]
                    ion=cie._col_rate(temp,c)*k
                    rec=cie._rr_rate(temp,r)+cie._hdr_rate(temp,d)
                    vals.append(ion/rec)
                p=np.r_[1,np.cumprod(vals)];p/=p.sum()
                np.testing.assert_allclose(f[i],p,rtol=2e-12,atol=0)
    def test_rr_reader(self):
        text='! Badnell (RR) 20230511\n# Z N M W A B T0 T1 C T2\n14 13 1 2 1e-9 .5 10 1e6\n14 13 2 4 2e-9 .6 10 1e6 .1 20\n'
        r=h.read_c25_rr(text)
        self.assertEqual(set(r),{(14,13)})
        self.assertEqual(r[14,13].a,1e-9)
        with self.assertRaises(ValueError):h.read_c25_rr(text+'14 13 1 2 1e-9 .5 10 1e6\n')
        with self.assertRaises(ValueError):h.read_c25_rr(text.replace('20230511','20230101'))
    def test_rr_uncommented_column_header(self):
        # Regression for workstation ValueError: invalid literal 'Z'.
        text=('! Badnell (RR) 20230511\n'
              ' Z N M W A B T0 T1 C T2\n'
              '14 13 1 2 1D-9 .5 10 1e6\n'
              ' Z N M W A B T_0 T_1 C T_2\n'
              '16 15 1 2 2d-9 .5 12 1e6 .1 20\n')
        r=h.read_c25_rr(text)
        self.assertEqual(set(r),{(14,13),(16,15)})
        self.assertEqual(r[16,15].a,2e-9)
        with self.assertRaisesRegex(ValueError,'line 6'):
            h.read_c25_rr(text+'Z N M W A WRONG T0 T1 C T2\n')
        with self.assertRaisesRegex(ValueError,'line 6'):
            h.read_c25_rr(text+'26 25 1 2 bad .5 10 1e6\n')
        with self.assertRaisesRegex(ValueError,'duplicate'):
            h.read_c25_rr(text+'14 13 1 2 1e-9 .5 10 1e6\n')
    def test_coefficient_scope(self):
        t=np.array([1e7,1e9,1e10])
        a,v,c=h.coefficient_temperature(t,1e8,5e9,'capped')
        self.assertTrue(np.isnan(a[0]));np.testing.assert_array_equal(a[1:],[1e9,5e9])
        np.testing.assert_array_equal(v,[False,True,False]);np.testing.assert_array_equal(c,[False,False,True])
    def test_fail_closed(self):
        with self.assertRaises(ValueError):self.m.evaluate([1e9],[1],'extended')
        with self.assertRaises(ValueError):self.m.evaluate(self.t,self.n,'invalid')
        with self.assertRaises(ValueError):self.m.evaluate(self.t,self.n,'strict',above_limit_cap=True)
        with self.assertRaises(ValueError):self.m.evaluate(self.t,self.n,'capped',(2e9,self.cap[1]))
        with self.assertRaises(ValueError):self.m.element(1,np.array([1.1e10]))
    def test_supplement_coverage_manufactured(self):
        # Test parser/charge mapping only; these fabricated coefficients are
        # NOT atomic data and are never used by the qualification driver.
        from chianti_tools.rt.residual_hot_state import Z
        extra={}
        for z in Z:
            for n in range(z):
                if (z,n) not in self.d.rr:extra[z,n]=cie.RRFit(z,n,1e-9,.5,10.,1e6)
        self.assertEqual(len(extra),20)
        m=h.Model(h.IonLayout(Z),[1,.1]+[.0001]*8,self.d,np.ones((30,30)),extra)
        self.assertEqual(m.complete,Z)
        x=m.evaluate(self.t,self.n,'extended')
        self.assertTrue(np.isfinite(x.electron_density_cm3[:3]).all())
        self.assertTrue(np.isnan(x.electron_density_cm3[-1]))
        self.assertEqual(sum(v['RR_source']=='C25_RR_supplement' for v in m.ledger),20)
