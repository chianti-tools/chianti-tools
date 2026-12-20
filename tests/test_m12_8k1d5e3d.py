import unittest
import numpy as np
from scipy.special import kve
from chianti_tools.rt import high_temperature_cascade as c, hydrogenic_born as h
from chianti_tools.rt import relativistic_excitation as r

def rows(N):
    for n,l in c.levels(N):
        for k in range(1,n):
            for j in (l-1,l+1):
                if 0<=j<k:yield (k,j,n,l),1.+k

class TestCascade(unittest.TestCase):
    def test_graph(self):
        g=c.build('hydrogenic',26,5,rows(5))
        self.assertEqual(len(g.states),15)
        for i,(ids,b) in enumerate(g.edges):
            self.assertTrue(np.all(ids<i))
            if len(ids):self.assertAlmostEqual(sum(b),1.)
    def test_energy_and_photon_closure(self):
        for family in ('hydrogenic','helium_like'):
            g=c.build(family,26,5,rows(5));a=np.arange(len(g.states),dtype=float)
            b=c.cascade(g,a);self.assertAlmostEqual(sum(b['terminal_cm3_s']),sum(a))
            self.assertTrue(np.isclose(b['line_power_erg_cm3_s'].sum()+b['retained_energy_erg_cm3_s'],b['initial_energy_erg_cm3_s'],rtol=1e-13,atol=0))
            for u in range(2,6):
                for l in range(1,u):self.assertTrue(np.isclose(a@c.backward(g,u,l),b['line_photon_cm3_s'][u,l],rtol=1e-13))
    def test_reservoir(self):
        g=c.build('helium_like',2,5,rows(5));a=np.zeros(15);a[1]=1
        b=c.cascade(g,a);self.assertEqual(b['line_photon_cm3_s'].sum(),0);self.assertGreater(b['retained_energy_erg_cm3_s'],0)
    def test_invalid(self):
        with self.assertRaises(ValueError):c.build('hydrogenic',1,5,[])
        g=c.build('hydrogenic',1,5,rows(5))
        with self.assertRaises(ValueError):c.cascade(g,-np.ones(15))
        with self.assertRaises(ValueError):c.charge('triplet',26)
    def test_rr_constant(self):
        # Analytic polynomial moments in x; explicit finite upper endpoint.
        from scipy.special import gammainc,gamma
        for z in (1,26):
            I=.5*h.HARTREE_EV*z*z;T=1e9;kt=h.K_EV*T;theta=kt/h.MC2_EV
            sig=1e-18;tab=np.array([[0,np.log(sig)],[20,np.log(sig)]])
            a,b,upper=c.partial_rr(z,1,0,T,tab)
            x=upper/kt;m=[gamma(k+1)*gammainc(k+1,x) for k in range(4)]
            pre=2*r.C_CM_S/kve(2,1/theta)*sig/z**2/h.MC2_EV**2
            self.assertTrue(np.isclose(a,pre*(I*I*m[0]+2*I*kt*m[1]+kt**2*m[2]),rtol=1e-12,atol=0))
            self.assertTrue(np.isclose(b,pre*(I**3*m[0]+3*I**2*kt*m[1]+3*I*kt**2*m[2]+kt**3*m[3])*c.EV_ERG,rtol=1e-12,atol=0))
    def test_rr_reference_and_support(self):
        tab=np.array([[0.,-40.],[.5,-41.],[2.,-47.]])
        a,b,e=c.partial_rr(26,3,1,1e10,tab)
        self.assertTrue(np.allclose([a,b],c.rr_reference(26,3,1,1e10,tab),rtol=1e-10,atol=0))
        self.assertLessEqual(e,c.PHOTON_CAP_EV-.5*h.HARTREE_EV*26**2/9)
        with self.assertRaises(ValueError):c.partial_rr(26,1,0,1e11,tab)
    def test_missing_archive_terms(self):
        g=c.build('hydrogenic',1,5,rows(5))
        with self.assertRaises(ValueError):c.excitation_vector(g,[],1e8)
