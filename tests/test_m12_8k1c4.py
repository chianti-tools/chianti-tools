import unittest,math
import numpy as np
from chianti_tools.rt import hydrogenic_cascade as c
from chianti_tools.rt import hydrogenic_radiative as r

class TestCascade(unittest.TestCase):
    def setUp(self):self.g=c.build(1,4)
    def inject(self,n,l):
        a=np.zeros(len(self.g.edges));a[c.index(n,l)]=1
        return c.solve(self.g,a)
    def test_ground(self):
        p,t,m,g=self.inject(1,0)
        self.assertEqual(p.sum()+t+m,0);self.assertEqual(g,1)
    def test_2p(self):
        p,t,m,g=self.inject(2,1)
        self.assertEqual(p[2,1],1);self.assertEqual(g,1)
    def test_2s(self):
        p,t,m,g=self.inject(2,0)
        self.assertEqual(p.sum(),0);self.assertAlmostEqual(t+m,1)
        self.assertGreater(t,.99999);self.assertGreater(m,0)
    def test_3s(self):
        p,t,m,g=self.inject(3,0)
        self.assertAlmostEqual(p[3,2],1);self.assertAlmostEqual(p[2,1],1)
    def test_3p(self):
        p,t,m,g=self.inject(3,1)
        b=r.branch_state(1,3,1)
        self.assertAlmostEqual(p[3,1],b[0][4]);self.assertAlmostEqual(p[3,2],b[1][4])
        self.assertAlmostEqual(t+m,b[1][4]);self.assertAlmostEqual(g,1)
    def test_forward_backward(self):
        a=np.arange(1,11)*1e-15
        p,*_=c.solve(self.g,a)
        for u in range(2,5):
            for l in range(1,u):self.assertAlmostEqual(p[u,l]/np.dot(a,c.line_yield(self.g,u,l)),1,places=13)
    def test_batch_linearity(self):
        a=np.arange(10,dtype=float)
        p,*_=c.solve(self.g,np.stack([a,2*a]))
        np.testing.assert_allclose(p[1],2*p[0])
    def test_line_energy(self):
        self.assertTrue(3e-12<c.photon_energy_erg(1,3,2)<3.1e-12)
    def test_energy_closure(self):
        p,t,m,g=self.inject(4,1)
        ev=sum(p[u,l]*c.photon_energy_erg(1,u,l) for u in range(2,5) for l in range(1,u))
        ev+=(t+m)*c.photon_energy_erg(1,2,1)
        self.assertAlmostEqual(ev/(c.rr.H*r.C_CM_S*r.energy_cm(1,4)),1)
    def test_bad_capture(self):
        for a in ([-1]*10,[float('nan')]*10,[0]*9):
            with self.assertRaises(ValueError):c.solve(self.g,a)
    def test_missing_edges(self):
        with self.assertRaises(ValueError):c.build(1,3,[])
    def test_duplicate_edges(self):
        with self.assertRaises(ValueError):c.build(1,2,[((1,0,2,1),1),((1,0,2,1),1)])
    def test_no_unqualified_large_analytic(self):
        with self.assertRaises(ValueError):c.build(1,21)
    def test_tail_numerical(self):
        for z in (1,2):
            for T in (100.,1e7):
                lo,x,hi=c.kramers_tail(z,T)
                lo2,y,hi2=c.kramers_tail(z,T,split=20000)
                self.assertTrue(lo<=y<=hi)
                self.assertLess((hi-lo)/x,1e-6)
                self.assertAlmostEqual(x/y,1,places=6)
    def test_tail_difference(self):
        a=c.kramers_tail(1,1e4,80)[1];b=c.kramers_tail(1,1e4,100)[1]
        self.assertAlmostEqual((a-b)/sum(c.kramers_shell(1,1e4,np.arange(81,101))),1,places=7)
    def test_Kramers_Milne_normalization(self):
        # Synthetic Kramers cross section, one l=0 rate times n^2
        # restores shell degeneracy. Independent accepted numerical integrator.
        for z in (1,2):
            for n in (60,100):
                u=np.linspace(0.,25.,251);tab=np.column_stack((u,math.log(c.SIGMA_K*n)-3*u))
                for T in (100.,1e4,1e7):
                    numeric=c.rr.level_rate(z,n,0,T,tab,order=32)*n*n
                    self.assertLess(abs(float(c.kramers_shell(z,T,n))/numeric-1),1e-11)
    def test_tail_reject(self):
        for args in ((1,1,100),(3,1e4,100),(1,1e4,20)):
            with self.assertRaises(ValueError):c.kramers_tail(*args)
