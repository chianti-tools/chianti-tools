import unittest
import numpy as np
from chianti_tools.rt import hydrogenic_case as h, hydrogenic_cascade as c

class TestCaseB(unittest.TestCase):
    def setUp(self):self.g=c.build(1,4)
    def inj(self,n,l):
        a=np.zeros(len(self.g.edges));a[c.index(n,l)]=1
        return a
    def test_ground_excluded(self):
        p,t,m,g,tr=h.solve_b(self.g,self.inj(1,0));self.assertEqual(p.sum()+t+m+g+tr,0)
    def test_2p_tag(self):
        p,t,m,g,tr=h.solve_b(self.g,self.inj(2,1));self.assertEqual(p.sum(),0);self.assertEqual(tr,1);self.assertEqual(g,1)
    def test_2s_sinks(self):
        p,t,m,g,tr=h.solve_b(self.g,self.inj(2,0));self.assertAlmostEqual(t+m,1);self.assertEqual(tr,0)
    def test_3p_conversion(self):
        p,t,m,g,tr=h.solve_b(self.g,self.inj(3,1));self.assertEqual(p[3,1],0);self.assertEqual(p[3,2],1);self.assertAlmostEqual(t+m,1)
    def test_3s(self):
        p,t,m,g,tr=h.solve_b(self.g,self.inj(3,0));self.assertEqual(p[3,2],1);self.assertEqual(tr,1)
    def test_graph_unchanged(self):
        p=c.solve(self.g,self.inj(3,1))[0];h.solve_b(self.g,self.inj(3,1))
        np.testing.assert_array_equal(c.solve(self.g,self.inj(3,1))[0],p)
    def test_branch_normalization(self):
        for ids,lines,p in h.case_b_graph(self.g).edges[1:]:self.assertAlmostEqual(p.sum(),1)
    def test_nonLyman_increases(self):
        a=np.arange(10,dtype=float)
        p=c.solve(self.g,a)[0];b=h.solve_b(self.g,a)[0]
        self.assertTrue(np.all(b[:,2:]>=p[:,2:]-1e-14))
    def test_backward(self):
        a=np.arange(10,dtype=float)
        b=h.solve_b(self.g,a)[0]
        self.assertAlmostEqual(b[3,2],a@c.line_yield(h.case_b_graph(self.g),3,2))
    def test_energy(self):
        a=self.inj(4,1);p,t,m,g,tr=h.solve_b(self.g,a)
        en=sum(p[u,l]*c.photon_energy_erg(1,u,l) for u in range(2,5) for l in range(1,u))
        en+=(t+m+tr)*c.photon_energy_erg(1,2,1)
        self.assertAlmostEqual(en/(c.rr.H*c.rad.C_CM_S*c.rad.energy_cm(1,4)),1)
    def test_batch(self):
        a=np.arange(10,dtype=float);p=h.solve_b(self.g,np.stack([a,2*a]))[0];np.testing.assert_allclose(p[1],2*p[0])
    def test_invalid_capture(self):
        with self.assertRaises(ValueError):h.solve_b(self.g,[-1]*10)
