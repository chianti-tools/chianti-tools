import math, unittest
import numpy as np
from chianti_tools.rt import hydrogenic_recombination as r

class TestRecombination(unittest.TestCase):
    def setUp(self):
        self.table=np.array([[0,math.log(1e-18)],[20,math.log(1e-18)]])
    def test_constant_cross_section(self):
        for z in (1,2):
            for n,l in ((1,0),(3,0),(3,2)):
                for t in (100.,1e4,1e7):
                    I=r.binding_erg(z,n);kt=r.K*t
                    expected=2*(2*l+1)*math.sqrt(2/math.pi)/(r.C_CM_S**2*(r.ME*kt)**1.5)*1e-18/z**2*kt*(I*I+2*I*kt+2*kt*kt)
                    self.assertLess(abs(r.level_rate(z,n,l,t,self.table)/expected-1),1e-12)
    def test_degeneracy(self):
        self.assertAlmostEqual(r.level_rate(1,3,2,1e4,self.table)/r.level_rate(1,3,0,1e4,self.table),5)
    def test_ground_threshold(self):
        self.assertTrue(6.30e-18<math.exp(float(r.ground_log_sigma(1,0.)))<6.31e-18)
    def test_analytic_scaling(self):
        u=np.linspace(0,8,100)
        np.testing.assert_allclose(np.exp(r.ground_log_sigma(1,u)-r.ground_log_sigma(2,u)),4,rtol=1e-13)
    def test_ground_rate(self):
        self.assertTrue(1.57e-13<r.ground_rate(1,1e4)<1.59e-13)
    def test_ground_refine(self):
        a=r.ground_rate(2,1e7)
        self.assertLess(abs(r.ground_rate(2,1e7,cutoff=80,order=32)/a-1),1e-12)
    def test_cutoff(self):
        self.assertLess(abs(r.level_rate(1,1,0,1e7,self.table,cutoff=40)/r.level_rate(1,1,0,1e7,self.table,cutoff=80)-1),1e-12)
    def test_no_extrapolation(self):
        with self.assertRaises(ValueError):r.level_rate(1,1,0,1e7,np.array([[0.,-40.],[.001,-41.]]))
    def test_temperature_rejected(self):
        for t in (0,99,1.e7+1,float('nan'),float('inf')):
            with self.assertRaises(ValueError):r.ground_rate(1,t)
    def test_bad_levels(self):
        for z,n,l in ((3,1,0),(1,0,0),(2,2,2),(1,101,0)):
            with self.assertRaises(ValueError):r.level_rate(z,n,l,1e4,self.table)
    def test_bad_table(self):
        for a in ([[1.,-40.],[2.,-41.]],[[0.,-40.],[0.,-41.]],[[0.,float('nan')],[1.,-41.]],[[0.]]):
            with self.assertRaises(ValueError):r.level_rate(1,1,0,1e4,a)
    def test_near_threshold_gap(self):
        a=self.table.copy();a[0,0]=r.FIRST_NODE
        self.assertAlmostEqual(r.level_rate(1,1,0,100,a)/r.level_rate(1,1,0,100,self.table),1.,places=12)
    def test_unsupported_controls(self):
        with self.assertRaises(ValueError):r.ground_rate(1,1e4,cutoff=10)
