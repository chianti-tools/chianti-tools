import math
import unittest
from chianti_tools.rt import hydrogenic_radiative as h

class TestHydrogenicRadiative(unittest.TestCase):
    def test_threshold(self):
        self.assertAlmostEqual(h.threshold_cm(1),109677.5834,places=3)
        self.assertGreater(h.threshold_cm(2),4*h.threshold_cm(1))
    def test_energy(self):
        self.assertEqual(h.energy_cm(1,1),0)
        self.assertAlmostEqual(h.energy_cm(1,2)/h.threshold_cm(1),.75)
        self.assertAlmostEqual(h.energy_cm(1,3)-h.energy_cm(1,2),h.wavenumber_cm(1,3,2),places=9)
    def test_vacuum(self):
        self.assertTrue(6564<h.wavelength_vacuum_A(1,3,2)<6566)
        self.assertTrue(4862<h.wavelength_vacuum_A(1,4,2)<4864)
    def test_radial_analytic(self):
        self.assertAlmostEqual(h.radial_dipole(2,1,1,0),256/(81*math.sqrt(6)),places=12)
    def test_a_lyman(self):
        self.assertLess(abs(h.einstein_A(1,2,1,1,0)/6.2648e8-1),1e-4)
    def test_scaling(self):
        self.assertAlmostEqual(h.einstein_A(2,4,1,2,0)/h.einstein_A(1,4,1,2,0),16*h.mass_factor(2)/h.mass_factor(1),places=12)
    def test_reduced(self):
        self.assertAlmostEqual(h.reduced_to_A(1,1),h.threshold_cm(1))
    def test_quadrature(self):
        a=h.einstein_A(1,20,6,18,5)
        self.assertLess(abs(h.einstein_A(1,20,6,18,5,extra=8)/a-1),1e-8)
    def test_ground(self):
        self.assertEqual(h.branch_state(1,1,0),())
    def test_metastable(self):
        for z in (1,2):
            b=h.branch_state(z,2,0)
            self.assertEqual([e[2] for e in b],["2E1","M1"])
            self.assertAlmostEqual(sum(e[4] for e in b),1)
            self.assertGreater(b[0][4],.99999)
    def test_branched_3p(self):
        b=h.branch_state(1,3,1)
        self.assertEqual([(e[0],e[1]) for e in b],[(1,0),(2,0)])
        self.assertTrue(.11<b[1][4]<.13)
    def test_explicit_rates(self):
        self.assertEqual(h.branch_state(1,3,1,rates={(1,0):3,(2,0):1})[1][4],.25)
    def test_reject(self):
        for call,args in [(h.einstein_A,(3,2,1,1,0)),(h.einstein_A,(1,2,0,1,0)),(h.einstein_A,(1,2,1,2,0)),(h.energy_cm,(1,101)),(h.branch_state,(1,2,2)),(h.reduced_to_A,(1,-1))]:
            with self.assertRaises(ValueError):call(*args)
        for rates in ({(1,0):1},{(1,0):0,(2,0):0},{(1,0):float("nan"),(2,0):1}):
            with self.assertRaises(ValueError):h.branch_state(1,3,1,rates=rates)

if __name__=="__main__":unittest.main()
