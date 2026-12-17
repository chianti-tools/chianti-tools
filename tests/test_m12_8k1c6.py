import unittest
import numpy as np
from chianti_tools.rt import hydrogenic_excitation as e, hydrogenic_cascade as c
class TestExcitation(unittest.TestCase):
 def setUp(self):
  self.rows={(n,l,1,0):np.arange(1.,9.) for n in range(2,6) for l in range(n)}
 def test_exact_nodes(self):
  for i,t in enumerate(e.T_AXIS):self.assertEqual(e.strength(t,np.arange(1.,9.)),i+1)
 def test_linear_midpoint(self):self.assertAlmostEqual(e.strength((e.T_AXIS[1]+e.T_AXIS[2])/2,np.arange(1.,9.)),2.5)
 def test_no_extrapolation(self):
  for t in (100.,1e7,float('nan')):
   with self.assertRaises(ValueError): e.injection(t,self.rows)
 def test_missing_row(self):
  del self.rows[3,1,1,0]
  with self.assertRaises(ValueError): e.injection(1e4,self.rows)
 def test_detailed_balance(self):
  q,d=e.rates(10000.,(3,2),(1,0),2.)
  self.assertAlmostEqual(q/d,5*np.exp(-c.photon_energy_erg(1,3,1)/(e.rr.K*10000)))
 def test_capture_ground_zero(self):self.assertEqual(e.injection(1e4,self.rows)[0],0)
 def test_invalid_upsilon(self):
  with self.assertRaises(ValueError):e.rates(1e4,(2,1),(1,0),-1)
 def test_distinct_components(self):
  a,b=e.component_power(2.,3.,5.,7.,11.);self.assertEqual(a,42.);self.assertEqual(b,110.)
 def test_zero_parent(self):
  a,b=e.component_power(2,0,3,4,5);self.assertEqual(a,0);self.assertEqual(b,30)
 def test_zero_neutral(self):
  a,b=e.component_power(2,3,0,4,5);self.assertEqual(a,24);self.assertEqual(b,0)
 def test_invalid_component(self):
  with self.assertRaises(ValueError):e.component_power(2,3,4,np.nan,5)
 def test_he_not_scaled(self):
  with self.assertRaises(ValueError):e.coeffs(1e4,self.rows,c.build(2,5))
if __name__=='__main__':unittest.main()
