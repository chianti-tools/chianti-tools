import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt import relativistic_rate_acquisition as r
P=Path(__file__).resolve().parents[1]/'qualification/private/m12_8k1d5e6a'
class Tests(unittest.TestCase):
    def setUp(self):self.c=r.read_carbon(P/'carbon_mrbeb.csv');self.fe=r.read_iron(P/'iron_unified_total.csv')
    def test_inventory(self):self.assertEqual(len(self.c),12);self.assertEqual(len(self.fe),11)
    def test_threshold(self):
        for row in self.c.values():self.assertEqual(r.carbon_sigma(row[0],row),0)
    def test_positive(self):
        for row in self.c.values():
            self.assertTrue(all(r.carbon_sigma(e,row)>0 for e in np.geomspace(row[0]*1.01,1e6,50)))
    def test_seam(self):
        for row in self.c.values():
            e=16*row[0];self.assertLess(abs(r.carbon_sigma(e,row,'low')/r.carbon_sigma(e,row,'high')-1),.03)
    def test_domain(self):
        with self.assertRaises(ValueError):r.carbon_sigma(1e6+1,self.c[5,'1s'])
        with self.assertRaises(ValueError):r.partial_rate(1e8,self.c[5,'1s'])
    def test_iron_charge(self):
        self.assertEqual(r.iron_node(self.fe,9.,24),7.36e-14)
        self.assertEqual(r.iron_node(self.fe,9.,26),1.22e-13)
        with self.assertRaises(ValueError):r.iron_node(self.fe,9.,23)
    def test_iron_no_extrapolation(self):
        with self.assertRaises(ValueError):r.iron_node(self.fe,9.1,26)
        with self.assertRaises(ValueError):r.iron_node(self.fe,8.05,26)
    def test_partial(self):
        for T in (1e9,1e10,3e10):
            rate,prob=r.partial_rate(T,self.c[5,'1s']);self.assertGreater(rate,0);self.assertTrue(0<prob<1)
if __name__=='__main__':unittest.main()
