import unittest
import numpy as np
from chianti_tools.rt.bhw_synthetic_spectrum import bin_lines, HC_EV_A

class SpectrumTests(unittest.TestCase):
    def test_exact_edge_and_final_edge(self):
        b,lost=bin_lines([1,2,3,4],[2,3,5,7],[1,2,3])
        np.testing.assert_array_equal(b,[2,8])
        self.assertEqual(lost,7)
    def test_duplicate_energy_adds(self):
        b,lost=bin_lines([2,2],[4,5],[1,3])
        np.testing.assert_array_equal(b,[9]);self.assertEqual(lost,0)
    def test_window_loss(self):
        b,lost=bin_lines([.5,2,5],[3,4,6],[1,3])
        self.assertEqual(b.sum(),4);self.assertEqual(lost,9)
    def test_zero(self):
        b,lost=bin_lines([2],[0],[1,3]);self.assertEqual(b.sum()+lost,0)
    def test_invalid_inputs(self):
        for e,p,x in [([1],[-1],[1,2]),([1],[1],[2,1]),([np.nan],[1],[1,2]),([1],[np.inf],[1,2]),([1,2],[1],[1,2])]:
            with self.assertRaises(ValueError):bin_lines(e,p,x)
    def test_refinement_conserves_luminosity(self):
        e=HC_EV_A/np.array([1215.67,6564.6,1.85])
        p=[1e39,2e40,3e41]
        for n in (16,64,4096):
            b,lost=bin_lines(e,p,np.geomspace(1,1e4,n+1))
            self.assertAlmostEqual((b.sum()+lost)/sum(p),1.)
