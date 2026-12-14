"""Focused convergence diagnostics (no predecessor scientific replay)."""
import unittest
import numpy as np
from chianti_tools.rt.radial_convergence import (
    diagnostic_grid, group_bands, aggregate_shells, scaled_error, select_grid,
    BAND_EDGES_EV, ENERGY_TARGET, RADIAL_TARGET)

class TestConvergence(unittest.TestCase):
    def test_band_edges(self):
        g=diagnostic_grid(30)
        self.assertTrue(set(BAND_EDGES_EV)<=set(g.edges_eV))
        self.assertGreater(len(g.edges_eV)-1,30)
    def test_band_conserves(self):
        g=diagnostic_grid(30);a=np.arange(2*(len(g.edges_eV)-1)).reshape(2,-1)
        np.testing.assert_array_equal(group_bands(a,g.edges_eV).sum(axis=1),a.sum(axis=1))
    def test_band_missing(self):
        with self.assertRaises(ValueError):group_bands([1,2],[1,3,5],[1,2,5])
    def test_band_partial(self):
        with self.assertRaises(ValueError):group_bands([1,2],[1,3,5],[1,3])
    def test_band_bad_shape(self):
        with self.assertRaises(ValueError):group_bands([1],[1,3,5],[1,5])
    def test_shell_integrated(self):
        np.testing.assert_array_equal(aggregate_shells([[1,2],[3,4],[5,6],[7,8]],[1,2,3,4,5],[1,3,5]),[[4,6],[12,14]])
    def test_shell_intensive(self):
        np.testing.assert_allclose(aggregate_shells([1,3],[1,2,3],[1,3],volume_average=True),[(7+19*3)/26])
    def test_shell_non_nested(self):
        with self.assertRaises(ValueError):aggregate_shells([1,2],[1,2,3],[1,2.5,3])
    def test_shell_partial(self):
        with self.assertRaises(ValueError):aggregate_shells([1,2],[1,2,3],[1,2])
    def test_zero_reference(self):
        self.assertEqual(scaled_error([0,0],[0,0]),0)
        self.assertEqual(scaled_error([0,1],[0,0]),float('inf'))
    def test_error_channel(self):
        self.assertAlmostEqual(scaled_error([[1.01,100],[1,99]],[[1,100],[1,100]]),.01)
    def test_significance_floor(self):
        self.assertAlmostEqual(scaled_error([[1,1e-9]],[[1,0]]),.1)
    def test_incident_normalization(self):
        self.assertAlmostEqual(scaled_error([[100],[1]],[[100],[0]],scale=[100]),.01)
    def test_error_nonfinite(self):
        with self.assertRaises(ValueError):scaled_error([np.nan],[0])
    @staticmethod
    def rows(errors):
        return [dict(nominal_groups=30*2**i,actual_groups=30*2**i+7,maximum_error=e) for i,e in enumerate(errors)]
    def test_select(self):
        r=select_grid(self.rows([.03,.004,.003,.002]))
        self.assertEqual((r.nominal_groups,r.actual_groups),(60,67))
    def test_two_confirmations(self):
        with self.assertRaises(ValueError):select_grid(self.rows([.03,.004,.003]))
    def test_nonmonotone(self):
        self.assertEqual(select_grid(self.rows([.004,.007,.004,.003,.002])).nominal_groups,120)
    def test_unordered(self):
        with self.assertRaises(ValueError):select_grid(self.rows([0,0,0])[::-1])
    def test_bad_count(self):
        r=self.rows([0,0,0]);r[0]['actual_groups']=29
        with self.assertRaises(ValueError):select_grid(r)
    def test_radial_target(self):
        self.assertEqual(select_grid(self.rows([.003,.0009,.0005,.0001]),target=RADIAL_TARGET).nominal_groups,60)
        self.assertEqual(ENERGY_TARGET,.005)

if __name__=='__main__':unittest.main()
