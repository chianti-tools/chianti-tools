"""Analytical qualification of viewing and IFU diagnostics."""
import unittest
import numpy as np
from chianti_tools import synth
from test_synth_projection import fixture
from chianti_tools.synth.readers._common import PC

class GeometryTests(unittest.TestCase):
    def test_view_basis(self):
        for i,a,r in [(0,0,0),(45,30,17),(180,75,20),(90,0,0)]:
            b=synth.ViewingGeometry(i,a,r).basis
            np.testing.assert_allclose(b@b.T,np.eye(3),atol=1e-14)
            np.testing.assert_allclose(np.cross(b[0],b[1]),b[2],atol=1e-14)
        np.testing.assert_array_equal(synth.ViewingGeometry().basis,np.eye(3))

    def test_zero_angles_parity(self):
        line=fixture(order=np.random.default_rng(4).permutation(24))
        line.plasma.cells.velocity_cm_s[2][:]=np.arange(24)*1e5
        q=synth.ppv(line,[-1,6,12,18,25])
        g=synth.view_ppv(line,q.velocity_edges_kms,sky_edges_pc=(q.horizontal_edges_pc,q.vertical_edges_pc))
        np.testing.assert_array_equal(g.luminosity_cube,q.luminosity_cube)

    def test_oblique_velocity_and_conservation(self):
        line=fixture()
        line.plasma.cells.velocity_cm_s[0][:]=3e5
        line.plasma.cells.velocity_cm_s[1][:]=4e5
        line.plasma.cells.velocity_cm_s[2][:]=5e5
        g=synth.ViewingGeometry(90,0,0)
        q=synth.view_ppv(line,[-10,0,2,4,10],viewing=g)
        np.testing.assert_allclose(q.profile().luminosity,[0,0,synth.luminosity(line),0])
        q=synth.view_ppv(line,[-10,0,10],viewing=synth.ViewingGeometry(48,23,17),los_sign=-1)
        np.testing.assert_allclose(q.profile().luminosity,[synth.luminosity(line),0])
        self.assertAlmostEqual(q.total_luminosity,synth.luminosity(line))

    def test_spatial_and_spectral_crop(self):
        line=fixture([1,2,3,4],shape=(1,1,4))
        line.plasma.cells.velocity_cm_s[2][:]=[0,2e5,0,0]
        q=synth.view_ppv(line,[-1,1],sky_edges_pc=(np.array([9,11,13])/PC,np.array([18.5,21.5])/PC))
        self.assertAlmostEqual(q.sky_luminosity,90)
        self.assertAlmostEqual(q.spatial_lost_luminosity,210)
        self.assertAlmostEqual(q.spectral_lost_luminosity,60)

    def test_channel_moments(self):
        line=fixture([1,3],shape=(2,1,1))
        line.plasma.cells.velocity_cm_s[2][:]=[-1e5,1e5]
        q=synth.ppv(line,[-2,0,2])
        m=synth.moment_maps(q)
        np.testing.assert_allclose(m.moment0,120)
        np.testing.assert_allclose(m.moment1,.5)
        np.testing.assert_allclose(m.moment2,np.sqrt(.75))
        np.testing.assert_allclose(synth.channel_map(q,-1,1).luminosity_map,60)
        self.assertTrue(np.isnan(synth.moment_maps(q,min_luminosity=121).moment1).all())

    def test_slit_axis_aligned_parity(self):
        q=synth.ppv(fixture(),[-1,1])
        a=synth.slit_pv(q,q.horizontal_edges_pc,pa_deg=90,width_pc=3/PC,center_pc=(0,23/PC))
        b=q.pv(along='x',slit_center_pc=23/PC,slit_width_pc=3/PC)
        np.testing.assert_allclose(a.luminosity,b.luminosity,rtol=1e-14)
        p=synth.slit_pv(q,q.vertical_edges_pc,pa_deg=0,width_pc=2/PC,center_pc=(12/PC,0))
        np.testing.assert_allclose(p.luminosity,q.pv(along='y',slit_center_pc=12/PC,slit_width_pc=2/PC).luminosity)

    def test_rotated_slit_exact_half_and_full(self):
        q=synth.ppv(fixture([2],shape=(1,1,1)),[-1,1])
        # Slit coordinate starts at pixel center; any diagonal bisects the rectangle.
        p=synth.slit_pv(q,np.array([-10,0,10])/PC,pa_deg=45,center_pc=(10/PC,20/PC),width_pc=20/PC)
        np.testing.assert_allclose(p.luminosity,[[30,30]],rtol=1e-14)
        self.assertAlmostEqual(p.total_luminosity,q.total_luminosity)
        p=synth.slit_pv(q,np.array([-10,0])/PC,pa_deg=45,center_pc=(10/PC,20/PC),width_pc=20/PC)
        self.assertAlmostEqual(p.total_luminosity,30)

    def test_broadening_parity(self):
        try: import scipy
        except ImportError: self.skipTest("SciPy unavailable")
        line=fixture()
        q=synth.ppv(line,[-100,-1,1,100],thermal=True,instrumental_fwhm_kms=20)
        g=synth.view_ppv(line,q.velocity_edges_kms,thermal=True,instrumental_fwhm_kms=20,
                         sky_edges_pc=(q.horizontal_edges_pc,q.vertical_edges_pc))
        np.testing.assert_allclose(g.luminosity_cube,q.luminosity_cube,rtol=1e-14)

    def test_oblique_gaussian_integral(self):
        try: import scipy
        except ImportError: self.skipTest("SciPy unavailable")
        import math
        line=fixture([2],shape=(1,1,1))
        line.plasma.cells.velocity_cm_s[0][:]=3e5
        line.plasma.cells.velocity_cm_s[2][:]=4e5
        # LOS at inclination 90, azimuth 0 points along +x.
        q=synth.view_ppv(line,[1,3,5],viewing=synth.ViewingGeometry(90,0),
                         instrumental_fwhm_kms=np.sqrt(8*np.log(2)))
        expected=30*math.erf(2/np.sqrt(2))
        np.testing.assert_allclose(q.profile().luminosity,[expected,expected],rtol=1e-14)
        self.assertGreater(q.spectral_lost_luminosity,0)

    def test_invalid_inputs(self):
        q=synth.ppv(fixture(),[-1,1])
        for kwargs in (dict(pixel_size_pc=0),dict(max_cube_bytes=1),dict(sky_edges_pc=([0,1,3],[0,1]))):
            with self.assertRaises(ValueError): synth.view_ppv(fixture(),[-1,1],**kwargs)
        with self.assertRaises(ValueError): synth.ViewingGeometry(181)
        with self.assertRaises(ValueError): synth.slit_pv(q,[-1,1],width_pc=0)
        with self.assertRaises(ValueError): synth.channel_map(q,1,0)
