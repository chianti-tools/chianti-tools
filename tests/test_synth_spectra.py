"""Velocity synthesis analytical tests."""
import math
import numpy as np
import unittest
from chianti_tools import synth
from test_synth_projection import fixture
from chianti_tools.synth.readers._common import PC, KB

class SpectraTests(unittest.TestCase):
    def test_cartesian_histograms(self):
        order=np.random.default_rng(3).permutation(24)
        line=fixture(order=order)
        z,y,x=np.indices((2,3,4))
        vel=tuple((a.ravel()[order]-1)*1e5 for a in (x,y,z))
        line.plasma.cells.velocity_cm_s=vel
        for k,axis in enumerate("xyz"):
            q=synth.ppv(line,[-2,-.5,.5,1.5,2.5],axis=axis)
            power=np.arange(1,25).reshape(2,3,4)*30
            ref=np.stack([np.where((x,y,z)[k]-1==i,power,0).sum(axis=2-k) for i in (-1,0,1,2)])
            np.testing.assert_array_equal(q.luminosity_cube,ref)
            np.testing.assert_array_equal(q.luminosity_map,synth.project(line,axis=axis).luminosity_map)
            np.testing.assert_array_equal(q.profile().luminosity,ref.sum(axis=(1,2)))

    def test_bin_edges_sign_and_losses(self):
        line=fixture([1,2,3,4],shape=(1,1,4))
        line.plasma.cells.velocity_cm_s[2][:]=[-2e5,-1e5,0,1e5]
        q=synth.ppv(line,[-1,0,1])
        np.testing.assert_array_equal(q.profile().luminosity,[60,210])
        assert q.lost_luminosity==30
        q=synth.ppv(line,[-1,0,1],los_sign=-1)
        np.testing.assert_array_equal(q.profile().luminosity,[120,150])
        assert q.lost_luminosity==30

    def test_slit_partial_overlap_both_axes(self):
        q=synth.ppv(fixture(),[-1,1])
        data=q.luminosity_cube
        for along in ('x','y'):
            p=q.pv(along=along)
            np.testing.assert_allclose(p.luminosity,data.sum(axis=1 if along=='x' else 2))
        # Along x, cover half first y pixel and all second.
        p=q.pv(along='x',slit_center_pc=22.25/PC,slit_width_pc=4.5/PC)
        np.testing.assert_allclose(p.luminosity,data[:,0,:]*.5+data[:,1,:])
        assert q.pv(slit_center_pc=100/PC,slit_width_pc=1/PC).total_luminosity==0

    def test_gaussian_integral(self):
        try: import scipy
        except ImportError: self.skipTest("SciPy unavailable")
        line=fixture([2],shape=(1,1,1))
        edges=np.array([-4.,-1.,0.,2.,4.])
        q=synth.ppv(line,edges,instrumental_fwhm_kms=np.sqrt(8*np.log(2)))
        ref=60*np.diff([.5*(1+math.erf(v/np.sqrt(2))) for v in edges])
        np.testing.assert_allclose(q.profile().luminosity,ref,rtol=1e-13)
        assert q.lost_luminosity>0

    def test_thermal_and_instrument_combined(self):
        try: import scipy
        except ImportError: self.skipTest("SciPy unavailable")
        line=fixture([1],shape=(1,1,1))
        sigma=np.sqrt(KB*1e4/(15.999*1.66053906660e-24))/1e5
        width=np.hypot(sigma,2.)
        q=synth.ppv(line,[-10*width,-width,width,10*width],thermal=True,
                    instrumental_fwhm_kms=2*np.sqrt(8*np.log(2)))
        np.testing.assert_allclose(q.profile().luminosity[1],30*math.erf(1/np.sqrt(2)))
        np.testing.assert_allclose(q.total_luminosity,30,rtol=1e-14)

    def test_units_nonuniform_bins(self):
        q=synth.ppv(fixture(),[-2,-1,2])
        np.testing.assert_allclose(q.surface_brightness.sum(axis=0),synth.project(fixture()).surface_brightness)
        np.testing.assert_allclose(q.surface_brightness_density*np.diff(q.velocity_edges_kms)[:,None,None],q.surface_brightness)
        np.testing.assert_allclose(q.profile().luminosity_density*np.diff(q.velocity_edges_kms),q.profile().luminosity)

    def test_invalid_inputs(self):
        line=fixture()
        for edges in ([],[1,1],[2,1],[0,np.nan]):
            with self.assertRaises(ValueError): synth.ppv(line,edges)
        for kwargs in (dict(axis='q'),dict(los_sign=0),dict(instrumental_fwhm_kms=-1),dict(max_cube_bytes=1)):
            with self.assertRaises(ValueError): synth.ppv(line,[-1,1],**kwargs)
        q=synth.ppv(line,[-1,1])
        for kwargs in (dict(along='z'),dict(slit_width_pc=1),dict(slit_center_pc=0,slit_width_pc=0)):
            with self.assertRaises(ValueError): q.pv(**kwargs)
        line.plasma.cells.velocity_cm_s[2][0]=np.nan
        with self.assertRaises(ValueError): synth.ppv(line,[-1,1])

    def test_zero_emission_and_invalid_geometry(self):
        q=synth.ppv(fixture([0],shape=(1,1,1)),[-1,1],thermal=True)
        assert q.total_luminosity==q.lost_luminosity==0
        order=np.arange(24); order[-1]=order[-2]
        with self.assertRaises(ValueError): synth.ppv(fixture(order=order),[-1,1])
