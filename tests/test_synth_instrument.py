"""Instrument response and ideal detector analytical tests."""
import unittest
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.spectra import PPVCube
from chianti_tools.synth.readers._common import PC
from chianti_tools.synth.instrument import _matrix

def fixture(a=None):
    if a is None: a=np.arange(1,25,dtype=float).reshape(3,2,4)
    h=np.arange(a.shape[2]+1)*PC; v=np.arange(a.shape[1]+1)*PC
    e=np.arange(a.shape[0]+1,dtype=float)
    return PPVCube('o_3',5008.24,'z','x','y',h,v,e,PC**2,a,float(a.sum()),1,True,0.)

class InstrumentTests(unittest.TestCase):
    def test_identity(self):
        q=fixture(); o=synth.observe(q)
        np.testing.assert_array_equal(o.cube.luminosity_cube,q.luminosity_cube)
        self.assertFalse(np.shares_memory(o.cube.luminosity_cube,q.luminosity_cube))
        self.assertEqual(o.spatial_lost_luminosity,0)
        self.assertEqual(o.spectral_lost_luminosity,0)

    def test_exact_rebin(self):
        q=fixture()
        o=synth.observe(q,sky_edges_pc=([0,2,4],[0,2]),velocity_edges_kms=[0,1,3])
        ref=q.luminosity_cube.reshape(3,2,2,2).sum(axis=(1,3))
        np.testing.assert_allclose(o.cube.luminosity_cube[:,0,:],np.stack([ref[0],ref[1:].sum(0)]))
        self.assertAlmostEqual(o.cube.total_luminosity,q.total_luminosity)

    def test_fractional_crop_losses(self):
        q=fixture(np.ones((2,2,2)))
        o=synth.observe(q,sky_edges_pc=([.5,1.5],[0,2]),velocity_edges_kms=[.5,1.5])
        self.assertAlmostEqual(o.cube.total_luminosity,2)
        self.assertAlmostEqual(o.spatial_lost_luminosity,4)
        self.assertAlmostEqual(o.spectral_lost_luminosity,2)

    def test_gaussian_transfer_vs_quadrature(self):
        from scipy.integrate import quad
        from scipy.special import ndtr
        x=np.array([-2.,-.8,0,1.3,3])
        y=np.array([-4.,-.1,.7,2.,5.])
        for sig in (.01,.4,3.):
            m=_matrix(x,y,sig)
            expected=np.array([[quad(lambda t: ndtr((d-t)/sig)-ndtr((c-t)/sig),a,b,epsabs=1e-13,epsrel=1e-13)[0]/(b-a)
                      for a,b in zip(x[:-1],x[1:])] for c,d in zip(y[:-1],y[1:])])
            np.testing.assert_allclose(m,expected,atol=3e-13,rtol=3e-12)

    def test_psf_lsf_joint_impulse(self):
        q=fixture(np.ones((1,1,1)))
        dst=np.linspace(-6,7,14)
        fwhm=np.sqrt(8*np.log(2))
        o=synth.observe(q,psf_fwhm_pc=fwhm,lsf_fwhm_kms=fwhm,
                        sky_edges_pc=(dst,dst),velocity_edges_kms=dst)
        # separable identical transfer in all dimensions
        m=_matrix(np.array([0,1]),dst,1)[:,0]
        np.testing.assert_allclose(o.cube.luminosity_cube,np.einsum('i,j,k->ijk',m,m,m),rtol=1e-12)
        self.assertTrue(abs(o.cube.total_luminosity-1)<1e-8)

    def test_crop_gaussian_flux(self):
        q=fixture(np.ones((1,1,1)))
        o=synth.observe(q,psf_fwhm_pc=1,lsf_fwhm_kms=1)
        self.assertGreater(o.spatial_lost_luminosity,0)
        self.assertGreater(o.spectral_lost_luminosity,0)
        self.assertAlmostEqual(o.cube.total_luminosity+o.spatial_lost_luminosity+o.spectral_lost_luminosity,1)

    def test_angular_and_flux(self):
        q=fixture()
        d=206264.80624709636
        o=synth.observe(q,distance_pc=d,pixel_scale_arcsec=2,psf_fwhm_arcsec=0)
        np.testing.assert_allclose(np.diff(o.horizontal_edges_arcsec),2)
        self.assertAlmostEqual(o.flux_cube.sum()*4*np.pi*(d*PC)**2,q.total_luminosity)

    def test_R_and_double_broadening(self):
        q=fixture(); o=synth.observe(q,resolving_power=10000)
        self.assertAlmostEqual(o.lsf_fwhm_kms,29.9792458)
        with self.assertRaises(ValueError): synth.observe(o.cube,lsf_fwhm_kms=1)
        x=synth.observe(o.cube,lsf_fwhm_kms=1,allow_additional_lsf=True)
        self.assertAlmostEqual(x.source_instrumental_fwhm_kms,o.lsf_fwhm_kms)

    def test_detector_expectation(self):
        q=fixture(); o=synth.observe(q,distance_pc=1)
        c=synth.detector_counts(o,exposure_s=100,collecting_area_cm2=1000,throughput=.5,background_e=2)
        ref=o.flux_cube*100*1000*.5*5008.24e-8/(6.62607015e-27*2.99792458e10)
        np.testing.assert_allclose(c.expected_source,ref)
        np.testing.assert_array_equal(c.expected_background,np.full(q.luminosity_cube.shape,2))
        self.assertIsNone(c.electrons)

    def test_seeded_noise(self):
        o=synth.observe(fixture(),distance_pc=1)
        kwargs=dict(exposure_s=1,collecting_area_cm2=1,background_e=10,read_noise_e=2,sample=True,seed=43)
        a=synth.detector_counts(o,**kwargs); b=synth.detector_counts(o,**kwargs)
        np.testing.assert_array_equal(a.electrons,b.electrons)
        rng=np.random.default_rng(43)
        ref=rng.poisson(a.expected_source+a.expected_background).astype(float)+rng.normal(0,2,a.expected_source.shape)
        np.testing.assert_array_equal(a.electrons,ref)

    def test_invalid(self):
        q=fixture()
        for kw in (dict(distance_pc=0),dict(psf_fwhm_arcsec=1),dict(pixel_scale_arcsec=1),
                   dict(psf_fwhm_pc=-1),dict(lsf_fwhm_kms=1,resolving_power=1),
                   dict(max_cube_bytes=1),dict(sky_edges_pc=([0,1,3],[0,1]))):
            with self.assertRaises(ValueError): synth.observe(q,**kw)
        o=synth.observe(q,distance_pc=1)
        with self.assertRaises(ValueError): synth.detector_counts(o,exposure_s=1,collecting_area_cm2=1,throughput=1.1)
        with self.assertRaises(ValueError): synth.detector_counts(o,exposure_s=1,collecting_area_cm2=1,background_e=-1)
