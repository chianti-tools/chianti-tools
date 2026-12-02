"""FITS output units, WCS, and numerical round trips."""
import unittest,tempfile
from pathlib import Path
import numpy as np
from chianti_tools import synth
from test_synth_instrument import fixture
from test_synth_projection import fixture as line_fixture
try:
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy import units as u
except ImportError:
    fits=None

@unittest.skipIf(fits is None,"Astropy unavailable")
class OutputTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.path=Path(self.tmp.name)/"test.fits"

    def check_spectral(self,kind,q):
        synth.write_fits(q,self.path,spectral_axis=kind,overwrite=True)
        with fits.open(self.path,checksum=True) as f:
            f.verify("exception")
            a=f["AXES"].data
            w=WCS(f["SCI"].header,fobj=f)
            pixels=np.column_stack((np.zeros(len(a)),np.zeros(len(a)),np.arange(len(a))))
            world=w.all_pix2world(pixels,0)
            unit=u.Unit(f["AXES"].columns["CENTER"].unit)
            expected=(a["CENTER"]*unit).to_value(u.Unit(w.wcs.cunit[2]))
            np.testing.assert_allclose(world[:,2],expected,rtol=1e-12,atol=1e-12)
            np.testing.assert_allclose(w.all_world2pix(world,0),pixels,atol=1e-6)
            expected=q.luminosity_cube[::-1] if kind=="energy" else q.luminosity_cube
            np.testing.assert_array_equal(f["LUMINOSITY"].data,expected)
            np.testing.assert_allclose(f["SPECTRUM"].data["LUMINOSITY"],expected.sum(axis=(1,2)))
            np.testing.assert_allclose(f["MOMENT0"].data,q.luminosity_map)
            self.assertTrue(all(h.verify_checksum()==1 for h in f))
            if kind=="energy":self.assertEqual(f["SCI"].header["CTYPE3"],"ENER-TAB")

    def test_velocity_wcs(self):self.check_spectral("velocity",fixture())
    def test_wave_wcs(self):self.check_spectral("wavelength",fixture())
    def test_energy_wcs(self):self.check_spectral("energy",fixture())

    def test_nonuniform_velocity(self):
        q=fixture();q.velocity_edges_kms=np.array([-3.,-1.,0.,2.])
        self.check_spectral("velocity",q)
        with fits.open(self.path) as f:self.assertEqual(f["SCI"].header["CTYPE3"],"VOPT-TAB")

    def test_flux_density(self):
        q=fixture()
        for k in ("velocity","wavelength","energy"):
            synth.write_fits(q,self.path,spectral_axis=k,quantity="flux_density",distance_pc=100,overwrite=True)
            with fits.open(self.path) as f:
                u.Unit(f["SCI"].header["BUNIT"],format="fits")
                a=f["AXES"].data; widths=a["UPPER"]-a["LOWER"]
                L=(f["SCI"].data*widths[:,None,None]).sum()*4*np.pi*(100*3.0856775814913673e18)**2
                np.testing.assert_allclose(L,q.total_luminosity,rtol=1e-12)

    def test_celestial_wcs(self):
        q=fixture(); synth.write_fits(q,self.path,distance_pc=1000,sky_center_deg=(180,30),sky_pa_deg=27)
        with fits.open(self.path) as f:
            w=WCS(f["SCI"].header,fobj=f); xy=w.wcs.crpix[:2]-1
            np.testing.assert_allclose(w.all_pix2world([[*xy,0]],0)[0][:2],[180,30],atol=1e-10)
            p=np.array([[0,0,0],[1,1,2]])
            np.testing.assert_allclose(w.all_world2pix(w.all_pix2world(p,0),0),p,atol=1e-7)

    def test_energy_rebin(self):
        q=fixture();e=12.398419843320026/(q.wavelength*(1+q.velocity_edges_kms/299792.458))
        synth.write_fits(q,self.path,spectral_axis="energy",spectral_edges=e[[3,1,0]],quantity="luminosity_density")
        with fits.open(self.path) as f:
            np.testing.assert_allclose(f["LUMINOSITY"].data,np.stack([q.luminosity_cube[1:].sum(0),q.luminosity_cube[0]]),rtol=1e-8)
            np.testing.assert_allclose(f["LUMINOSITY"].data.sum(),q.total_luminosity,rtol=1e-8)

    def test_detector(self):
        q=fixture();o=synth.observe(q,distance_pc=10)
        d=synth.detector_counts(o,exposure_s=2,collecting_area_cm2=3,background_e=10,read_noise_e=2,sample=True,seed=10)
        synth.write_fits(o,self.path,spectral_axis="energy",detector=d)
        with fits.open(self.path) as f:
            np.testing.assert_array_equal(f["COUNTS"].data,d.electrons[::-1])
            np.testing.assert_array_equal(f["VAR"].data,(d.expected_source+d.expected_background+4)[::-1])
            self.assertEqual(f["SCI"].header["DISTPC"],10)

    def test_map_channel_and_emissivity(self):
        line=line_fixture(order=np.random.default_rng(42).permutation(24))
        synth.write_fits(line,self.path)
        with fits.open(self.path) as f:np.testing.assert_array_equal(f["SCI"].data,np.arange(1,25).reshape(2,3,4))
        m=synth.project(line)
        synth.write_fits(m,self.path,overwrite=True)
        with fits.open(self.path) as f:np.testing.assert_array_equal(f["SCI"].data,m.luminosity_map)
        q=synth.ppv(line,[-1,1]);synth.write_channel_fits(q,self.path,-1,1,overwrite=True)
        with fits.open(self.path) as f:np.testing.assert_array_equal(f["SCI"].data,q.luminosity_map)

    def test_pv_profile(self):
        q=fixture(); pv=q.pv()
        synth.write_fits(pv,self.path,spectral_axis="energy")
        with fits.open(self.path) as f:
            np.testing.assert_array_equal(f["SCI"].data,pv.luminosity[::-1])
            w=WCS(f["SCI"].header,fobj=f);a=f["AXES"].data
            np.testing.assert_allclose(w.all_pix2world([[0,0]],0)[0,1],a["CENTER"][0])
        synth.write_fits(q.profile(),self.path,overwrite=True)
        with fits.open(self.path) as f:np.testing.assert_array_equal(f["SPECTRUM"].data["LUMINOSITY"],q.profile().luminosity)

    def test_validation(self):
        q=fixture()
        for kw in (dict(quantity="flux"),dict(sky_center_deg=(0,0)),dict(spectral_axis="bad"),dict(spectral_edges=[-300000,0])):
            with self.assertRaises(ValueError):synth.write_fits(q,self.path,**kw)
        synth.write_fits(q,self.path)
        with self.assertRaises(OSError):synth.write_fits(q,self.path)

    def _kinematic_fixture(self,mode):
        z,y,x=np.indices((3,3,3));x=x-1;y=y-1;z=z-1
        if mode=="shell":
            eps=(x*x+y*y+z*z==1); vz=10*z
        elif mode=="bipolar":
            eps=(x*x+y*y==0)&(z!=0);vz=20*z
        else:
            eps=np.ones_like(x);vz=10*x
        line=line_fixture(eps,shape=(3,3,3))
        line.plasma.cells.velocity_cm_s[2][:]=vz.ravel()*1e5
        return synth.ppv(line,[-25,-15,-5,5,15,25],axis="z")

    def test_expanding_shell(self):
        q=self._kinematic_fixture("shell")
        synth.write_fits(q,self.path)
        with fits.open(self.path) as f:
            np.testing.assert_array_equal(f["SCI"].data[:,1,1],[0,30,0,30,0])
            np.testing.assert_array_equal(f["SPECTRUM"].data["LUMINOSITY"],[0,30,120,30,0])

    def test_bipolar(self):
        q=self._kinematic_fixture("bipolar")
        synth.write_fits(q,self.path,spectral_axis="energy")
        with fits.open(self.path) as f:
            np.testing.assert_array_equal(f["SPECTRUM"].data["LUMINOSITY"],[30,0,0,0,30])
            self.assertAlmostEqual(f["MOMENT2"].data[1,1],20)

    def test_rotation(self):
        q=self._kinematic_fixture("rotation")
        synth.write_fits(q,self.path)
        with fits.open(self.path) as f:
            np.testing.assert_array_equal(f["MOMENT1"].data,np.tile([-10,0,10],(3,1)))
