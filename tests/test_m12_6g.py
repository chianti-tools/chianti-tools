"""M12.6g focused new ABI regression only."""
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from chianti_tools.rt.radial_transport import SphericalShellGrid,transport_photons
from chianti_tools.rt.radial_native import transport_moments_native as march,native_radial_status
from chianti_tools.rt import radial_native as rn

@unittest.skipUnless(native_radial_status()["available"],"build native radial ABI")
class TestNativeRadial(unittest.TestCase):
    def setUp(self):self.g=SphericalShellGrid([0,1,2,4]);self.k=np.array([[0.,1.,1e-14],[2.,0.,1.],[4.,1.,0.]])
    def test_vacuum(self):
        x=march(self.g,np.zeros((3,2)),[3.,0.],[4.,0.])
        np.testing.assert_array_equal(x.photon.face,[[3,0]]*4)
        np.testing.assert_array_equal(x.energy.absorbed,0)
        np.testing.assert_array_equal(x.photon.closure,0)
    def test_parity(self):
        x=march(self.g,self.k,[2.,5.,8.],[7.,4.,2.])
        for s,q in [(x.photon,[2,5,8]),(x.energy,[7,4,2])]:
            r=transport_photons(self.g,self.k,q)
            np.testing.assert_allclose(s.face,r.face_photon_rate_s,rtol=1e-13,atol=0)
            np.testing.assert_allclose(s.absorbed,r.absorbed_photon_rate_s,rtol=1e-13,atol=0)
            np.testing.assert_allclose(s.closure,0,atol=1e-14)
        np.testing.assert_array_equal(x.optical_depth,transport_photons(self.g,self.k,[2,5,8]).optical_depth)
    def test_geometry(self):
        x=march(self.g,self.k,[1,2,3]);np.testing.assert_array_equal(x.widths_cm,self.g.widths_cm);np.testing.assert_allclose(x.volumes_cm3,self.g.volumes_cm3,rtol=1e-15)
    def test_mean_flux(self):
        x=march(self.g,self.k,[2,5,8])
        t=x.optical_depth;p=np.divide(-np.expm1(-t),t,out=np.ones_like(t),where=t>0)
        np.testing.assert_allclose(x.photon.mean_flux,x.photon.face[:-1]*p*(self.g.widths_cm/self.g.volumes_cm3)[:,None],rtol=1e-14)
    def test_thick_scaled(self):
        x=march(SphericalShellGrid([1,2]),[[750]],[1e300])
        self.assertGreater(x.photon.escaped[0],0);self.assertAlmostEqual(x.photon.escaped[0]/np.exp(np.log(1e300)-750),1.,places=12)
    def test_reduced(self):
        x=march(self.g,self.k,[2,5,8],[4,5,9]);y=march(self.g,self.k,[2,5,8],[4,5,9],full=False)
        for a,b in [(x.photon,y.photon),(x.energy,y.energy)]:
            for k in ("escaped","absorbed_fraction","closure"):np.testing.assert_array_equal(getattr(a,k),getattr(b,k))
        self.assertIsNone(y.optical_depth);self.assertIsNone(y.photon.face);self.assertEqual(y.output_bytes,144)
    def test_single_moment(self):self.assertIsNone(march(self.g,self.k,[2,5,8]).energy)
    def test_readonly(self):
        x=march(self.g,self.k,[2,5,8]);self.assertFalse(x.photon.face.flags.writeable);self.assertFalse(x.optical_depth.flags.writeable)
    def test_reference_type(self):
        x=march(self.g,self.k,[2,5,8]);self.assertIs(x.photons().face_photon_rate_s,x.photon.face)
        with self.assertRaises(ValueError):march(self.g,self.k,[2,5,8],full=False).photons()
    def test_bad_dimensions(self):
        with self.assertRaises(ValueError):march(self.g,self.k,[2,5])
    def test_energy_sizes(self):
        with self.assertRaises(ValueError):march(self.g,self.k,[2,5,8],[1,2])
    def test_negative(self):
        with self.assertRaises(ValueError):march(self.g,-self.k,[2,5,8])
        with self.assertRaises(ValueError):march(self.g,self.k,[2,-5,8])
    def test_nonfinite(self):
        with self.assertRaises(ValueError):march(self.g,self.k,[np.inf,2,3])
    def test_cap(self):
        with self.assertRaises(ValueError):march(self.g,self.k,[2,5,8],max_output_bytes=1)
        self.assertEqual(march(self.g,self.k,[2,5,8],full=False,max_output_bytes=72).output_bytes,72)
    def test_threads(self):
        for t in (0,1025,True,1.5):
            with self.assertRaises(ValueError):march(self.g,self.k,[2,5,8],threads=t)
    def test_bitwise(self):
        if not native_radial_status()["openmp"]:self.skipTest("serial")
        x=march(self.g,self.k,[2,5,8],[4,5,9],threads=1)
        y=march(self.g,self.k,[2,5,8],[4,5,9],threads=4)
        for a,b in [(x.photon,y.photon),(x.energy,y.energy)]:
            for k in vars(a):np.testing.assert_array_equal(getattr(a,k),getattr(b,k))
    def test_concurrent(self):
        with ThreadPoolExecutor(4) as pool:res=list(pool.map(lambda i:march(self.g,self.k,[2,5,8],full=False).photon.escaped,range(8)))
        for a in res[1:]:np.testing.assert_array_equal(a,res[0])
    def test_tau_overflow(self):
        with self.assertRaises(ValueError):march(SphericalShellGrid([1,3]),[[1e308]],[1.])
    def test_tau_underflow(self):
        with self.assertRaises(ValueError):march(SphericalShellGrid([0,1e-10]),[[np.nextafter(0.,1.)]],[1.])
    def test_bad_native_length_and_alias(self):
        lib=rn._lib(None);r=np.array([1.,2.]);k=np.array([1.]);q=np.array([2.]);out=np.array([123.]);a=np.array([0.]);c=np.array([0.])
        m=rn._Moment(escaped=rn._buf(out),absorbed_fraction=rn._buf(a),closure=rn._buf(c))
        o=rn._Output(photon=m)
        for bad in [rn._Buffer(rn._buf(k).data,0),rn._Buffer(rn._buf(k).data,2)]:
            self.assertEqual(lib.ct_rt_radial_march(1,1,rn._buf(r),bad,rn._buf(q),rn._Buffer(),rn.ct.byref(o),1),1)
            self.assertEqual(out[0],123)
        o.photon.closure=rn._buf(out)
        self.assertEqual(lib.ct_rt_radial_march(1,1,rn._buf(r),rn._buf(k),rn._buf(q),rn._Buffer(),rn.ct.byref(o),1),1)
        self.assertEqual(out[0],123)
if __name__=="__main__":unittest.main()
