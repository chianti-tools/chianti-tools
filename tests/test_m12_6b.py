"""New prescribed-opacity RT1D tests; no prior cooling replay."""
import unittest
import numpy as np
from chianti_tools.rt.radial_transport import SphericalShellGrid, transport_photons


class TestRadialPhotonTransport(unittest.TestCase):
    def test_geometry(self):
        g=SphericalShellGrid([0,1,2,4])
        np.testing.assert_allclose(g.volumes_cm3,4*np.pi/3*np.array([1,7,56]),rtol=2e-15)
        np.testing.assert_array_equal(g.widths_cm,[1,1,2])

    def test_thin_shell_geometry(self):
        lo=1e20; hi=np.nextafter(lo,np.inf)
        g=SphericalShellGrid([lo,hi])
        ref=4*np.pi/3*(np.longdouble(hi)-np.longdouble(lo))*(np.longdouble(hi)**2+np.longdouble(hi)*lo+np.longdouble(lo)**2)
        self.assertLess(abs(g.volumes_cm3[0]/ref-1),1e-14)

    def test_vacuum_and_dilution(self):
        g=SphericalShellGrid([1,2,4]);r=transport_photons(g,np.zeros((2,2)),[3,0])
        np.testing.assert_array_equal(r.face_photon_rate_s,[[3,0]]*3)
        np.testing.assert_array_equal(r.absorbed_photon_rate_s,0)
        np.testing.assert_allclose(r.face_photon_flux_cm2_s()[:,0],3/(4*np.pi*g.faces_cm**2))
        np.testing.assert_array_equal(r.group_relative_closure,0)

    def test_constant(self):
        g=SphericalShellGrid([1,1.1,2,4]);r=transport_photons(g,np.full((3,2),.25),[3,7])
        expected=np.exp(-.25*(g.faces_cm-1))[:,None]*[3,7]
        np.testing.assert_allclose(r.face_photon_rate_s,expected,rtol=1e-14)
        np.testing.assert_allclose(r.absorbed_photon_rate_s,expected[:-1]-expected[1:],rtol=1e-14)

    def test_layered_and_empty_group(self):
        g=SphericalShellGrid([1,2,4,7])
        r=transport_photons(g,[[.1,0,1],[0,3,2],[.4,1,0]],[4,0,3])
        np.testing.assert_allclose(r.escaped_photon_rate_s,[4*np.exp(-1.3),0,3*np.exp(-5)],rtol=1e-14)
        np.testing.assert_array_equal(r.absorbed_photon_rate_s[:,1],0)
        self.assertLess(np.max(abs(r.group_relative_closure)),1e-14)

    def test_thin(self):
        r=transport_photons(SphericalShellGrid([0,1]),[[1e-20]],[1e40])
        self.assertAlmostEqual(r.absorbed_photon_rate_s[0,0]/1e20,1)
        self.assertGreater(r.absorbed_photon_rate_s[0,0],0)

    def test_thick_no_cap(self):
        r=transport_photons(SphericalShellGrid([1,2,3]),[[1000],[10]],[1])
        np.testing.assert_array_equal(r.face_photon_rate_s[:,0],[1,0,0])
        np.testing.assert_array_equal(r.absorbed_photon_rate_s[:,0],[1,0])
        self.assertEqual(r.optical_depth[0,0],1000)

    def test_large_luminosity_thick_transmission(self):
        r=transport_photons(SphericalShellGrid([1,2]),[[800]],[1e300])
        expected=float(np.exp(np.longdouble(-800)+np.log(np.longdouble(1e300))))
        self.assertGreater(r.escaped_photon_rate_s[0],0)
        self.assertLess(abs(r.escaped_photon_rate_s[0]/expected-1),1e-12)

    def test_volume_rate(self):
        g=SphericalShellGrid([0,1,2]);r=transport_photons(g,[[1],[2]],[3])
        np.testing.assert_allclose(r.absorbed_photon_rate_cm3_s*g.volumes_cm3[:,None],r.absorbed_photon_rate_s)

    def test_origin_flux_rejected(self):
        r=transport_photons(SphericalShellGrid([0,1]),[[1]],[1])
        with self.assertRaises(ValueError):r.face_photon_flux_cm2_s()

    def test_invalid_geometry(self):
        for faces in ([1],[1,1],[2,1],[-1,1],[0,np.nan],[0,np.inf],[0,1e200],[0,1e-200]):
            with self.subTest(faces=faces),self.assertRaises(ValueError):SphericalShellGrid(faces)

    def test_invalid_transport(self):
        g=SphericalShellGrid([1,2])
        for k,q in (([1],[1]),([[1,2]],[1]),([[-1]],[1]),([[1]],[-1]),([[np.nan]],[1]),([[1]],[np.inf]),([[1]],[])):
            with self.subTest(k=k,q=q),self.assertRaises(ValueError):transport_photons(g,k,q)

    def test_unrepresentable_tau(self):
        with self.assertRaises(ValueError):transport_photons(SphericalShellGrid([0,1e20]),[[1e300]],[1])
        with self.assertRaises(ValueError):transport_photons(SphericalShellGrid([0,1e-90]),[[1e-300]],[1])

    def test_many_shells_conservation(self):
        g=SphericalShellGrid(np.geomspace(1,100,2049))
        x=np.geomspace(1e-7,1e3,30)
        tau=np.linspace(.5,1.5,g.nshells)[:,None]*x[None,:]/g.nshells
        q=np.geomspace(1e10,1e52,30)
        r=transport_photons(g,tau/g.widths_cm[:,None],q)
        self.assertLess(np.max(abs(r.group_relative_closure)),1e-12)
        expected=np.exp(-np.sum(tau.astype(np.longdouble),axis=0))*q
        np.testing.assert_allclose(r.escaped_photon_rate_s,expected.astype(float),rtol=1e-12,atol=1e-290)

    def test_copy_and_readonly(self):
        a=np.array([1.,2.]);g=SphericalShellGrid(a);a[0]=0
        r=transport_photons(g,[[1]],[2])
        self.assertEqual(g.faces_cm[0],1)
        for x in (g.faces_cm,g.widths_cm,g.volumes_cm3,r.face_photon_rate_s,r.absorbed_photon_rate_s,r.optical_depth):
            self.assertFalse(x.flags.writeable)


if __name__=="__main__":unittest.main()
