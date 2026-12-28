"""New M12.13.2 checks only; no earlier qualification campaign."""
import os
import sys
import unittest
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose,assert_array_equal
from numpy.polynomial.legendre import leggauss
from chianti_tools.rt import EnergyGrid,electron_scattering_slab,electron_angular_convergence,CellField
from chianti_tools.rt.amr_scattering import angular_quadrature
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qualification/amr"))
from qualify_m12_13_2 import slab,run,two_stream_exact,dense_discrete

class ElectronTransferTests(unittest.TestCase):
    def test_dipole_phase_quadrature(self):
        for o in (2,8,32,64):
            mu,w,P=angular_quadrature(o,"dipole")
            phi=np.arange(16)*2*np.pi/16
            c=mu[:,None,None]*mu[None,:,None]+np.sqrt(1-mu**2)[:,None,None]*np.sqrt(1-mu**2)[None,:,None]*np.cos(phi)[None,None,:]
            assert_allclose(P,.75*np.mean(1+c*c,axis=2),rtol=2e-15)
            assert_allclose(w@P/2,1,rtol=2e-14)
            assert_allclose((w*mu)@P/2,0,atol=1e-14)
            # Legendre second moment of the physical Thomson phase.
            if o>=4:
                p2=(3*mu**2-1)/2
                assert_allclose((w*p2)@P/2,.1*p2,atol=2e-14)

    def test_isotropic_equilibrium_and_no_heating(self):
        r=run(*slab(4,.8),left=[2.],right=[2.],order=8)
        assert_allclose(r["face_intensity"],2.,rtol=1e-10)
        assert_allclose(r["mean_intensity"],2.,rtol=1e-10)
        assert_array_equal(r["integrated_true_absorption"],0)
        assert_allclose(r["left_escape_flux"],r["right_escape_flux"],rtol=1e-12)
        self.assertGreater(r["integrated_scattering_events"][0],0)
        assert_allclose(r["face_flux_erg_s_cm2"],0,atol=2e-11)

    def test_zero_boundary_and_emission(self):
        r=run(*slab(3,.5),left=[0.],right=[0.],order=8)
        assert_array_equal(r["face_intensity"],0)
        assert_array_equal(r["relative_energy_closure"],0)
        assert_array_equal(r["relative_global_momentum_closure"],0)

    def test_unknown_not_vacuum(self):
        r=run(*slab(2,.5,unknown=[True,False]),order=8)
        assert_array_equal(r["complete"],False)
        self.assertTrue(np.isnan(r["left_escape_flux"]).all())
        self.assertTrue(np.isnan(r["right_escape_flux"]).all())
        self.assertTrue(np.isnan(r["thomson_tau_complete"]))
        self.assertFalse(r["elastic_proxy_complete"])
        self.assertGreater(r["thomson_tau_known"],0)

    def test_group_specific_unknown_absorption(self):
        p,g,s,a,e=slab(2,.5,groups=2)
        a=CellField(p.mesh,a.values,[[True,True],[True,False]])
        r=run(p,g,s,a,e,order=8)
        assert_array_equal(r["complete"],[True,False])
        self.assertTrue(np.isfinite(r["left_escape_flux"][0]))
        self.assertTrue(np.isnan(r["left_escape_flux"][1]))

    def test_static_elastic_and_resource_guards(self):
        p,g,s,a,e=slab(2,.5)
        with self.assertRaisesRegex(ValueError,"static-frame"):
            electron_scattering_slab(p,g,s,left_intensity=[1],right_intensity=[0],static_frame=False)
        with self.assertRaisesRegex(ValueError,"energy/temperature/depth"):
            run(p,EnergyGrid([1000,4000]),s,a,e,order=8)
        with self.assertRaisesRegex(ValueError,"depth"):
            run(*slab(2,3.5))
        with self.assertRaisesRegex(ValueError,"energy/temperature/depth"):
            run(*slab(2,1.,temp=1e8))
        with self.assertRaisesRegex(ValueError,"memory"):
            run(p,g,s,a,e,max_bytes=1)
        with self.assertRaisesRegex(RuntimeError,"failed to converge"):
            run(p,g,s,a,e,max_iterations=1)
        with self.assertRaisesRegex(ValueError,"angular"):
            run(p,g,s,a,e,order=3)

    def test_unconverged_angular_is_explicit(self):
        p,g,s,a,e=slab(4,.5)
        r=electron_angular_convergence(p,g,s,orders=(2,4),angular_tolerance=1e-10,
            left_intensity=[1.],right_intensity=[0.],static_frame=True,true_absorption=a,emission_power=e)
        self.assertEqual(r["status"],"NOT_CONVERGED")

    def test_native_reference_threads(self):
        lib=os.environ.get("CHIANTI_M12132_LIBRARY")
        if not lib:self.skipTest("native library unavailable")
        p,g,s,a,e=slab(3,[.3,1.2,.8],absorption=np.array([[.1],[.4],[.2]]),emission=.5,groups=2)
        ref=run(p,g,s,a,e,left=[1.,2.],right=[.1,.2],order=8)
        for threads in (1,2):
            r=electron_scattering_slab(p,g,s,true_absorption=a,emission_power=e,
                left_intensity=[1.,2.],right_intensity=[.1,.2],static_frame=True,order=8,backend="native",library=lib,threads=threads)
            for k in ("face_intensity","layer_average_intensity","left_escape_flux","right_escape_flux","integrated_true_absorption","integrated_scattering_events","face_pressure_dyn_cm2"):
                assert_allclose(r[k],ref[k],rtol=2e-12,atol=0)
            self.assertLess(np.max(r["relative_energy_closure"]),5e-9)
