"""New M12.13.3 tests only."""
import os,sys,unittest
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose,assert_array_equal
from chianti_tools.rt import (EnergyGrid,AbsorberLevels,AbsorberTransition,build_absorber_lines,
    IonLayout,PlasmaState,FixedIonicState,resonance_profile_kernel,resonant_scattering_slab)
from chianti_tools.rt.amr_spectral import SIGMA_NU,H_EV_S
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qualification/amr"))
from qualify_m12_13_3 import fixture,incident,run,REST,WIDTH

class ResonanceTests(unittest.TestCase):
    def test_physical_extinction_not_renormalized(self):
        p,g,v=fixture(damping=.02)
        k=resonance_profile_kernel(p,g,v,static_frame=True)
        assert_allclose(k["probability"].sum(1),1,rtol=1e-14)
        self.assertGreater(k["omitted_probability"][0],0)
        integrated=k["extinction_cm1"]@np.diff(g.edges_eV)
        full=v.line.lower_cm3[p.rows]*v.line.transition.f_lu*SIGMA_NU*H_EV_S
        assert_allclose(integrated/full,1-k["omitted_probability"],rtol=2e-14)
        self.assertEqual(k["transition_key"],(6,1,1,2))

    def test_conservative_photon_not_group_energy(self):
        f=fixture(tau=2);r=run(f)
        assert_array_equal(r["destroyed_photon_flux"],0)
        self.assertLess(r["relative_global_photon_closure"],5e-9)
        assert_allclose(r["scattering_event_photon_flux"].sum(1),r["redistributed_photon_flux"].sum(1),rtol=1e-14)
        self.assertGreater(np.count_nonzero(r["left_escape_photon_flux"]),1)
        # Redistribution changes group accounting, while summation conserves photons.
        self.assertFalse(np.allclose(r["scattering_event_photon_flux"],r["redistributed_photon_flux"]))

    def test_coherent_limit(self):
        f=fixture();r=run(f,redistribution="coherent_group")
        assert_array_equal(r["scattering_event_photon_flux"],r["redistributed_photon_flux"])
        assert_allclose(r["incoming_photon_flux"],r["right_escape_photon_flux"]+r["left_escape_photon_flux"],rtol=5e-9,atol=1e-14)
        self.assertEqual(np.count_nonzero(r["left_escape_photon_flux"]),1)

    def test_isotropic_constant_number_density_equilibrium(self):
        f=fixture(tau=2);l=np.diff(f[1].edges_eV);r=run(f,l=l,r=l)
        assert_allclose(r["face_photon_intensity"],np.broadcast_to(l,r["face_photon_intensity"].shape),rtol=1e-9)
        assert_allclose(r["left_escape_photon_flux"],r["right_escape_photon_flux"],rtol=1e-11)
        self.assertGreater(r["scattering_event_photon_flux"].sum(),0)

    def test_dark_and_zero_population(self):
        f=fixture();l=np.zeros(len(f[1].edges_eV)-1);r=run(f,l=l)
        assert_array_equal(r["face_photon_intensity"],0)
        self.assertEqual(r["relative_global_photon_closure"],0)
        f=fixture(tau=0);r=run(f)
        assert_array_equal(r["probability"],0)
        assert_array_equal(r["scattering_event_photon_flux"],0)
        assert_allclose(r["incoming_photon_flux"],r["right_escape_photon_flux"],rtol=1e-14)
        assert_array_equal(r["left_escape_photon_flux"],0)

    def test_fail_closed_model_and_support(self):
        for f,msg in [(fixture(velocity=1e5),"moving-medium"),(fixture(upper=1e-5),"upper population"),(fixture(unknown=True),"incomplete"),(fixture(span=12),"omits too much"),(fixture(step=.5),"unresolved"),(fixture(tau=12),"optical depth")]:
            with self.subTest(msg=msg),self.assertRaisesRegex(ValueError,msg):run(f)
        with self.assertRaisesRegex(ValueError,"static-frame"):
            p,g,v=fixture();resonance_profile_kernel(p,g,v,static_frame=False)
        with self.assertRaisesRegex(ValueError,"only static"):run(fixture(),redistribution="prd")
        with self.assertRaisesRegex(ValueError,"memory"):run(fixture(),max_bytes=1)
        with self.assertRaisesRegex(ValueError,"angular"):run(fixture(),order=3)
        with self.assertRaisesRegex(RuntimeError,"failed to converge"):run(fixture(),max_iterations=1)

    def test_shared_absorber_integration(self):
        p,g,v=fixture();m=p.mesh;t=v.line.transition
        layout=IonLayout((1,6));f=np.zeros((m.nleaf,9));f[:,0]=1;f[:,3]=1
        st=FixedIonicState(m,PlasmaState(layout,np.full(m.nleaf,1e4),np.full(m.nleaf,1.),[1.,.01],f),m.ids)
        lev=AbsorberLevels(st,6,1,(1,2),[2,4],np.tile([1.,0.],(m.nleaf,1)),np.ones((m.nleaf,2),bool),m.ids,"manufactured",True)
        lines=build_absorber_lines(lev,[AbsorberTransition(t,v.damping_s,"fixture")],np.zeros((m.nleaf,3)),m.ids,mass_u=12.,velocity_provenance="static")
        # Build a resolving grid using the actual shared population Doppler width.
        b=REST*lines[0].line.b_cm_s[0]/2.99792458e10
        x=np.r_[ -np.geomspace(6,180,140)[1:][::-1], np.linspace(-6,6,97),np.geomspace(6,180,140)[1:]]
        g=EnergyGrid(REST+b*x)
        r=run((p,g,lines[0]))
        self.assertEqual(r["transition_key"],(6,1,1,2))
        self.assertGreater(r["scattering_event_photon_flux"].sum(),0.)

    def test_native_reference_threads(self):
        lib=os.environ.get("CHIANTI_M12133_LIBRARY")
        if not lib:self.skipTest("native library unavailable")
        f=fixture(3,[.3,1.1,.8],albedo=.8);p,g,v=f
        l=incident(g);r=.2*incident(g,"wing")
        ref=run(f,l=l,r=r)
        for nt in (1,2):
            z=resonant_scattering_slab(p,g,v,left_photon_intensity=l,right_photon_intensity=r,static_frame=True,backend="native",library=lib,threads=nt)
            for k in ("face_photon_intensity","layer_average_photon_intensity","destroyed_photon_flux","scattering_event_photon_flux","redistributed_photon_flux"):
                assert_allclose(z[k],ref[k],rtol=2e-12,atol=1e-15)
