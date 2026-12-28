"""Focused new radiation force tests, no prior campaign replay."""
import os,sys,unittest
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose,assert_array_equal
from chianti_tools.rt import (EnergyGrid,CellField,RedistributionKernel,redistribution_slab_force,
                             resonance_slab_force,electron_slab_force,FixedIonicState,PlasmaState,IonLayout)
from chianti_tools.rt.radiation_force import PROCESSES
from chianti_tools.rt.amr_scattering import C_CM_S
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qualification/amr"))
from qualify_m12_13_5 import path_fixture,kernels,redistribute,electron,resonance,diagnostics,err,line_fixture,incident

class RadiationForceTests(unittest.TestCase):
    def test_isotropic_tensor_and_dark(self):
        p=path_fixture(3,diagonal=True);g=EnergyGrid([10,20,30])
        z=electron(p,g,0,.8,0,[1,2],[1,2],order=8)
        u=z["layer_energy_density_erg_cm3"]
        assert_allclose(z["layer_pressure_tensor_dyn_cm2"],u[...,None,None]*np.eye(3)/3,atol=2e-21,rtol=2e-10)
        self.assertLess(np.max(abs(z["layer_flux_erg_s_cm2"])),2e-11)
        z=redistribute(p,kernels(),.6,.7,0,[0,0,0],[0,0,0])
        assert_array_equal(z["force_density_dyn_cm3"],0)
        assert_array_equal(z["face_pressure_tensor_dyn_cm2"],0)
        self.assertEqual(z["relative_external_bolometric_momentum_closure"],0)
    def test_vacuum_emission_zero_recoil(self):
        p=path_fixture(4);z=redistribute(p,kernels(),0,0,[.2,.4,.1],[0,0,0],[0,0,0])
        assert_array_equal(z["force_density_dyn_cm3"],0)
        self.assertGreater(np.max(z["layer_energy_density_erg_cm3"]),0)
        self.assertFalse(z["force_is_heating"])
        diagnostics(z)
    def test_absorption_and_scattering_separate(self):
        p=path_fixture(4);z=electron(p,EnergyGrid([10,20]),.3,.7,0,[1],[0])
        self.assertEqual(z["processes"],PROCESSES)
        f=z["integrated_process_force_dyn_cm2"]
        self.assertGreater(f[0,0,0],0);self.assertGreater(f[1,0,0],0)
        assert_allclose(f[1,0,0]/f[0,0,0],.7/.3,rtol=2e-14)
        assert_array_equal(f[2:],0)
        assert_allclose(f.sum(axis=(0,1)),z["total_integrated_force_dyn_cm2"],rtol=1e-14)
        assert_allclose(z["boundary_traction_difference_dyn_cm2"].sum(axis=0),z["total_integrated_force_dyn_cm2"],rtol=2e-10)
    def test_signed_force_not_absolute_flux(self):
        p=path_fixture(5);k=kernels()
        z=redistribute(p,k,.8,.2,0,[0,0,0],[.2,.5,1.])
        self.assertLess(z["total_normal_force_dyn_cm2"],0)
        self.assertLess(z["total_integrated_force_dyn_cm2"][0],0)
        z=redistribute(p,k,1,.1,0,[1,1,1],[1,1,1])
        f=z["total_force_density_dyn_cm3"][:,:,0]
        self.assertTrue(np.any(f>0) and np.any(f<0))
        self.assertLess(abs(z["total_normal_force_dyn_cm2"])/np.sum(z["face_normal_pressure_dyn_cm2"][0]),2e-10)
    def test_line_albedo_endpoints(self):
        for albedo,zero,positive in [(0,2,0),(1,0,2)]:
            z=resonance(albedo=albedo)
            assert_array_equal(z["force_density_dyn_cm3"][zero],0)
            self.assertGreater(z["integrated_process_force_dyn_cm2"][positive].sum(),0)
            diagnostics(z)
    def test_noncoherent_energy_not_momentum(self):
        p=path_fixture(4);k=kernels(True)
        z=redistribute(p,k,0,[.8,0,0],0,[1,0,0],[0,0,0])
        self.assertLess(z["transport"]["scattering_exchange_energy_flux"].sum(),0)
        self.assertGreater(z["total_normal_force_dyn_cm2"],0)
        assert_array_equal(z["force_density_dyn_cm3"][[0,1,2,4,5]],0)
        self.assertFalse(z["hydro_backreaction"])
    def test_identity_and_tensor_rotation(self):
        p=path_fixture(3,diagonal=True);z=redistribute(p,kernels(),.5,.3,0,[.2,.5,1.],[0,0,0])
        assert_array_equal(z["path_rows"],p.rows)
        assert_array_equal(z["path_leaf_ids"],p.ids)
        assert_array_equal(z["path_length_cm"],p.length_cm)
        assert_allclose(z["total_integrated_force_dyn_cm2"],z["slab_normal"]*z["total_normal_force_dyn_cm2"],rtol=2e-14)
        self.assertGreater(np.max(abs(z["layer_pressure_tensor_dyn_cm2"][...,0,1])),0)
        diagnostics(z)
    def test_invalid_model_and_resources(self):
        p=path_fixture(2);k=kernels();args=dict(left_photon_intensity=[1,0,0],right_photon_intensity=[0,0,0])
        with self.assertRaisesRegex(ValueError,"static-frame"):redistribution_slab_force(p,k,static_frame=False,**args)
        with self.assertRaisesRegex(ValueError,"memory"):redistribution_slab_force(p,k,static_frame=True,max_bytes=1,**args)
        with self.assertRaises(ValueError):redistribution_slab_force(p,k,static_frame=True,order=3,**args)
        p,g,v=line_fixture()
        with self.assertRaisesRegex(ValueError,"representative"):
            resonance_slab_force(p,g,v,representative_eV=np.zeros(len(g.edges_eV)-1),
                static_frame=True,left_photon_intensity=incident(g),right_photon_intensity=incident(g))
        with self.assertRaisesRegex(RuntimeError,"failed to converge"):
            resonance(max_iterations=1)
    def test_unknown_rejected(self):
        p=path_fixture(2);k=kernels();a=CellField(p.mesh,np.zeros((2,3)),[True,False])
        with self.assertRaisesRegex(ValueError,"incomplete"):
            redistribution_slab_force(p,k,true_absorption=a,static_frame=True,
                 left_photon_intensity=[1,0,0],right_photon_intensity=[0,0,0])
        st=FixedIonicState(p.mesh,PlasmaState(IonLayout((1,)),[1e4,1e4],[1.,1.],[1.],[[0,1],[0,1]]),p.mesh.ids,[True,False])
        with self.assertRaisesRegex(ValueError,"incomplete"):
            electron_slab_force(p,EnergyGrid([10,20]),st,static_frame=True,left_intensity=[1],right_intensity=[0])
    def test_native_reference_threads(self):
        lib=os.environ.get("CHIANTI_M12135_LIBRARY")
        if not lib:self.skipTest("native library unavailable")
        p=path_fixture(4);k=kernels()
        funcs=[lambda l,t:redistribute(p,k,.4,.5,.2,[.3,.7,1.],[.1,.2,.1],lib=l,threads=t),
               lambda l,t:electron(p,EnergyGrid([10,20,30]),.2,.8,.1,[1.,.3],[.4,.1],lib=l,threads=t),
               lambda l,t:resonance(l,threads=t)]
        for f in funcs:
            ref=f(None,1)
            for nt in (1,2):
                z=f(lib,nt)
                for key in ("layer_pressure_tensor_dyn_cm2","face_pressure_tensor_dyn_cm2","layer_flux_erg_s_cm2",
                            "force_density_dyn_cm3","integrated_process_force_dyn_cm2","total_integrated_force_dyn_cm2"):
                    self.assertLess(err(z[key],ref[key]),2e-11,key)
if __name__=="__main__":unittest.main()
