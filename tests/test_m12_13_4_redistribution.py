"""Focused noncoherent redistribution tests only."""
import os,sys,unittest
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose,assert_array_equal
from chianti_tools.rt import (EnergyGrid,CellField,RedistributionKernel,frequency_redistribution_slab,
    redistribution_radiation_field,assess_redistribution_pie,IonLayout)
from chianti_tools.rt.spectral import SpectralKernels
from chianti_tools.rt.sed import EV_ERG
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qualification/amr"))
from qualify_m12_13_4 import fixture,run,dense

class RedistributionTests(unittest.TestCase):
    def test_kernel_validation_and_immutable_arrays(self):
        g=EnergyGrid([5,15,25,35]);e=[10.,20.,30.];z=np.zeros((3,3));I=np.eye(3)
        K=I.copy();K[1,0]=.1;K[0,0]=.9
        with self.assertRaisesRegex(ValueError,"up-scattering"):RedistributionKernel(g,e,K,z,"passive","test")
        with self.assertRaisesRegex(ValueError,"one photon"):RedistributionKernel(g,e,I*.9,z,"passive","test")
        Y=z.copy();Y[0,2]=4
        with self.assertRaisesRegex(ValueError,"create energy"):RedistributionKernel(g,e,I,Y,"passive","test")
        Y[0,2]=2
        k=RedistributionKernel(g,e,I,Y,"passive","test")
        self.assertFalse(k.reprocess.flags.writeable)
        Y[0,2]=0;self.assertEqual(k.reprocess[0,2],2)
        with self.assertRaisesRegex(ValueError,"representative"):RedistributionKernel(g,[10,35,40],I,z,"passive","test")
        with self.assertRaisesRegex(ValueError,"group cap"):RedistributionKernel(EnergyGrid(np.arange(1.,516.)),[],[],[],"passive","test")

    def test_vacuum_and_dark_limits(self):
        f=fixture(a=0,s=0,em=[.1,.2,.3]);z=run(f,l=[0,0,0])
        assert_allclose(z["left_escape_photon_flux"],.5*z["intrinsic_emitted_photon_flux"].sum(0),rtol=1e-14)
        assert_allclose(z["left_escape_photon_flux"],z["right_escape_photon_flux"],rtol=1e-14)
        assert_array_equal(z["material_reservoir_exchange_energy_flux"],0)
        z=run(fixture(),l=[0,0,0])
        assert_array_equal(z["face_photon_intensity"],0)
        self.assertEqual(z["relative_external_energy_closure"],0.)

    def test_scattering_identity_conservative(self):
        p,k,*_=fixture();I=np.eye(3)
        k=RedistributionKernel(k.grid,k.representative_eV,I,np.zeros_like(I),"passive","coherent")
        z=run(fixture(a=0,s=.8,kernel=k))
        assert_array_equal(z["scattering_removed_photon_flux"],z["scattering_emitted_photon_flux"])
        assert_array_equal(z["scattering_exchange_energy_flux"],0)
        assert_allclose(z["incoming_energy_flux"],z["left_escape_energy_flux"]+z["right_escape_energy_flux"],rtol=5e-9)

    def test_cascade_and_partition(self):
        p,k,*_=fixture();Y=np.zeros((3,3));Y[0,2]=2
        k=RedistributionKernel(k.grid,k.representative_eV,np.eye(3),Y,"passive","cascade")
        z=run(fixture(a=[0,0,1],s=0,kernel=k))
        assert_allclose(z["reprocessed_emitted_photon_flux"][:,0],2*z["true_absorbed_photon_flux"][:,2],rtol=1e-14)
        assert_allclose(z["absorption_retained_energy_flux"],10*EV_ERG*z["true_absorbed_photon_flux"][:,2],rtol=1e-14)
        self.assertFalse(z["energy_exchange_is_heat"])
        assert_array_equal(z["scattering_emitted_photon_flux"],0)
        self.assertGreater(z["right_escape_photon_flux"].sum()+z["left_escape_photon_flux"].sum(),z["incoming_photon_flux"].sum())

    def test_reservoir_exchange_not_heat(self):
        z=run(fixture(a=0,s=.8,exchange="prescribed_reservoir"),l=[1,0,0])
        self.assertLess(z["scattering_exchange_energy_flux"].sum(),0)
        self.assertFalse(z["energy_exchange_is_heat"])
        self.assertLess(z["relative_external_energy_closure"],5e-9)

    def test_fail_closed(self):
        f=fixture();p,k,a,s,em=f
        common=dict(left_photon_intensity=[1,0,0],right_photon_intensity=[0,0,0],static_frame=True)
        missing=CellField(p.mesh,a.values,[[True]*3,[True,False,True],[True]*3])
        with self.assertRaisesRegex(ValueError,"incomplete"):frequency_redistribution_slab(p,k,true_absorption=missing,**common)
        with self.assertRaisesRegex(ValueError,"static-frame"):frequency_redistribution_slab(p,k,**dict(common,static_frame=False))
        with self.assertRaisesRegex(ValueError,"memory"):run(f,max_bytes=1)
        with self.assertRaisesRegex(ValueError,"angular"):run(f,order=3)
        with self.assertRaisesRegex(ValueError,"depth"):run(fixture(a=11))
        with self.assertRaisesRegex(RuntimeError,"failed to converge"):run(f,max_iterations=1)

    def test_field_moments_and_grid_identity(self):
        z=run(fixture())
        field=redistribution_radiation_field(z)
        assert_allclose(field.photon_intensity_cm2_s,4*np.pi*z["mean_photon_intensity"],rtol=1e-14)
        assert_allclose(field.energy_intensity_erg_cm2_s,field.photon_intensity_cm2_s*z["representative_eV"]*EV_ERG,rtol=1e-14)
        with self.assertRaisesRegex(ValueError,"qualified"):redistribution_radiation_field({})
        lib=os.environ.get("CHIANTI_M12134_LIBRARY")
        if not lib:self.skipTest("native library unavailable")
        g=EnergyGrid([5,14,25,35]);sig=np.zeros((2,3))
        ker=SpectralKernels(IonLayout((1,)),g,sig,sig,"subshell")
        with self.assertRaisesRegex(ValueError,"grid mismatch"):assess_redistribution_pie(z,ker,library=lib)

    def test_native_reference_threads(self):
        lib=os.environ.get("CHIANTI_M12134_LIBRARY")
        if not lib:self.skipTest("native library unavailable")
        f=fixture(a=np.array([[.1],[.2],[.4]]),s=.75,em=[.1,.2,.3]);p,k,a,s,em=f
        l=[.1,.2,1.];r=[.1,0,.2]
        ref=run(f,l=l,r=r)
        for threads in (1,2):
            z=frequency_redistribution_slab(p,k,left_photon_intensity=l,right_photon_intensity=r,static_frame=True,
                true_absorption=a,scattering=s,intrinsic_emission=em,backend="native",library=lib,threads=threads)
            for key in ("face_photon_intensity","layer_average_photon_intensity","reprocessed_emitted_photon_flux","material_reservoir_exchange_energy_flux"):
                assert_allclose(z[key],ref[key],rtol=2e-12,atol=1e-25)
