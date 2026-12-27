"""Focused new product/geometry/response gates; no previous campaigns rerun."""
import os,unittest
import numpy as np
from numpy.testing import assert_allclose,assert_array_equal
from chianti_tools.rt import (LeafMesh,LeafIndex,CellField,ObserverSources,ObserverExtinction,SpectralExtinction,
    spectral_sources,bin_names,spectral_observer_map,line_ppv,grouped_moments,field_spectrum,
    intrinsic_moment_maps,conservative_rebin,aperture_spectrum,instrument_response,
    sampled_spectral_map,orthographic_frame,angular_diagnostics,axial_directions)
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.amr_spectral import HC_EV_A,C_CM_S
from chianti_tools.rt.moving_absorption import thermal_width
from chianti_tools.rt.observer_transfer import FOURPI

WAVE=HC_EV_A/10
def fixture():
    m=LeafMesh.uniform([0,0,0],[2,2,2],[2,2,2]);n=m.nleaf
    l=ObserverSources(m,("A","B"),FOURPI*np.column_stack((np.arange(1,n+1),np.ones(n))),np.ones((n,2),bool),"manufactured")
    vel=np.column_stack((np.linspace(-2e7,3e7,n),np.linspace(1e7,-2e7,n),np.zeros(n)))
    return m,l,vel,np.full(n,2e4)
def prepare(m,l,v,T,d,g,alpha=0,turb=2e6):
    f=ObserverSources(m,bin_names(g),np.broadcast_to(np.diff(g.edges_eV),(m.nleaf,len(g.edges_eV)-1)),np.ones((m.nleaf,len(g.edges_eV)-1),bool),"fixture continuum")
    s=spectral_sources(l,g,d,v,m.ids,T,[16.,56.],[WAVE,HC_EV_A/10.005],f,turbulent_b_cm_s=turb,velocity_provenance="fixture xyz")
    a=CellField(m,np.full((m.nleaf,len(g.edges_eV)-1),alpha));z=ObserverExtinction.transparent(m,len(g.edges_eV)-1)
    return s,SpectralExtinction(g,d,ObserverExtinction(a,z.bound_bound,z.scattering_out,("fixture absorption","zero","zero")))
def axial(m,s,x,h,v,axis=0,sign=1,**kw):
    return spectral_observer_map(LeafIndex(m),s,x,h,v,axis=axis,sign=sign,**kw)

class ProductsTest(unittest.TestCase):
    def test_ppv_pv_marginals_and_component_identity(self):
        m,l,u,T=fixture();g=EnergyGrid(np.linspace(9.95,10.05,401));s,x=prepare(m,l,u,T,[1,0,0],g,.2)
        r=axial(m,s,x,[0,1,2],[0,.5,2]);p=line_ppv(r,"A",WAVE)
        assert_allclose(p["known_ppv"].sum((0,1)),p["known_profile"])
        assert_allclose(p["pv_horizontal"].sum(0),p["profile"])
        assert_allclose(p["pv_vertical"].sum(0),p["profile"])
        assert_allclose(p["moments"]["power"],p["known_ppv"].sum(-1))
        assert_allclose(p["profile"],r["known_emergent"][:,:,1,0].sum((0,1))[::-1])
        q=field_spectrum(r,distance_cm=10)
        assert_allclose(q["spectrum"],q["known_components"].sum(0));assert_allclose(q["flux_erg_s_cm2"],q["spectrum"]/100)
        self.assertTrue(q["complete"].all())

    def test_full_analytic_moments_and_finite_window_tails(self):
        m,l,u,T=fixture();g=EnergyGrid(np.linspace(9.996,10.004,201));s,x=prepare(m,l,u,T,[1,0,0],g)
        r=axial(m,s,x,[0,1,2],[0,1,2]);a=intrinsic_moment_maps(m,s,l,[WAVE,HC_EV_A/10.005],[16.,56.],T,u,m.ids,[0,1,2],[0,1,2],axis=0,sign=1,turbulent_b_cm_s=2e6)
        assert_allclose(a["known_window"],r["intrinsic_known"][:,:,1,:2].sum(-1),rtol=2e-12)
        self.assertGreater(a["known_tails"].sum(),0)
        assert_allclose(a["known_window"]+a["known_tails"].sum(-1)+a["known_unresolved"],a["known_full"])
        raw=a["analytic_raw"].sum((0,1))
        p=m.volume_cm3*l.known[:,0]/FOURPI;v=-u[:,0]/1e5
        b=thermal_width(T,16.,2e6)/1e5
        assert_allclose(raw[0],[p.sum(),p@v,p@(v*v),p@(b*b/2)])
        with self.assertRaises(AssertionError):
            intrinsic_moment_maps(m,s,l,[WAVE,HC_EV_A/10.005],[16.,56.],T,u*2,m.ids,[0,2],[0,2],axis=0,sign=1,turbulent_b_cm_s=2e6)

    def test_frequency_moments_approach_analytic_thin(self):
        m,l,u,T=fixture();analytic=[];errors=[]
        for N in (64,256,1024):
            g=EnergyGrid(np.linspace(9.95,10.05,N+1));s,x=prepare(m,l,u,T,[1,0,0],g)
            r=axial(m,s,x,[0,2],[0,2]);p=line_ppv(r,"A",WAVE)["integrated_moments"]
            a=intrinsic_moment_maps(m,s,l,[WAVE,HC_EV_A/10.005],[16.,56.],T,u,m.ids,[0,2],[0,2],axis=0,sign=1,turbulent_b_cm_s=2e6)
            mu=a["analytic_centroid_kms"][0,0,0];sig=a["analytic_dispersion_kms"][0,0,0]
            errors.append(abs(p["centroid"]-mu)+abs(p["dispersion"]-sig));analytic.append((mu,sig))
        assert_allclose(analytic, [analytic[0]]*3)
        self.assertLess(errors[-1],errors[0]);self.assertLess(errors[-1],.1)

    def test_grouped_moment_formula_and_unknown(self):
        a=np.array([2.,2.]);q=grouped_moments(a,[True,True],[-2,0,2])
        self.assertAlmostEqual(q["centroid"],0);self.assertAlmostEqual(q["dispersion"],np.sqrt(4/3))
        r=grouped_moments(a,[True,False],[-2,0,2]);self.assertTrue(np.isnan(r["centroid"]));self.assertEqual(r["known_power"],4)
        self.assertTrue(np.isnan(grouped_moments([0],[True],[0,1])["dispersion"]))

    def test_spatial_nested_convergence_and_exact_crop(self):
        m,l,u,T=fixture();g=EnergyGrid(np.linspace(9.95,10.05,129));s,x=prepare(m,l,u,T,[1,0,0],g,.5)
        coarse=axial(m,s,x,[0,1,2],[0,1,2]);fine=axial(m,s,x,np.linspace(0,2,5),np.linspace(0,2,5))
        a=fine["known_emergent"].reshape(2,2,2,2,2,3,-1).sum((1,3))
        assert_allclose(a,coarse["known_emergent"],rtol=2e-12,atol=0)
        cub=fine["known_emergent"].sum(2);ok=fine["complete"].all(2)
        ap=aperture_spectrum(cub,ok,fine["h_edges_cm"],fine["v_edges_cm"],[[.5,1.5],[0,1]])
        clipped=axial(m,s,x,[.5,1.5],[0,1])
        assert_allclose(ap["known"],clipped["known_emergent"].sum((0,1,2)),rtol=2e-12,atol=0)

    def test_response_disjoint_sides_components_and_aperture(self):
        a=np.arange(1,25,dtype=float).reshape(2,2,2,3);ok=np.ones(a.shape,bool)
        r=instrument_response(a,ok,[0,1,2],[0,1,2],[1,2,3,4],[.2,1.2,1.8],[.3,1.3,1.7],[1.3,2.6,3.7],
            sigma_h_cm=.2,sigma_v_cm=.3,sigma_eV=.25,aperture=[[.2,1.2],[.3,1.3]])
        assert_allclose(r["known"].sum((0,1,3))+sum(q.sum(1) for q in r["known_losses"].values()),a.sum((0,1,3)))
        for p in r["known_losses"].values():self.assertEqual(p.shape,(2,2));self.assertTrue((p>0).all())
        assert_allclose(r["aperture"]["known"]+r["aperture"]["known_outside"],r["known"].sum((0,1)))

    def test_response_identity_and_unknown_support(self):
        a=np.arange(1,9,dtype=float).reshape(2,2,1,2);ok=np.ones(a.shape,bool);ok[0,0,0,0]=False
        h=v=[0,1,2];e=[1,2,3];r=instrument_response(a,ok,h,v,e,h,v,e)
        assert_array_equal(r["known"],a);assert_array_equal(r["complete"],ok)
        assert_array_equal(sum(r["known_losses"].values()),0)
        p=instrument_response(a,ok,h,v,e,h,v,e,sigma_h_cm=.4,sigma_v_cm=.4,sigma_eV=.4)
        self.assertFalse(p["complete"].any());self.assertTrue(np.isnan(p["strict"]).all())
        self.assertTrue(p["known"].sum()>0)

    def test_nonuniform_rebin_conservative(self):
        a=np.array([[2.,4.,6.],[1.,2.,3.]]);ok=np.ones(a.shape,bool)
        r=conservative_rebin(a,ok,[0,1,2,4],[.5,1.5,3])
        assert_allclose(r["known"],[[3,5],[1.5,2.5]])
        assert_allclose(r["known_tails"],[[1,3],[.5,1.5]])

    def test_aperture_partial_support(self):
        a=np.ones((2,2,1,1));ok=np.ones(a.shape,bool);ok[1,1]=False
        r=aperture_spectrum(a,ok,[0,1,2],[0,1,2],[[0,1],[0,1]])
        self.assertTrue(r["complete"].all());self.assertFalse(r["outside_complete"].all())
        q=aperture_spectrum(a,ok,[0,1,2],[0,1,2],[[.5,1.5],[.5,1.5]])
        self.assertFalse(q["complete"].all());assert_allclose(q["known"],1.)

    def test_oblique_quadrature_measured_not_normalized(self):
        m,l,u,T=fixture();g=EnergyGrid(np.linspace(9.9,10.1,33))
        # Uniform thin source gives known directional volume integral.
        l=ObserverSources(m,l.names,np.full_like(l.known,FOURPI),l.complete,"uniform")
        d=np.array([1.,2.,3.]);d/=np.linalg.norm(d);s,x=prepare(m,l,u,T,d,g)
        a=sampled_spectral_map(LeafIndex(m),s,x,pixels=4,subsamples=1)
        b=sampled_spectral_map(LeafIndex(m),s,x,pixels=16,subsamples=4)
        self.assertLess(abs(b["relative_volume_error"]),.005)
        self.assertLess(abs(b["relative_volume_error"]),abs(a["relative_volume_error"]))
        assert_allclose(b["known_emergent"][:,:,1,0].sum(),b["material_volume_cm3"].sum(),rtol=2e-12)
        assert_allclose(orthographic_frame(m,d)["h_direction"]@d,0,atol=1e-15)

    def test_angular_weights_and_anisotropy(self):
        d=axial_directions();a=np.tile([2.,3.],(6,1));ok=np.ones(a.shape,bool)
        q=angular_diagnostics(d,np.full(6,FOURPI/6),a,ok)
        assert_allclose(q["weighted_luminosity"],FOURPI*np.array([2.,3.]))
        assert_allclose(q["directional_max"],q["directional_min"])
        a[0,0]=1;ok[2,1]=False;r=angular_diagnostics(d,np.full(6,FOURPI/6),a,ok)
        self.assertLess(r["directional_min"][0],r["directional_max"][0]);self.assertTrue(np.isnan(r["weighted_luminosity"][1]))
        self.assertAlmostEqual(r["complete_weight_sr"][1],FOURPI*5/6)
        with self.assertRaises(ValueError):angular_diagnostics(d,np.ones(6),a,ok)

    def test_native_window_product_adapter(self):
        import sys,tempfile,hashlib
        from pathlib import Path
        from types import SimpleNamespace
        from chianti_tools.rt import FixedIonicState,IonLayout,PlasmaState
        lib=os.environ.get("CHIANTI_M12124_LIBRARY")
        if not lib:self.skipTest("native library required")
        root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/"examples/bhw_uniform64"))
        try:
            from observer_m12_12_4 import window_products
        finally:sys.path.pop(0)
        m=LeafMesh.uniform([0,0,0],[2e13,2e13,2e13],[2,2,2]);n=m.nleaf
        T=np.full(n,2e4);st=FixedIonicState(m,PlasmaState(IonLayout((1,)),T,np.ones(n),[1.],np.tile([.5,.5],(n,1))),m.ids)
        l=ObserverSources(m,("A","B"),np.tile([1e-25,2e-25],(n,1)),np.ones((n,2),bool),"fixture")
        vel=np.column_stack((np.linspace(-1e7,1e7,n),np.zeros(n),np.zeros(n)))
        with tempfile.TemporaryDirectory() as tmp:
            dr=Path(tmp);(dr/"continuum").mkdir();p=dr/"continuum/gffgu.dat"
            with p.open("w") as f:
                f.write("# fixture\n"*5)
                for u in np.logspace(-4,4,81):
                    for gamma in np.logspace(-4,4,41):f.write(f"{gamma:.16e} {u:.16e} 1\n")
            h=hashlib.sha256(p.read_bytes()).hexdigest()
            a=SimpleNamespace(atomic_root=root/"atomic",chianti_root=dr,library=lib,max_groups=2048,groups=64)
            z,q=window_products(m,st,l,[HC_EV_A/14,HC_EV_A/14.02],[1.,1.],vel,"fixture",[],EnergyGrid(np.linspace(13.8,14.2,65)),a,h)
            self.assertTrue(q["frequency_pass"]);self.assertLess(q["spatial_relative_l1"],2e-12)
            self.assertLess(q["response_relative_closure"],2e-12);assert_array_equal(z["fine_complete"],True)
            assert_allclose(z["ppv"].sum((1,2)),z["profiles"])

    def test_native_new_product_parity(self):
        lib=os.environ.get("CHIANTI_M12124_LIBRARY")
        if not lib:self.skipTest("native library required")
        m,l,u,T=fixture();g=EnergyGrid(np.linspace(9.95,10.05,129));s,x=prepare(m,l,u,T,[1,0,0],g,.8)
        a=axial(m,s,x,[0,1,2],[0,1,2])
        b=axial(m,s,x,[0,1,2],[0,1,2],geometry_backend="native",library=lib)
        assert_allclose(line_ppv(a,"B",HC_EV_A/10.005)["known_ppv"],line_ppv(b,"B",HC_EV_A/10.005)["known_ppv"],rtol=2e-12,atol=0)
        d=np.array([1.,2.,3.]);d/=np.linalg.norm(d);sp,ext=prepare(m,l,u,T,d,g,.8)
        aa=sampled_spectral_map(LeafIndex(m),sp,ext,pixels=4,subsamples=2)
        bb=sampled_spectral_map(LeafIndex(m),sp,ext,pixels=4,subsamples=2,geometry_backend="native",library=lib)
        assert_allclose(aa["known_emergent"],bb["known_emergent"],rtol=2e-11,atol=0)
        assert_allclose(aa["material_volume_cm3"],bb["material_volume_cm3"],rtol=2e-11,atol=0)

if __name__=="__main__":unittest.main()
