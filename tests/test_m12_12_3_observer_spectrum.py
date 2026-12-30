"""Focused velocity/blending qualification; does not rerun M12.12.1/2."""
import unittest
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.special import ndtr
from chianti_tools.rt import (LeafMesh,LeafIndex,Ray,trace_ray,CellField,ObserverSources,
    ObserverExtinction,FixedIonicState,IonLayout,PlasmaState,AbsorptionTransition,DopplerLine,VoigtLine,
    SpectralExtinction,spectral_sources,bin_names,moving_bb_samples,refine_bb_grid,spectral_observer_ray as _ray_solver,
    spectral_observer_map as _map_solver,finite_window_ew)
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.amr_spectral import HC_EV_A,C_CM_S,H_EV_S,SIGMA_NU
from chianti_tools.rt.moving_absorption import thermal_width
from chianti_tools.rt.observer_transfer import FOURPI

def spectral_observer_ray(path,s,x,**kw):
    return _ray_solver(path,s,SpectralExtinction(s.groups,s.direction,x),**kw)
def spectral_observer_map(index,s,x,*a,**kw):
    return _map_solver(index,s,SpectralExtinction(s.groups,s.direction,x),*a,**kw)

def mesh():return LeafMesh.uniform([0,0,0],[2,1,1],[2,1,1])
def ray(m,sign=1):return trace_ray(LeafIndex(m),Ray([0 if sign==1 else 2,.5,.5],[sign,0,0],2))
def state(m):return FixedIonicState(m,PlasmaState(IonLayout((1,)),np.full(2,1e4),np.ones(2),[1.],[[1.,0.],[1.,0.]]),m.ids)
def build(m,g,velocity=None,powers=None,sign=1,cont=0.,ok=None,turb=0.,waves=(HC_EV_A/10,HC_EV_A/10.002)):
    l=ObserverSources(m,("A","B"),np.asarray(powers if powers is not None else [[FOURPI,2*FOURPI],[3*FOURPI,4*FOURPI]]),
               np.ones((2,2),bool) if ok is None else ok,"exclusive synthetic lines")
    f=ObserverSources(m,bin_names(g),np.broadcast_to(cont*np.diff(g.edges_eV),(2,len(g.edges_eV)-1)),np.ones((2,len(g.edges_eV)-1),bool),"synthetic continuum")
    v=np.zeros((2,3)) if velocity is None else np.asarray(velocity,float)
    return spectral_sources(l,g,[sign,0,0],v,m.ids,[1e4,1e4],[1.,1.],waves,f,turbulent_b_cm_s=turb,velocity_provenance="manufactured xyz")

def extinct(m,g,bf=0.,bb=0.,sc=0.,mask=None):
    fields=[CellField(m,np.broadcast_to(v,(2,len(g.edges_eV)-1)),mask if i==1 else None) for i,v in enumerate((bf,bb,sc))]
    return ObserverExtinction(*fields,("BF fixture","BB fixture","scattering-out fixture"))

def absorber(m,velocity=None,damping=0.,mask=None,lower=(.3,.4)):
    t=AbsorptionTransition(HC_EV_A/10,.4,2.,4.,"manufactured",1,0,1,2)
    l=DopplerLine(m,t,np.array(lower),np.zeros(2),np.full(2,2e6),
                  np.zeros((2,3)) if velocity is None else np.asarray(velocity),m.ids,mask)
    return VoigtLine(l,damping,1.,"manufactured explicit populations")

class SpectrumTest(unittest.TestCase):
    def test_gaussian_bins_tails_and_thermal_turbulence(self):
        m=mesh();g=EnergyGrid(np.linspace(9.999,10.001,21));s=build(m,g,turb=2e6)
        b=thermal_width(np.array([1e4]),1.,2e6)[0];sigma=10*b/C_CM_S/np.sqrt(2)
        a=(g.edges_eV-10)/sigma
        known=s.sources.known.reshape(2,3,-1)
        assert_allclose(known[0,0]/FOURPI,np.diff(ndtr(a)),rtol=1e-12)
        assert_allclose(s.tails[0,0]/FOURPI,[ndtr(a[0]),ndtr(-a[-1])])
        assert_allclose(known[:,:2].sum(2)+s.tails.sum(2),FOURPI*np.array([[1,2],[3,4]]))
        self.assertGreater(s.tails.sum(),0)

    def test_velocity_sign_and_line_identity(self):
        m=mesh();g=EnergyGrid(np.linspace(9.95,10.05,801));v=np.array([[3e7,0,0],[3e7,0,0]])
        for sign in (-1,1):
            s=build(m,g,v,sign=sign);r=spectral_observer_ray(ray(m,sign),s,extinct(m,g))
            x=r["known_emergent"][1];c=(g.edges_eV[1:]+g.edges_eV[:-1])/2
            assert_allclose(x[:2].sum(1),[4,6],rtol=1e-12)
            assert_allclose(x[0]@c/4,10*(1+sign*3e7/C_CM_S),atol=1e-7)
            assert_allclose(r["total"],x.sum(0),rtol=1e-14)
            self.assertEqual(r["components"],("A","B","continuum"))

    def test_blending_common_opacity_and_incident_once(self):
        m=mesh();g=EnergyGrid(np.linspace(9.97,10.03,301));s=build(m,g,cont=2.)
        x=extinct(m,g,bf=.1,bb=.2,sc=.3);inc=np.diff(g.edges_eV)*5
        r=spectral_observer_ray(ray(m),s,x,incident=inc)
        assert_allclose(r["known_emergent"][0].sum(0),inc*np.exp(-1.2))
        assert_array_equal(r["known_emergent"][0,:2],0)
        assert_allclose(r["known_emergent"]+r["internal_removed"].sum(1),r["intrinsic_known"],rtol=2e-12)
        assert_allclose(r["internal_removed"][:,1],2*r["internal_removed"][:,0])
        assert_allclose(r["internal_removed"][:,2],3*r["internal_removed"][:,0])
        # The blend is a linear sum through ONE shared extinction, not serial
        # multiplication of the two emissivity components.
        assert_allclose(r["total"],r["known_emergent"].sum((0,1)))

    def test_ordered_moving_emitter_and_screen(self):
        m=mesh();g=EnergyGrid(np.linspace(9.97,10.03,301));v=[[3e7,0,0],[0,0,0]]
        for sign in (1,-1):
            s=build(m,g,v,powers=[[FOURPI,0],[0,0]],sign=sign)
            x=extinct(m,g,bf=[[0],[2]])
            r=spectral_observer_ray(ray(m,sign),s,x,foreground_tau=np.broadcast_to([[1],[0],[0]],(3,300)))
            assert_allclose(r["total"].sum(),np.exp(-3 if sign==1 else -1),rtol=2e-12)

    def test_moving_bb_voigt_and_duplicate_ion_bound(self):
        m=mesh();st=state(m);v=np.array([[3e7,0,0],[-3e7,0,0]])
        line=absorber(m,v);e=EnergyGrid(np.linspace(9.95,10.05,1001))
        bb=moving_bb_samples(st,e,[line],[1,0,0]);mid=np.sqrt(e.edges_eV[:-1]*e.edges_eV[1:])
        c=10*(1+v[:,0]/C_CM_S);b=10*2e6/C_CM_S
        expect=np.array([.3,.4])[:,None]*.4*SIGMA_NU*H_EV_S/(np.sqrt(np.pi)*b)*np.exp(-((mid-c[:,None])/b)**2)
        assert_allclose(bb.values,expect,rtol=2e-10,atol=1e-26)
        rev=moving_bb_samples(st,e,[line],[-1,0,0]);self.assertLess(mid[np.argmax(rev.values[0])],10)
        with self.assertRaisesRegex(ValueError,"duplicate"):moving_bb_samples(st,e,[line,line],[1,0,0])
        with self.assertRaisesRegex(ValueError,"exceed"):moving_bb_samples(st,e,[absorber(m,lower=(2.,2.))],[1,0,0])
        voigt=moving_bb_samples(st,e,[absorber(m,v,1e11)],[1,0,0])
        self.assertGreater(voigt.values[0,0],bb.values[0,0])

    def test_refinement_and_finite_window_ew(self):
        m=mesh();st=state(m);line=absorber(m,damping=1e11)
        base=EnergyGrid(np.linspace(9.98,10.02,21))
        with self.assertRaisesRegex(ValueError,"unresolved"):moving_bb_samples(st,base,[line],[1,0,0])
        results=[]
        for k in (8,16,32):
            g=refine_bb_grid(st,base,[line],[1,0,0],samples_per_width=k)
            bb=moving_bb_samples(st,g,[line],[1,0,0]);bb=CellField(m,bb.values*1e15,bb.supported);x=ObserverExtinction(extinct(m,g).bound_free,bb,extinct(m,g).scattering_out,("zero","Voigt","zero"))
            s=build(m,g,powers=[[0,0],[0,0]])
            inc=np.diff(g.edges_eV);r=spectral_observer_ray(ray(m),s,x,incident=inc)
            ew=finite_window_ew(g,r["total"],inc);self.assertTrue(ew["complete"]);self.assertGreater(ew["ew_eV"],0)
            results.append(ew["ew_eV"])
        assert_allclose(results[-1],results[-2],rtol=.005)
        self.assertAlmostEqual(finite_window_ew(base,2*np.ones(20),np.ones(20))["ew_eV"],-.04)
        self.assertFalse(finite_window_ew(base,np.ones(20),np.zeros(20))["complete"])

    def test_unknown_velocity_source_and_opacity(self):
        m=mesh();g=EnergyGrid(np.linspace(9.95,10.05,301));s=build(m,g,[[np.nan,0,0],[0,0,0]])
        assert_allclose(s.unresolved[0],FOURPI*np.array([1,2]))
        self.assertFalse(s.line_complete[0].any())
        r=spectral_observer_ray(ray(m),s,extinct(m,g))
        self.assertTrue(np.isnan(r["total"]).all());self.assertGreater(r["total_known"].sum(),0)
        s=build(m,g);r=spectral_observer_ray(ray(m),s,extinct(m,g,mask=np.array([True,False])))
        self.assertTrue(np.isnan(r["total"]).all());assert_array_equal(r["total_known"],0.)

    def test_free_free_exact_bins_and_support(self):
        import tempfile,hashlib
        from pathlib import Path
        from chianti_tools.rt import free_free_groups
        from chianti_tools.rt.bhw_pie_emission import K_EV,FF_CONSTANT
        m=mesh();g=EnergyGrid([.01,.1,1.,2.]);st=FixedIonicState(m,PlasmaState(IonLayout((1,)),
            [2e4,2e8],[1.,1.],[1.],[[0.,1.],[0.,1.]]),m.ids)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"gffgu.dat"
            with p.open("w") as f:
                f.write("# fixture\n"*5)
                for u in np.logspace(-4,4,81):
                    for gamma in np.logspace(-4,4,41):f.write(f"{gamma:.16e} {u:.16e} 1\n")
            h=hashlib.sha256(p.read_bytes()).hexdigest()
            r=free_free_groups(st,g,p,h)
            kt=K_EV*2e4
            expect=FF_CONSTANT*np.sqrt(2e4)*(-np.diff(np.exp(-g.edges_eV/kt)))
            assert_allclose(r.known[0],expect,rtol=2e-12)
            assert_array_equal(r.complete[0],True);assert_array_equal(r.complete[1],False)
            assert_array_equal(r.known[1],0.)
            with self.assertRaisesRegex(ValueError,"Gaunt"):free_free_groups(st,g,p,"wrong")

    def test_all_33_line_tracers_preserve_identity(self):
        import json
        from pathlib import Path
        f=Path(__file__).resolve().parents[1]/"frozen-references/v0.6.12-M12.12.2/legacy64-REPORT.json"
        if (f.parents[1]).is_dir():
            old=json.loads(f.read_text());names=tuple(old["channels"][:33]);wave=HC_EV_A/np.array(old["energy_samples_eV"][:33])
        else:
            inventory=json.loads((f.parents[2]/"examples/bhw_uniform64/reference_inputs.json").read_text())["physical_input_metadata"]
            names=tuple(inventory["line_names"]);wave=np.asarray(inventory["wavelength_A"])
        self.assertEqual(len(names),33)
        m=mesh();g=EnergyGrid(np.geomspace(1.,10000.,201));power=FOURPI*np.arange(1,67,dtype=float).reshape(2,33)
        src=ObserverSources(m,names,power,np.ones((2,33),bool),"manufactured 33 distinct powers")
        cont=ObserverSources(m,bin_names(g),np.zeros((2,200)),np.ones((2,200),bool),"explicit zero continuum")
        v=np.array([[1e7,0.,0.],[-1e7,0.,0.]])
        s=spectral_sources(src,g,[1,0,0],v,m.ids,[1e4,1e4],np.ones(33),wave,cont,velocity_provenance="fixture")
        r=spectral_observer_ray(ray(m),s,extinct(m,g))
        self.assertEqual(r["components"][:-1],names)
        assert_allclose(r["known_emergent"][1,:-1].sum(1)+s.tails.sum((0,2))/FOURPI,power.sum(0)/FOURPI,rtol=2e-12)
        assert_allclose(r["total"],r["known_emergent"].sum((0,1)),rtol=2e-12)
        
    def test_native_velocity_authentication(self):
        import sys,tempfile
        from pathlib import Path
        from chianti_tools.rt.amr_native_scale import stage_box
        root=Path(__file__).resolve().parents[1]
        sys.path.insert(0,str(root/"examples/bhw_uniform64"))
        try:
            from observer_m12_12_3 import velocities
        finally:sys.path.pop(0)
        m=mesh();raw=np.zeros(2,dtype=[("velocity_km_s","f8",(3,)),("source_center_cm","f8",(3,))])
        raw["source_center_cm"]=m.centers_cm;raw["velocity_km_s"]=[[20,30,40],[-30,10,20]]
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"stage";stage_box(p,m,[1e4,1e4],[1,1],[.1,.1,.1],identity={"fixture":True},native=raw)
            v,prov=velocities("strong8",m,p)
            assert_array_equal(v,raw["velocity_km_s"]*1e5);self.assertIn("authenticated",prov)
            static,prov=velocities("legacy64",m,None);assert_array_equal(static,0);self.assertIn("static control",prov)
            f=p/"chunk-00000000.npz";f.write_bytes(f.read_bytes()+b"x")
            with self.assertRaisesRegex(ValueError,"integrity"):velocities("strong8",m,p)

    def test_native_window_adapter(self):
        import os,sys,tempfile,hashlib
        from pathlib import Path
        from types import SimpleNamespace
        lib=os.environ.get("CHIANTI_M12123_LIBRARY")
        if not lib:self.skipTest("set CHIANTI_M12123_LIBRARY to existing native library")
        root=Path(__file__).resolve().parents[1]
        sys.path.insert(0,str(root/"examples/bhw_uniform64"))
        try:
            from observer_m12_12_3 import window_run
        finally:
            sys.path.pop(0)
        m=LeafMesh.uniform([0,0,0],[2e17,1e17,1e17],[2,1,1])
        st=FixedIonicState(m,PlasmaState(IonLayout((1,)),[2e4,2e4],[1.,2.],[1.],
            [[.5,.5],[.4,.6]]),m.ids)
        g=EnergyGrid(np.linspace(13.8,14.2,129))
        v=np.array([[1e7,0,0],[-1e7,0,0]])
        src=ObserverSources(m,("A","B"),np.array([[1e-25,2e-25],[3e-25,4e-25]]),np.ones((2,2),bool),"manufactured")
        t=AbsorptionTransition(HC_EV_A/14,.4,2.,4.,"manufactured",1,0,1,2)
        dl=DopplerLine(m,t,[.3,.4],[0.,0.],[2e6,2e6],v,m.ids)
        bb=VoigtLine(dl,1e10,1.,"manufactured")
        with tempfile.TemporaryDirectory() as d:
            dr=Path(d);(dr/"continuum").mkdir();p=dr/"continuum/gffgu.dat"
            with p.open("w") as f:
                f.write("# fixture\n"*5)
                for u in np.logspace(-4,4,81):
                    for gamma in np.logspace(-4,4,41):f.write(f"{gamma:.16e} {u:.16e} 1\n")
            h=hashlib.sha256(p.read_bytes()).hexdigest()
            a=SimpleNamespace(atomic_root=root/"atomic",chianti_root=dr,library=lib,max_groups=2048,pixels=1,turbulent_b_km_s=3.)
            r,q=window_run(m,st,src,g,[HC_EV_A/14,HC_EV_A/14.003],[1.,1.],v,"manufactured",[bb],a,h,np.array([1.,0.,0.]))
            self.assertTrue(q["complete"]);self.assertTrue(q["ew"]["complete"])
            self.assertGreater(r["internal_removed"][1,0].sum(),0)
            self.assertGreater(r["internal_removed"][1,1].sum(),0)
            self.assertLess(q["max_relative_closure"],2e-12)
            # Native and reference geometry paths must integrate same tracers.
            gg=EnergyGrid(r["energy_edges_eV"]);s=ObserverSources(m,bin_names(gg),np.ones((2,len(gg.edges_eV)-1)),np.ones((2,len(gg.edges_eV)-1),bool),"fixture")
            sp=spectral_sources(src,gg,[1,0,0],v,m.ids,[2e4,2e4],[1.,1.],[HC_EV_A/14,HC_EV_A/14.003],s,velocity_provenance="fixture")
            x=ObserverExtinction.transparent(m,len(gg.edges_eV)-1)
            ref=spectral_observer_map(LeafIndex(m),sp,x,[0,1e17],[0,1e17],axis=0)
            native=spectral_observer_map(LeafIndex(m),sp,x,[0,1e17],[0,1e17],axis=0,geometry_backend="native",library=lib)
            assert_allclose(native["known_emergent"],ref["known_emergent"],rtol=2e-12,atol=0)
            with self.assertRaisesRegex(ValueError,"grid/direction"):
                _ray_solver(trace_ray(LeafIndex(m),Ray([0,5e16,5e16],[1,0,0],2e17)),sp,
                    SpectralExtinction(EnergyGrid(gg.edges_eV*1.01),[1,0,0],x))

    def test_map_and_common_path_component_closure(self):
        m=mesh();g=EnergyGrid(np.linspace(9.95,10.05,201));s=build(m,g,cont=2.,turb=1e6)
        rr=spectral_observer_ray(ray(m),s,extinct(m,g,bf=1.))
        mm=spectral_observer_map(LeafIndex(m),s,extinct(m,g,bf=1.),[0,.3,1],[0,.2,1],axis=0)
        assert_allclose(mm["known_emergent"].sum((0,1)),rr["known_emergent"],rtol=2e-12)
        assert_allclose(mm["total"].sum((0,1)),rr["total"],rtol=2e-12)
        with self.assertRaisesRegex(ValueError,"direction"):spectral_observer_ray(ray(m,-1),s,extinct(m,g))
        self.assertAlmostEqual(mm["material_volume_cm3"].sum(),2.)

if __name__=="__main__":unittest.main()
