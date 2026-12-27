"""Scoped direct observer gate, no new equilibrium or historical campaign."""
import os
import unittest
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from chianti_tools.rt import (LeafMesh, LeafIndex, Ray, trace_ray, CellField,
    ObserverSources, ObserverExtinction, observer_ray, observer_map,
    bound_free_samples, static_bb_samples, IonLayout, PlasmaState)
from chianti_tools.rt.amr_spectral import FixedIonicState, AbsorptionTransition, DopplerLine, HC_EV_A
from chianti_tools.rt.observer_transfer import FOURPI

LIB=os.environ.get("CHIANTI_M12122_LIBRARY")
ROOT=Path(__file__).resolve().parents[1]

def slab():
    return LeafMesh.uniform([0,0,0],[2,1,1],[2,1,1])

def path(m,sign=1):
    return trace_ray(LeafIndex(m),Ray([0 if sign==1 else 2,.5,.5],[sign,0,0],2))

def source(m,j,ok=None):
    j=np.broadcast_to(j,(m.nleaf,2))
    return ObserverSources(m,("CEL","FF"),FOURPI*j,np.ones(j.shape,bool) if ok is None else ok,"fixture")

def ext(m,bf=0,bb=0,sc=0,mask=None):
    fields=[CellField(m,np.broadcast_to(a,(m.nleaf,2)),mask if i==0 else None)
            for i,a in enumerate((bf,bb,sc))]
    return ObserverExtinction(*fields,("BF fixture","BB fixture","scatter-out fixture"))

def mixed():
    return LeafMesh([0,0,0],[2,1,1],[2,1,1],[0]+[1]*8,
                    [[0,0,0]]+[[x,y,z] for x in (2,3) for y in (0,1) for z in (0,1)])

class ObserverTest(unittest.TestCase):
    def test_analytic_slab_thin_thick(self):
        m=slab()
        for k in (0.,1e-12,1e-4,1.,30.,1000.):
            r=observer_ray(path(m),source(m,3),ext(m,bf=k),incident=[2,4])
            tau=2*k; phi=1 if tau==0 else -np.expm1(-tau)/tau
            assert_allclose(r["emergent"],[[2*np.exp(-tau),4*np.exp(-tau)],[6*phi]*2],rtol=2e-14)
            assert_allclose(r["internal_removed"].sum(1)+r["emergent"],r["intrinsic_known"],rtol=2e-14)

    def test_extinction_partition_and_source_function(self):
        m=slab();x=ext(m,bf=1,bb=2,sc=3)
        # Prescribed independent source function, not a scattering source.
        s=ObserverSources.from_source_function(x.bound_free,("CEL","FF"),np.full((2,2),4.),"specified S")
        r=observer_ray(path(m),s,x,incident=[2,4],foreground_tau=np.array([[.2,.4],[.4,.3],[.1,.2]]))
        expect=(4/6)*(-np.expm1(-12))*np.exp(-np.array([.7,.9]))
        assert_allclose(r["emergent"][1],expect)
        parts=r["internal_removed"]
        assert_allclose(parts[:,1],2*parts[:,0]);assert_allclose(parts[:,2],3*parts[:,0])
        assert_allclose(r["internal_removed"].sum(1)+r["foreground_removed"].sum(1)+r["emergent"],r["intrinsic_known"])

    def test_order_and_screen_once(self):
        m=slab();s=source(m,[[1,2],[0,0]])
        x=ext(m,bf=[[0,0],[4,4]])
        fg=np.array([[1,1],[0,0],[0,0]])
        assert_allclose(observer_ray(path(m),s,x,foreground_tau=fg)["emergent"][1],np.array([1,2])*np.exp(-5))
        assert_allclose(observer_ray(path(m,-1),s,x,foreground_tau=fg)["emergent"][1],np.array([1,2])*np.exp(-1))

    def test_partial_and_unknown(self):
        m=slab();s=source(m,[[2,2],[3,3]],[[False,True],[True,True]])
        r=observer_ray(path(m),s,ext(m,mask=[[True,False],[True,True]]),incident=[1,1])
        assert_allclose(r["known_emergent"],[[1,0],[5,3]])
        assert_array_equal(r["complete"],[[True,False],[False,False]])
        self.assertTrue(np.isnan(r["emergent"][1]).all())
        assert_allclose(r["missing_source_cm"],[1,0])
        assert_allclose(r["missing_extinction_cm"][0],[0,1])
        self.assertTrue(np.isnan(r["internal_removed"][1]).all())

    def test_unknown_foreground(self):
        m=slab();r=observer_ray(path(m),source(m,1),ext(m),
              foreground_tau=[[np.nan,0],[0,0],[0,0]],
              foreground_supported=[[False,True],[True,True],[True,True]])
        assert_allclose(r["known_emergent"][1],[0,2])
        self.assertTrue(np.isnan(r["emergent"][:,0]).all())

    def test_refinement_and_clipped_footprints(self):
        m=mixed(); s=source(m,np.arange(1,10)[:,None]); x=ext(m,bf=np.arange(9)[:,None]/4)
        for axis in (0,1,2):
            for sign in (-1,1):
                a,b=[j for j in range(3) if j!=axis]
                h=[-.1,m.domain_right_cm[a]*.41,m.domain_right_cm[a]+.1]
                v=[.1,m.domain_right_cm[b]*.37,m.domain_right_cm[b]+.1]
                r=observer_map(LeafIndex(m),s,x,h,v,axis=axis,sign=sign)
                q=observer_map(LeafIndex(m),s,x,[h[0],h[-1]],[v[0],v[-1]],axis=axis,sign=sign)
                assert_allclose(r["known_emergent"].sum((0,1)),q["known_emergent"].sum((0,1)),rtol=5e-14)
                assert_allclose(r["material_volume_cm3"].sum(),q["material_volume_cm3"].sum())
        # Equal material in split and unsplit slab must give identical result.
        a=LeafMesh.uniform([0,0,0],[2,1,1],[1,1,1])
        b=slab()
        for m in (a,b):
            rr=observer_map(LeafIndex(m),source(m,2),ext(m,bf=4),[0,1],[0,1],axis=0)
            assert_allclose(rr["emergent"][0,0,1],.5*(-np.expm1(-8)))

    def test_unresolved_opacity_and_vacuum(self):
        m=LeafMesh.uniform([0,0,0],[1,2,1],[1,2,1])
        r=observer_map(LeafIndex(m),source(m,0),ext(m,bf=[[0,0],[4,4]]),[0,2],[0,1],axis=0,incident=[1,1])
        assert_allclose(r["emergent"][0,0,0],1+np.exp(-4))
        m=LeafMesh([0,0,0],[2,1,1],[2,1,1],[0],[[0,0,0]],allow_holes=True)
        r=observer_map(LeafIndex(m),source(m,2),ext(m),[0,1],[0,1],axis=0)
        assert_allclose(r["material_volume_cm3"],1)
        assert_allclose(r["emergent"][0,0,1],2)

    def test_validations(self):
        m=mixed();s=source(m,1);x=ext(m)
        with self.assertRaises(ValueError): ObserverSources.from_power(m,m.ids[::-1],s.names,s.known,s.complete,"bad ID")
        with self.assertRaises(ValueError): observer_map(LeafIndex(m),s,x,[0,2],[0,1],max_subrays=1)
        with self.assertRaises(ValueError): observer_map(LeafIndex(m),s,x,[0,2],[0,1],max_output_bytes=1)
        with self.assertRaises(ValueError): observer_ray(path(slab()),s,x)

    def test_analytic_static_bb_and_ion_bound(self):
        m=slab();state=FixedIonicState(m,PlasmaState(IonLayout((1,)),[1e4]*2,[1]*2,[1.],[[.8,.2]]*2),m.ids)
        t=AbsorptionTransition(1215.67,.416,2,6,"explicit fixture",1,0,1,2)
        def line(lower,vel=0):
            return DopplerLine(m,t,np.full(2,lower),np.zeros(2),np.full(2,2e6),np.full((2,3),vel),m.ids)
        e0=HC_EV_A/t.wavelength_A
        op=static_bb_samples(state,[e0,e0*(1+2e6/2.99792458e10)],[line(.5)])
        from chianti_tools.rt.amr_spectral import SIGMA_NU,H_EV_S
        expect=.5*t.f_lu*SIGMA_NU*H_EV_S/(np.sqrt(np.pi)*e0*2e6/2.99792458e10)
        assert_allclose(op.values[:,0],expect)
        assert_allclose(op.values[:,1],expect/np.e,rtol=1e-10)
        x=ext(m);r=observer_ray(path(m),source(m,1),ObserverExtinction(x.bound_free,op,x.scattering_out,("off","fixture","off")))
        self.assertTrue(np.all(r["internal_removed"][1,1]>0))
        for lines in ([line(.9)],[line(.5,1)],[line(.5),line(.5)]):
            with self.assertRaises(ValueError):static_bb_samples(state,[e0],lines)

    def test_intrinsic_bridge_preserves_partial_no_double_count(self):
        from chianti_tools.rt import intrinsic_observer_sources
        m=slab()
        power=np.ones((2,33));code=np.ones((2,33),int)
        power[0,0]=0;code[0,0]=0
        ff=np.array([[2.,3.,4.],[0.,5.,6.]])
        fc=np.array([[1,2,1],[0,1,1]])
        s=intrinsic_observer_sources(m,m.ids,[f"L{k}" for k in range(33)],power,code,
                                     ["optical","UV","X"],ff,fc,provenance="fixture")
        self.assertEqual(len(s.names),36)
        r=observer_map(LeafIndex(m),s,ObserverExtinction.transparent(m,36),[0,1],[0,1],axis=0)
        assert_allclose(r["known_emergent"][0,0,1]*FOURPI,np.r_[power.sum(0),ff.sum(0)])
        self.assertFalse(r["complete"][0,0,1,0])
        self.assertFalse(r["complete"][0,0,1,33])
        self.assertFalse(r["complete"][0,0,1,34])
        self.assertTrue(r["complete"][0,0,1,35])
        with self.assertRaises(ValueError):
            intrinsic_observer_sources(m,m.ids,[f"L{k}" for k in range(33)],power+1,code,
                                       ["optical","UV","X"],ff,fc,provenance="fixture")

    @unittest.skipUnless(LIB,"set CHIANTI_M12122_LIBRARY")
    def test_manufactured_adapter_end_to_end(self):
        import sys,tempfile,json
        from unittest.mock import patch
        from chianti_tools.rt.amr_native_scale import stage_box
        from chianti_tools.rt.amr_batched_equilibrium import _write_npz
        sys.path.insert(0,str(ROOT/"examples/bhw_uniform64"))
        sys.path.insert(0,str(ROOT/"qualification/amr"))
        try:
            import observer_m12_12_2 as driver
            import qualify_m12_12_2 as audit
            with tempfile.TemporaryDirectory() as td:
                temp=Path(td);f=temp/"mock-freeze";f.mkdir()
                waves=np.linspace(123.,1200.,33)
                names=[f"L{k}" for k in range(33)];bands=["optical","UV","X"]
                edges=[[1.5,3.1],[3.1,13.6],[100,10000]]
                for run in ("legacy64","strong8"):
                    side=4 if run=="legacy64" else 8
                    m=LeafMesh.uniform([0,0,0],[4,4,4],[side]*3);n=m.nleaf
                    t=np.full(n,1e4);nh=np.full(n,1e17)
                    intrinsic=temp/run;intrinsic.mkdir()
                    if run=="legacy64":
                        box=temp/"box.npz"
                        _write_npz(box,dict(ids=m.ids,levels=m.levels,indices=m.indices,
                            left=m.domain_left_cm,right=m.domain_right_cm,root=m.root_shape,T=t,nh=nh))
                        geometry=box;geoargs=["--box",str(box)]
                    else:
                        stage=temp/"stage"
                        stage_box(stage,m,t,nh,[0,0,0],identity={"manufactured":True},chunk_rows=32)
                        geometry=stage/"STAGE.json";geoargs=["--stage",str(stage)]
                    powers=np.ones((n,33));ff=np.ones((n,3))*2
                    fraction=np.broadcast_to([.6,.4],(n,2))
                    records=[]
                    for i,start in enumerate(range(0,n,64)):
                        sl=slice(start,start+64);z=intrinsic/f"chunk-{i:08d}.npz"
                        _write_npz(z,dict(ids=m.ids[sl],volume_cm3=m.volume_cm3[sl],mass_g=np.ones(64),
                            temperature_K=t[sl],hydrogen_density_cm3=nh[sl],electron_density_cm3=nh[sl]*.4,
                            fractions=fraction[sl],ion_density_cm3=nh[sl,None]*fraction[sl],atomic_numbers=np.array([1]),
                            abundance_per_H=np.array([1.]),line_names=np.array(names),wavelength_A=waves,
                            band_names=np.array(bands),band_edges_eV=np.array(edges),line_power_erg_s=powers[sl],
                            line_code=np.ones((64,33),int),free_free_power_erg_s=ff[sl],free_free_code=np.ones((64,3),int)))
                        records.append(dict(file=z.name,rows=64,sha256=driver.sha(z)))
                    report=dict(accepted_run=run,status="PASS_M12121_INTRINSIC",rows=n,
                        geometry_receipt_sha256=driver.sha(geometry),volume_cm3=float(m.volume_cm3.sum()),
                        mass_g=float(n),line_names=names,band_names=bands,band_edges_eV=edges,
                        shards=records,
                        totals=dict(line_power_erg_s=powers.sum(0).tolist(),free_free_power_erg_s=ff.sum(0).tolist()))
                    raw=json.dumps(report).encode()
                    (intrinsic/"REPORT.json").write_bytes(raw)
                    (f/(("legacy64" if run=="legacy64" else "native512")+"-REPORT.json")).write_bytes(raw)
                    out=temp/(run+"-observer")
                    args=["observer","--accepted-run",run,"--intrinsic",str(intrinsic),"--atomic-root",str(ROOT/"atomic"),
                          "--library",LIB,"--out-dir",str(out),"--pixels","2","--grey-continuum",*geoargs]
                    with patch.object(driver,"F",f),patch.object(driver,"manifest",return_value={"physical_input_metadata":{"wavelength_A":waves}}),patch.object(sys,"argv",args):
                        driver.main()
                        q=json.loads((out/"REPORT.json").read_text())
                        self.assertEqual(len(q["views"]),6)
                        self.assertEqual(q["status"],"PASS_M12122_DIRECT_OBSERVER")
                        with patch.object(audit,"F",f):
                            self.assertEqual(audit.audit(out,run)["views"],6)
                        z.write_bytes(z.read_bytes()+b"tamper")
                        with self.assertRaisesRegex(ValueError,"shard SHA"):
                            driver.accepted_inputs(run,intrinsic,box=box if run=="legacy64" else None,stage=stage if run=="strong8" else None)
        finally:
            sys.path.pop(0)
            sys.path.pop(0)

    @unittest.skipUnless(LIB,"set CHIANTI_M12122_LIBRARY")
    def test_native_geometry_parity_and_pinned_bf(self):
        m=mixed();s=source(m,np.arange(1,10)[:,None])
        state=FixedIonicState(m,PlasmaState(IonLayout((1,)),[1e4]*9,[1e17]*9,[1.],[[1.,0.]]*9),m.ids)
        bf=bound_free_samples(state,[20.,40.],ROOT/"atomic",library=LIB)
        self.assertTrue(np.all(bf.values>0))
        x=ext(m);x=ObserverExtinction(bf,x.bound_bound,x.scattering_out,("pinned V95","off","off"))
        for sign in (-1,1):
            r=observer_map(LeafIndex(m),s,x,[0,2],[0,1],axis=2,sign=sign)
            n=observer_map(LeafIndex(m),s,x,[0,2],[0,1],axis=2,sign=sign,geometry_backend="native",library=LIB)
            for k in ("known_emergent","internal_removed","material_volume_cm3","complete"):
                assert_allclose(r[k],n[k],rtol=1e-14,atol=0)
        # Independent direct fit at an explicit energy.
        from chianti_tools.rt.spectral import PhotoCrossSections
        sigma=PhotoCrossSections(ROOT/"atomic").evaluate(1,0,np.array([20.,40.]),model="subshell",library=LIB)[0]
        assert_allclose(bf.values,np.broadcast_to(1e17*sigma,(9,2)))

if __name__=="__main__":unittest.main()
