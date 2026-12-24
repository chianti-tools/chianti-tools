"""Manufactured recovery tests; no physical atomic-database claims."""
from pathlib import Path
import importlib.util
import unittest
import tempfile
import hashlib
import json
import sys
from unittest.mock import patch, Mock
from types import SimpleNamespace
import numpy as np

p=Path(__file__).resolve().parents[1]/"examples/bhw_uniform64/extended_coverage.py"
sys.path.insert(0,str(p.parent))
spec=importlib.util.spec_from_file_location("bhw_extended_coverage",p)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)


class ExtendedCoverageTests(unittest.TestCase):
    def test_ppv_cli_help(self):
        import subprocess
        import os
        env = dict(os.environ, PYTHONPATH=str(p.parents[2] / "src"),
                   CHIANTI_TOOLS_NO_PROMPT="1", MPLBACKEND="Agg")
        result = subprocess.run([sys.executable, str(p.with_name("plot_extended_ppv.py")),
                                 "--help"], env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("default auto 99.9%", result.stdout)
        self.assertIn("--profiles-only", result.stdout)
        self.assertIn("--mpi", result.stdout)

    def test_temperature_continuation_low_interior_high(self):
        t=np.array([1.,100.,200.,1e4,1e15])
        np.testing.assert_array_equal(m.nearest_nodes(t,[100.,200.,1e4],[2.,np.nan,8.]),[2.,2.,2.,8.,8.])

    def test_missing_atomic_data_not_zero(self):
        self.assertTrue(np.isnan(m.nearest_nodes([1.,1e15],[100.],[np.nan])).all())
        self.assertTrue(np.isnan(m.nearest_nodes([1.,1e15],[100.],[0.])).all())
        with self.assertRaises(ValueError):m.nearest_nodes([0.],[100.],[2.])

    def test_cie_endpoint_charge_conservation(self):
        cie=SimpleNamespace(logt=np.array([4.,9.]),frac=np.array([[.9,.1],[.1,.9]]),
                            weights=np.array([0.,1.]),layout=SimpleNamespace(offsets=[0,2]))
        t=np.array([1e3,1e6,1e12]); orig=t.copy()
        f,ne=m.conditional_cie(cie,t,np.ones(3)*2)
        np.testing.assert_allclose(f.sum(1),1)
        np.testing.assert_allclose(ne,[.2,.84,1.8])
        np.testing.assert_array_equal(t,orig)

    def test_disjoint_strict_and_increment(self):
        known=np.array([[True,False],[False,False]])
        p,q=m.missing_only(known,np.array([[42.,3.],[np.nan,0.]]),np.ones((2,2),bool))
        np.testing.assert_array_equal(p,[[0.,3.],[0.,0.]])
        np.testing.assert_array_equal(q,[[False,True],[False,True]])
        a=np.zeros((2,2));v=a.copy()
        m.accumulate(a,v,np.array([0,0]),np.array([2.,5.]),p,q)
        np.testing.assert_array_equal(a,[[0.,3.],[0.,0.]])
        np.testing.assert_array_equal(v,[[0.,7.],[0.,0.]])

    def test_recovery_all_positive_temperatures_and_density_mask(self):
        from chianti_tools.rt.bhw_hydrogenic_emission import LINES
        from chianti_tools.rt.state import IonLayout
        layout=IonLayout((1,2,16))
        series={f"Z{z}/A/RR/{u}-{l}":SimpleNamespace(
            temperature=np.array([1e4,1e8]),coefficient=np.array([3.,1.]),
            status=np.array([1,2])) for _,z,u,l in LINES}
        refresh=SimpleNamespace(ions=[(6,2,16,15,None)],
            tables=[SimpleNamespace(label="SXVI",bounds=None)],rr={})
        model=SimpleNamespace(b=SimpleNamespace(lay=layout,ab=np.array([1.,.1,.01])),
            names=list(range(33)),groups=[],table=SimpleNamespace(series=series),ext={},refresh=refresh)
        r=m.Recovery(model,(np.array([1e5,1e8]),np.array([[2.,1.],[4.,2.]])))
        f=np.zeros((3,layout.nstages))
        for z,q in [(1,1),(2,2),(16,15)]:f[:,layout.stage_index(z,q)]=1.
        known=np.zeros((3,33),bool);known[0,21]=True
        p,ok=r.evaluate(np.array([1e2,1e12,1e12]),np.ones(3),
                        np.array([1.,1.,101.]),f,np.ones(3),known)
        self.assertTrue(ok[:2,9:15].all())
        self.assertFalse(ok[2].any())
        self.assertFalse(ok[0,21])
        self.assertTrue(ok[:2,22].all())
        self.assertAlmostEqual(p[1,21],.04)
        # Manufactured source-domain table overrides nearest fallback only
        # in a positive interpolated interval, while density still gates.
        r.source_nodes={"SXVI":(np.array([1e5,1e7]),np.array([[10.,10.],[40.,40.]]))}
        p,ok=r.evaluate(np.array([1e6,1e12,1e6]),np.ones(3),np.array([1.,1.,101.]),
                        f,np.ones(3),np.zeros((3,33),bool))
        self.assertAlmostEqual(p[0,21],.2)
        self.assertAlmostEqual(p[1,21],.04)
        self.assertTrue(r.last_source[0,21])
        self.assertFalse(r.last_source[1,21])
        self.assertFalse(ok[2,21])

    def test_approximate_mapped_coverage(self):
        from chianti_tools.rt.bhw_hybrid_emission import maps
        spatial=np.tile(np.arange(3,dtype=float),(3,1))
        strict=np.array([1.,0.,0.,0.,0.,0.,0.,0.])
        sv=np.array([1.,0.,0.,0.,0.,0.,0.,0.])
        extra=np.array([0.,2.,0.,0.,0.,0.,0.,0.])
        ev=np.array([0.,1.,0.,0.,0.,0.,0.,0.])
        z=maps(strict+extra,sv+ev,spatial,0)
        self.assertAlmostEqual(np.nansum(z['x']['pixel_known_power']),3.)
        self.assertAlmostEqual(np.sum(z['x']['known_geometric_fraction']),1.)
        self.assertTrue(np.isnan(z['x']['intrinsic_intensity']).any())


    def test_hot_population_uses_prepared_row_proof(self):
        prepared={"records":[{"start":0,"stop":4,"rows_sha256":"native-row-hash"}]}
        illuminated={"records":[{"start":0,"stop":4,"field_sha256":"radiation-field-hash"}]}
        driver=Mock()
        path=Path("chunk-000000.npz")
        m.load_hot_population(driver,path,"run",prepared,illuminated,0)
        driver.load_checkpoint.assert_called_once_with(path,"run","native-row-hash")
        illuminated["records"][0]["stop"]=3
        with self.assertRaisesRegex(ValueError,"interval mismatch"):
            m.load_hot_population(driver,path,"run",prepared,illuminated,0)

    def test_restored_d5e6f_fe_audit_and_residual_policy(self):
        from extended_integration import ResidualPopulation
        from chianti_tools.rt.state import IonLayout
        layout=IonLayout((1,2,6,7,8,10,12,14,16,26))
        ab=np.r_[1.,np.full(9,1e-4)]
        f=np.zeros((2,layout.nstages));weights=np.zeros(layout.nstages)
        for j,(a,b) in enumerate(zip(layout.offsets[:-1],layout.offsets[1:])):
            f[:,b-1]=1;weights[a:b]=ab[j]*np.arange(b-a)
        cie=SimpleNamespace(layout=layout,bounds=(1e4,1e9),logt=np.array([4.,9.]),frac=f,weights=weights)
        q=ResidualPopulation(p.parents[2]/"atomic",cie,layout,ab)
        t=np.array([1e3,1e9,2e9,2e10]);fractions,ne=q.evaluate(t,np.ones(4))
        audit=q.audit()
        self.assertEqual(audit["approximate_complete_elements"],[1,2,6,7,8,10,12,14,16])
        self.assertEqual([i["lower_charge"] for i in audit["missing_links"]],[0,1,2,3,4,5,6,8,9])
        self.assertEqual(q.counts[2].tolist(),[1]*9+[0])
        self.assertEqual(q.counts[1].tolist(),[1]*9+[2])
        np.testing.assert_allclose(ne,fractions@weights)
        np.testing.assert_array_equal(fractions[2:,layout.offsets[-2]:],f[:,layout.offsets[-2]:])
        self.assertEqual(audit["physical_extended_links_qualified"],0)

    def test_source_domain_continuation_never_crosses_failed_nodes(self):
        from extended_integration import supported_interpolation
        a=supported_interpolation([1.,2.,3.,4.,8.,16.,32.],[2.,4.,8.,16.],[2.,4.,np.nan,16.])
        np.testing.assert_allclose(a,[np.nan,2.,3.,4.,np.nan,16.,np.nan],equal_nan=True)

    def test_pv_strip_orientation_and_nonuniform_normalization(self):
        from plot_extended_ppv import pv_density,velocity_limit
        cube=np.arange(1.,25.).reshape(2,3,4)
        spatial=[np.array([-2.,-1.,2.]),np.array([-3.,-2.,0.,3.])]
        edges=np.array([-100.,-20.,0.,10.,100.])
        a,slit=pv_density(cube,spatial,edges,0,1)
        np.testing.assert_allclose(a*np.diff(spatial[0])[:,None]*np.diff(edges),cube[:,1,:])
        self.assertEqual(slit,(-2.,0.))
        b,slit=pv_density(cube,spatial,edges,1)
        np.testing.assert_allclose(b*np.diff(spatial[1])[:,None]*np.diff(edges),cube.sum(0))
        self.assertEqual(slit,(-2.,2.))
        cv=np.ones((2,3));cv[0]=0
        cube[0]=0
        a,_=pv_density(cube,spatial,edges,0,coverage=cv)
        self.assertTrue(np.isnan(a[0]).all())
        self.assertEqual(velocity_limit(edges,cube.sum((0,1))),100.)

    @unittest.skipUnless(importlib.util.find_spec("mpi4py"), "MPI example dependency required")
    def test_execute_with_real_checkpoint_receipts_and_catalogs(self):
        """Exercise the complete postprocessor control flow, not just its maths.

        The external atomic and hydro readers return manufactured cells.
        The catalogs, checkpoint receipts, map reducer and final files use
        their actual production schemas and code paths.
        """
        from chianti_tools.rt import bhw_prepare as f, bhw_illumination as g
        from chianti_tools.rt import bhw_production_reader as reader
        with patch.object(sys,"path", [str(p.parent),*sys.path]):
            spec=importlib.util.spec_from_file_location("bhw_coverage_driver",p.parent/"run.py")
            d=importlib.util.module_from_spec(spec);spec.loader.exec_module(d)
            import line_coefficients
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp); strict=base/"strict"; strict.mkdir()
            for folder in ("warm_population","hot_population","warm_emitters","hot_emitters","maps","cubes","moments","profiles"):
                (strict/folder).mkdir()
            a=SimpleNamespace(inputs=base/"inputs",atomic_root=base/"atomic",
                chianti_root=base/"chianti",snapshot=base/"snapshot",
                no_plots=True,formats=["png"])
            for directory in (a.inputs,a.atomic_root,a.chianti_root):directory.mkdir()
            a.snapshot.write_bytes(b"synthetic")
            atomic=a.atomic_root/"RESTORED-DATA-SHA256.json"
            d.up.write_json(atomic,{"files":{}})
            ident=dict(inputs={},snapshot=d.sha(a.snapshot),atomic=d.sha(atomic),source={},
                       n=2,batch=8,portable=True)
            run=hashlib.sha256(json.dumps(ident,sort_keys=True).encode()).hexdigest()
            d.up.write_json(strict/"run.json",dict(identity=ident,run=run))
            bins={"all":{"cells":8}}
            F=dict(schema=f.SCHEMA,snapshot_sha256=ident["snapshot"],chunk_size=8,
                   metadata={"source_cell_count":8},geometry={"cells":8},
                   records=[dict(start=0,stop=8,bins=bins,rows_sha256="native-proof")])
            G=dict(schema=g.SCHEMA,snapshot_sha256=ident["snapshot"],
                   prepared_catalog_sha256=g.catalog_digest(json.loads(json.dumps(F,sort_keys=True))),
                   records=[dict(start=0,stop=8,bins=bins,field_sha256="radiation-proof")])
            d.up.write_json(a.inputs/"prepared.json",F)
            d.up.write_json(a.inputs/"illumination.json",G)
            flags=np.zeros(8,np.uint8);flags[-1]=2
            np.savez(strict/"uniform-64.npz",coarse_flags=flags)
            d.up.write_json(strict/"grid.json",dict(run=run,sha256=d.sha(strict/"uniform-64.npz")))
            warm=strict/"warm_population"/"chunk-000000.npz"
            inp=dict(ids=np.arange(8),states=np.array([[1e5,1.,1.]]),
                     solved_ids=np.array([0]),solve_flags=np.array([0,1,1,1,1,1,1,1]),
                     eligible_volume_cm3=np.ones(8))
            result=SimpleNamespace(fractions=np.array([[.5,.5]]),electron_density=np.array([.5]),
                                   cx_outside=0,cx_invalid=0)
            for key in d.up.FIELDS[2:]:setattr(result,key,np.zeros(1))
            d.up.commit(warm.parent,0,inp,dict(run=run,kind="warm_PIE"),result)
            hot=strict/"hot_population"/warm.name
            d.save_checkpoint(hot,dict(ids=np.array([1]),t=np.array([1e9]),nh=np.ones(1),
                ne=np.array([.5]),vol=np.ones(1),fractions=result.fractions),run,"native-proof")
            for phase,path,idx,T,known in (("warm",warm,0,1e5,True),("hot",hot,1,1e9,False)):
                d.save_checkpoint(strict/(phase+"_emitters")/path.name,
                    dict(ids=np.array([idx]),t=np.array([T]),vol=np.ones(1),
                         vel=np.zeros((1,3)),known=np.array([[known]])),run,d.sha(path))
            partition=np.zeros((8,5));partition[np.arange(8),[0,2,1,3,3,3,3,4]]=1.
            cv=np.zeros(8);cv[1]=1.
            index=strict/"emitter_index.npz"
            d.save_checkpoint(index,dict(partition_volume_cm3=partition,partition_count=partition.astype(int),
                hot_CIE_volume_cm3=cv,hot_CIE_ids=np.array([1])),run,"all committed emitter checkpoints")
            emitter_sha=d.sha(index)
            d.up.write_json(strict/"REPORT.json",dict(run=run,line_set="advanced33",
                approximate_contributions_included=False,emitter_index_sha256=emitter_sha))
            power=np.zeros((2,8));power[0,0]=1.
            d.save_checkpoint(strict/"maps"/"test.npz",
                dict(power_erg_s=power,known_volume_cm3=power.copy(),
                     edges_cm=np.tile(np.arange(3,dtype=float),(3,1))),run,emitter_sha)
            emit={}
            for phase,idx,T,known in (("warm_PIE",0,1e5,True),("hot_CIE",1,1e9,False)):
                for k,v in dict(ids=np.array([idx]),t=np.array([T]),vol=np.ones(1),vel=np.zeros((1,3)),
                                power=np.array([[float(known)]]),known=np.array([[known]])).items():
                    emit[phase+"_"+k]=v
            d.line_products(strict,emit,"test",0,1.,np.tile(np.arange(3,dtype=float),(3,1)),
                            d.velocity.velocity_edges(),run,n=2,emitter_sha=emitter_sha)
            d.save_checkpoint(strict/"selected_line_spectrum.npz",dict(line_names=["test"],
                wavelength_A=np.array([1.]),combined_power_erg_s=np.array([1.])),run,emitter_sha)
            # Actual native phase selection: warm, supported hot, cold, four
            # above 1e10 K, and source intersection.
            t=np.array([1e5,1e9,1e3,1e11,1e11,1e11,1e11,1e5])
            cells=SimpleNamespace(temperature=t,cell_volume=np.ones(8),
                members={"source_center_cm":np.arange(8),"source_width_cm":np.ones(8),"velocity_km_s":np.zeros((8,3))})
            native=SimpleNamespace(illuminated=SimpleNamespace(prepared=SimpleNamespace(
                cells=cells,hydrogen_density_adopted=np.ones(8))))
            from chianti_tools.rt.state import IonLayout
            from extended_integration import data
            from extended_integration import ResidualPopulation
            import extended_integration
            layout=IonLayout((1,))
            atom=data.load(p.parents[2]/"atomic",confirm_private_approximate=True)
            cie=SimpleNamespace(logt=np.array([4.,10.]),bounds=(1e4,1e10),frac=np.array([[.9,.1],[.1,.9]]),
                weights=np.array([0.,1.]),layout=layout,
                support=lambda t:(t>=1e4)&(t<=1e10))
            model=SimpleNamespace(names=["test"],z=[1],cie=cie,
                evaluate=lambda T,nh,ne,frac,vol,hot:dict(power=np.full((len(T),1),3.),
                    known=np.ones((len(T),1),bool)))
            recovery=SimpleNamespace()
            def recover(t,nh,ne,frac,vol,known):
                recovery.last_source=np.zeros(known.shape,bool)
                return np.where(known,0.,2.),~known
            recovery.evaluate=recover
            comm=SimpleNamespace(rank=0,size=1,bcast=lambda x,root:x,Barrier=lambda:None,
                Reduce=lambda *args,**kw:None,reduce=lambda x,**kw:x)
            out=base/"extended"
            original={str(x.relative_to(strict)):d.sha(x) for x in strict.rglob("*") if x.is_file()}
            with patch.object(sys,"path",[str(p.parent),*sys.path]), \
                 patch.object(line_coefficients,"verify_xray"), \
                 patch.object(d,"verify_inputs",return_value={}), \
                 patch.object(d,"rates",return_value=SimpleNamespace(lay=layout,ab=np.ones(1))),patch.object(d,"Lines",return_value=model), \
                 patch.object(d,"domain_from",return_value=SimpleNamespace(row_ids=lambda x,w,n:x)), \
                 patch.object(d,"N",2),patch.object(d,"BATCH",8), \
                 patch.object(m,"sxvi_nodes",return_value=(np.array([1e5]),np.ones((1,2)))), \
                 patch.object(m,"Recovery",return_value=recovery), \
                 patch.object(extended_integration,"source_extension_nodes",return_value={}), \
                 patch.object(data,"load",return_value=atom), \
                 patch.object(reader,"iter_owned_native",return_value=iter([native])):
                m.execute(a,comm,d,strict,out)
            report=d.read_json(out/"REPORT.json")
            self.assertEqual(report["residual_cells"],5)
            self.assertTrue(report["ppv_regenerated"])
            self.assertEqual(len(report["extended_ppv_sha256"]),5)
            self.assertAlmostEqual(report["lines"][0]["cold_residual_power_erg_s"],3.)
            with np.load(out/"extended_velocity_profiles.npz") as z:
                np.testing.assert_allclose(z["combined_bin_power_erg_s"].sum(-1)+z["combined_tails_erg_s"].sum(-1)+z["unprofiled_power_erg_s"][:,:,1,None],18.)
            with np.load(out/"extended_selected_line_spectrum.npz") as z:
                np.testing.assert_array_equal(z["combined_power_erg_s"],[18.])
            self.assertAlmostEqual(report["lines"][0]["combined_geometric_fraction"],7/8)
            self.assertEqual(report["lines"][0]["fully_unavailable_bins"],1)
            with np.load(out/"maps"/"test.npz") as z:
                np.testing.assert_array_equal(z["combined_power_erg_s"],[1,2,3,3,3,3,3,0])
                np.testing.assert_array_equal(z["unavailable_volume_cm3"],[0,0,0,0,0,0,0,1])
            from plot_extended_ppv import plot_run
            plot_run(out,formats=("png",),dpi=40,slit_cells=1)
            for folder,stem in (("moments","test"),("pv","test_bulk"),("pv","test_thermal"),("profiles","test")):
                self.assertTrue((out/"figures"/"kinematics"/folder/(stem+".png")).is_file())
            self.assertEqual(original,{str(x.relative_to(strict)):d.sha(x)
                                      for x in strict.rglob("*") if x.is_file()})

if __name__=="__main__":unittest.main()
