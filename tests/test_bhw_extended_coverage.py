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
spec=importlib.util.spec_from_file_location("bhw_extended_coverage",p)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)


class ExtendedCoverageTests(unittest.TestCase):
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
            for folder in ("warm_population","hot_population","warm_emitters","hot_emitters","maps"):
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
                         known=np.array([[known]])),run,d.sha(path))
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
            # Actual native phase selection: warm, supported hot, cold, four
            # above 1e10 K, and source intersection.
            t=np.array([1e5,1e9,1e3,1e11,1e11,1e11,1e11,1e5])
            cells=SimpleNamespace(temperature=t,cell_volume=np.ones(8),
                members={"source_center_cm":np.arange(8),"source_width_cm":np.ones(8)})
            native=SimpleNamespace(illuminated=SimpleNamespace(prepared=SimpleNamespace(
                cells=cells,hydrogen_density_adopted=np.ones(8))))
            cie=SimpleNamespace(logt=np.array([4.,10.]),frac=np.array([[.9,.1],[.1,.9]]),
                weights=np.array([0.,1.]),layout=SimpleNamespace(offsets=[0,2]),
                support=lambda t:(t>=1e4)&(t<=1e10))
            model=SimpleNamespace(names=["test"],cie=cie,
                evaluate=lambda T,nh,ne,frac,vol,hot:dict(power=np.full((len(T),1),3.),
                    known=np.ones((len(T),1),bool)))
            recovery=SimpleNamespace(evaluate=lambda t,nh,ne,frac,vol,known:
                (np.where(known,0.,2.),~known))
            comm=SimpleNamespace(rank=0,size=1,bcast=lambda x,root:x,Barrier=lambda:None,
                Reduce=lambda *args,**kw:None,reduce=lambda x,**kw:x)
            out=base/"extended"
            original={str(x.relative_to(strict)):d.sha(x) for x in strict.rglob("*") if x.is_file()}
            with patch.object(sys,"path",[str(p.parent),*sys.path]), \
                 patch.object(line_coefficients,"verify_xray"), \
                 patch.object(d,"verify_inputs",return_value={}), \
                 patch.object(d,"rates"),patch.object(d,"Lines",return_value=model), \
                 patch.object(d,"domain_from",return_value=SimpleNamespace(row_ids=lambda x,w,n:x)), \
                 patch.object(d,"N",2),patch.object(d,"BATCH",8), \
                 patch.object(m,"sxvi_nodes",return_value=(np.array([1e5]),np.ones((1,2)))), \
                 patch.object(m,"Recovery",return_value=recovery), \
                 patch.object(reader,"iter_owned_native",return_value=iter([native])):
                m.execute(a,comm,d,strict,out)
            report=d.read_json(out/"REPORT.json")
            self.assertEqual(report["residual_cells"],5)
            self.assertAlmostEqual(report["lines"][0]["combined_geometric_fraction"],7/8)
            self.assertEqual(report["lines"][0]["fully_unavailable_bins"],1)
            with np.load(out/"maps"/"test.npz") as z:
                np.testing.assert_array_equal(z["combined_power_erg_s"],[1,2,3,3,3,3,3,0])
                np.testing.assert_array_equal(z["unavailable_volume_cm3"],[0,0,0,0,0,0,0,1])
            self.assertEqual(original,{str(x.relative_to(strict)):d.sha(x)
                                      for x in strict.rglob("*") if x.is_file()})

if __name__=="__main__":unittest.main()
