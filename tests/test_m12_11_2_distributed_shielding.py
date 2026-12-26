"""Focused M12.11.2 numerical and guard tests; no atomic campaigns."""
import importlib.util
from pathlib import Path
import tempfile
import unittest
import json
import numpy as np
from chianti_tools.rt.amr_distributed_shielding import (
    spectral_tiles,cached_segments,_ordered,refine_resolved_parents,distributed_shielding,prepared_state_density)
from chianti_tools.rt.amr_rays import Ray
from chianti_tools.rt.amr_ownership import DTYPE,build_catalog,open_catalog,iter_owned_chunks
import hashlib

_spec=importlib.util.spec_from_file_location("m12112",Path(__file__).resolve().parents[1]/"qualification/amr/qualify_m12_11_2.py")
q=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(q)

class SerialComm:
    rank=0;size=1
    def bcast(self,value,root=0):return value
    def allgather(self,value):return [value]
    def gather(self,value,root=0):return [value]

class TestDistributedShielding(unittest.TestCase):
    def setUp(self):
        self.meta=dict(left_cm=[0]*3,right_cm=[1]*3,covered_finest_cells=2,domain_finest_cells=2)
        self.ray=Ray([0,.2,.3],[1,0,0],1.)
        self.entry=[(1,.5,1.,[4.,1.]),(0,0.,.5,[2.,0.])]
        self.sigma=np.array([[0.,1e-9,1.,1000.],[0.,2.,3.,4.]])
        self.q=np.array([1,2,3,4.]);self.e=self.q*17
    def tiles(self,entries=None,meta=None,group_tile=2):
        return list(spectral_tiles(self.entry if entries is None else entries,self.ray,
                    self.meta if meta is None else meta,self.sigma,self.q,self.e,group_tile=group_tile))
    def test_ordered_thick_thin_and_conservation(self):
        t=self.tiles()
        tau=np.concatenate([x["known_tau"] for x in t])
        out=np.concatenate([x["photon_out"] for x in t])
        absorb=np.concatenate([x["photon_absorbed"] for x in t])
        np.testing.assert_allclose(tau,[0,1+3e-9,4.5,3002.],rtol=2e-12)
        np.testing.assert_allclose(out,self.q*np.exp(-tau),rtol=2e-12)
        np.testing.assert_allclose(out+absorb,self.q,rtol=2e-12)
        self.assertEqual(t[0]["segment_ids"],[0,1])
    def test_tile_invariance(self):
        a=self.tiles(group_tile=1);b=self.tiles(group_tile=4)
        for k in ("known_tau","energy_out","photon_out","energy_absorbed","photon_absorbed"):
            np.testing.assert_allclose(np.concatenate([x[k] for x in a]),b[0][k],rtol=2e-12)
    def test_partial_unknown_not_transparent(self):
        m={**self.meta,"covered_finest_cells":1}
        t=self.tiles(entries=self.entry[:1],meta=m)
        self.assertFalse(t[0]["complete"])
        self.assertEqual(t[0]["unknown_length_cm"],.5)
        self.assertTrue(np.isnan(t[0]["photon_out"]).all())
        np.testing.assert_allclose(t[0]["known_column"],[2,.5])
    def test_complete_missing_rejected(self):
        with self.assertRaisesRegex(ValueError,"gap in complete"):
            self.tiles(entries=self.entry[:1])
    def test_overlap_and_duplicate_rejected(self):
        for e in [[(0,0,.7,[1.,1.]),(1,.5,1,[1.,1.])],
                  [(0,0,.5,[1.,1.]),(0,.5,1,[1.,1.])]]:
            with self.assertRaisesRegex(ValueError,"duplicate/overlapping"):
                self.tiles(entries=e)
    def test_invalid_opacity_rejected(self):
        with self.assertRaisesRegex(ValueError,"unsupported"):
            self.tiles(entries=[(0,0,1,[np.nan,0.])])
    def catalog(self,root):
        rows,ref=q.adaptive_fixture(4);p=root/"fixture.db"
        m=build_catalog(p,((i,rows[i:i+17]) for i in range(0,len(rows),17)),
            source_sha256=hashlib.sha256(rows.tobytes()).hexdigest(),left_cm=[0]*3,right_cm=[1]*3,
            root_shape=[4]*3,max_level=1,expected_rows=len(rows),batch_rows=17)
        return p,m,ref
    def test_packed_state_identity(self):
        from chianti_tools.rt.state import IonLayout,PlasmaState
        layout=IonLayout((1,2))
        state=PlasmaState(layout,[1e4],[10.],[1.,.1],[[.3,.7,.2,.3,.5]])
        ids=np.array([17])
        np.testing.assert_allclose(prepared_state_density(ids,(ids,state),layout),
                                   [[3,7,.2,.3,.5]])
        with self.assertRaisesRegex(ValueError,"identity/layout"):
            prepared_state_density(ids,(np.array([18]),state),layout)
    def test_actual_refinement(self):
        rows,r=q.adaptive_fixture(4)
        self.assertEqual(r["split"],32)
        self.assertEqual(len(rows),288)
        self.assertEqual(set(rows["level"]),{0,1})
        self.assertEqual(np.dot(rows["source_volume_cm3"],rows["density_g_cm3"]),3)
    def test_nonconservative_child_rejected(self):
        rows,_=q.adaptive_fixture(2)
        # choose a coarse leaf; construct octet around it with bad mass
        p=rows[rows["level"]==0][:1].copy();c=np.repeat(p[:,None],8,axis=1)
        off=np.array(list(np.ndindex(2,2,2)))
        c["source_center_cm"]+=(off[None,:,:]-.5)*p["source_width_cm"][:,None,:]/2
        c["source_width_cm"]/=2;c["source_volume_cm3"]/=8;c["level"]+=1
        c["density_g_cm3"]*=2
        with self.assertRaisesRegex(ValueError,"nonconservative"):
            refine_resolved_parents(p,c,[1.],split_budget=1)
    def test_cache_reuse_change_ray_and_corruption(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);p,m,_=self.catalog(root)
            cache=root/"cache";cache.mkdir()
            ch,ids,rows=next(iter_owned_chunks(p,m,0,1))
            a,u=cached_segments(cache,m,ch,ids,rows,(self.ray,));self.assertFalse(u)
            b,u=cached_segments(cache,m,ch,ids,rows,(self.ray,));self.assertTrue(u);self.assertEqual(a,b)
            f=next(cache.iterdir());obj=json.loads(f.read_text());obj["data"]["key"]="bad";f.write_text(json.dumps(obj))
            with self.assertRaisesRegex(ValueError,"cache identity"):
                cached_segments(cache,m,ch,ids,rows,(self.ray,))
            changed=Ray([0,.3,.3],[1,0,0],1.)
            _,u=cached_segments(cache,m,ch,ids,rows,(changed,));self.assertFalse(u)
    def test_collective_guards_and_provider_reuse(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);p,m,_=self.catalog(root)
            args=(SerialComm(),p,root/"cache",(self.ray,),q.provider,self.sigma,self.q,self.e)
            got=[]
            a=distributed_shielding(*args,lambda i,t:got.append(t),max_segments=64)
            self.assertGreater(a[0]["cache_built"],0)
            b=distributed_shielding(*args,lambda i,t:None,max_segments=64)
            self.assertEqual(b[0]["cache_reused"],a[0]["cache_built"])
            with self.assertRaises(MemoryError):
                distributed_shielding(*args,lambda i,t:None,max_work_bytes=1)
            with self.assertRaisesRegex(RuntimeError,"segment cap"):
                distributed_shielding(*args,lambda i,t:None,max_segments=1)

if __name__=="__main__":unittest.main()
