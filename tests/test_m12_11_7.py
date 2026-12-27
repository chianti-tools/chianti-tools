"""Focused tests for the new native-scale integration, not an atomic rerun."""
import json,os,sys,tempfile,unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.amr_native_scale import stage_box,solve_native_box,_manifest,_load_shard,STAGE,SCHEMA
from chianti_tools.rt.amr_spatial_feedback import solve_spatial
from chianti_tools.rt.amr_batched_equilibrium import BatchedEquilibrium
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'qualification/amr'))
from qualify_m12_11_4 import manufactured

class Serial:
    rank=0;size=1
    def allgather(self,x):return [x]
    def allreduce(self,x):return x
    def gather(self,x,root=0):return [x]
    def Bcast(self,x,root=0):pass
    def Allreduce(self,x,y):y[:]=x

class NativeScale(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.p=Path(self.tmp.name)
        # One of eight coarse leaves replaced by its eight children.
        ix=np.array(list(np.ndindex(2,2,2)))[1:]
        self.mesh=LeafMesh(np.zeros(3),np.full(3,1e19),np.full(3,2),
            np.r_[np.zeros(7,int),np.ones(8,int)],np.vstack((ix,np.array(list(np.ndindex(2,2,2))))))
        self.t=np.full(15,1e4);self.n=np.linspace(.5,1.5,15);self.o=np.array([.013,.017,.021])*1e19
        self.stage= self.p/'stage'
        stage_box(self.stage,self.mesh,self.t,self.n,self.o,identity={'fixture':True},chunk_rows=4)
    def tearDown(self):self.tmp.cleanup()
    def test_stage_integrity_and_partition(self):
        m=_manifest(self.stage/'STAGE.json',STAGE)
        self.assertEqual([x['range'] for x in m['shards']],[[0,4],[4,8],[8,12],[12,15]])
        p=self.stage/m['shards'][0]['file']
        with p.open('ab') as f:f.write(b'x')
        with self.assertRaises(ValueError):_load_shard(self.stage,m['shards'][0])
        m['rows']+=1;(self.stage/'STAGE.json').write_text(json.dumps(m))
        with self.assertRaises(ValueError):_manifest(self.stage/'STAGE.json',STAGE)
    def test_reject_holes_and_existing(self):
        mesh=LeafMesh(np.zeros(3),np.ones(3),np.full(3,2),np.array([0]),np.array([[0,0,0]]),allow_holes=True)
        with self.assertRaises(ValueError):stage_box(self.p/'bad',mesh,[1.],[1.],[0.,0.,0.],identity={})
        with self.assertRaises(FileExistsError):stage_box(self.stage,self.mesh,self.t,self.n,self.o,identity={})
    def solver(self):
        lib=os.environ.get('CHIANTI_M12117_LIBRARY')
        if not lib:self.skipTest('set CHIANTI_M12117_LIBRARY to built native library')
        table,ab,keys,s,g,j,q,e,ident=manufactured()
        solver=BatchedEquilibrium(table,ab,keys,library=lib,batch_rows=4)
        return solver,s,g,j,q,e,1e19,ident
    def execute(self,name,**kwargs):
        *ctx,ident=self.solver()
        return solve_native_box(Serial(),self.stage,*ctx,self.p/name,identity=ident,target_batch=3,group_tile=2,max_segments=1000,**kwargs)
    def read(self,name):
        p=self.p/name;m=_manifest(p/'CHECKPOINT.json',SCHEMA);d=[_load_shard(p,s) for s in m['shards']]
        return {k:np.concatenate([x[k] for x in d]) for k in d[0]}
    def test_reference_parity_and_restart(self):
        *ctx,ident=self.solver()
        old=solve_spatial(Serial(),self.mesh,self.o,self.t,self.n,*ctx,self.p/'old',identity=ident,target_batch=3,group_tile=2,max_segments=1000)
        new=self.execute('new');self.assertEqual(old['status'],new['status']);self.assertEqual(new['status'],'CONVERGED')
        self.assertEqual(old['total_segments'],new['total_segments'])
        d=self.read('new')
        with np.load(self.p/'old/rank-000000.npz') as ref:
            for k in d:
                np.testing.assert_allclose(d[k],ref[k],rtol=1e-9,atol=2e-8 if k=='fractions' else 0)
        pa=self.execute('pause',stop_after=3,checkpoint_every=2);self.assertEqual(pa['status'],'PAUSED')
        self.assertTrue((self.p/'pause/iteration-000002/CHECKPOINT.json').exists())
        re=self.execute('resume',resume=self.p/'pause/iteration-000002');self.assertEqual(re['status'],'CONVERGED')
        for k,v in self.read('resume').items():np.testing.assert_allclose(v,d[k],rtol=1e-9,atol=2e-8 if k=='fractions' else 0)
        p=self.p/'pause/chunk-00000000.npz'
        with p.open('ab') as f:f.write(b'x')
        with self.assertRaisesRegex(RuntimeError,'shard integrity'):self.execute('corrupt',resume=self.p/'pause')
    def test_budgets(self):
        with self.assertRaises(MemoryError):self.execute('tiny',max_work_bytes=1)
        with self.assertRaisesRegex(RuntimeError,'cache disk budget'):self.execute('disk',max_cache_bytes=1)
    def test_native_hdf_stage(self):
        try:import h5py
        except ImportError:self.skipTest('optional h5py absent; raw BHW stage workstation gate')
        from qualify_m12_11_7 import native
        from chianti_tools.rt.amr_ownership import DTYPE,sha256_file
        from argparse import Namespace
        mesh=self.mesh;z=np.zeros(mesh.nleaf,DTYPE)
        z['source_center_cm']=mesh.centers_cm;z['source_width_cm']=mesh.widths_cm;z['source_volume_cm3']=mesh.volume_cm3
        z['level']=mesh.levels;z['grid_id']=mesh.ids;z['temperature_K']=self.t;z['density_g_cm3']=self.n
        pixel=2.5e18;ix=np.floor(mesh.centers_cm/pixel).astype(int)
        z['voxel_id']=(ix[:,0]*4+ix[:,1])*4+ix[:,2];z['voxel_center_cm']=(ix+.5)*pixel
        p=self.p/'input';p.mkdir();snap=self.p/'snapshot'
        with h5py.File(snap,'w') as f:
            f.create_dataset('members',data=z)
            attrs=dict(schema_version=2,complete=True,assignment='source cell center; one row per active cell',
                volume_semantics='full source-cell volume, not voxel overlap',voxel_order='C: id = (ix * Ny + iy) * Nz + iz',
                source_cell_count=len(z),shape_xyz=[4,4,4],left_edge_cm=[0.,0.,0.],radial_origin_cm=[0.,0.,0.],
                bulk_velocity_km_s=[0.,0.,0.],pixel_size_cm=pixel,assumptions=json.dumps(dict(mu=.6,hydrogen_mass_fraction=.7)),
                time_s=0.,source_mass_g=1.,assigned_mass_g=1.)
            for k,v in attrs.items():f.attrs[k]=v
        (p/'prepared.json').write_text(json.dumps({'snapshot_sha256':sha256_file(snap),'composition':{'mass_per_hydrogen_g':1.}}))
        a=Namespace(snapshot=snap,inputs=p,start=[0,0,0],shape=[1,1,1],scan_rows=3,max_leaves=8,chunk_rows=2,out=self.p/'native')
        native(a);m=_manifest(a.out/'STAGE.json',STAGE);self.assertEqual(m['rows'],8);self.assertEqual(m['levels'],[1])
        d=[_load_shard(a.out,sh) for sh in m['shards']];ids=np.concatenate([v['ids'] for v in d]);raw=np.concatenate([v['native'] for v in d])
        np.testing.assert_array_equal(raw,z[ids]);a.max_leaves=7;a.out=self.p/'overcap'
        with self.assertRaises(MemoryError):native(a)

if __name__=='__main__':unittest.main()
