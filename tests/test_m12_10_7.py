"""Targeted native aligned-ray acceleration, not atomic requalification."""
import os,tempfile,unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.amr_native import build_ray_cache,SparseOpacity,iter_transport,locator_for_mesh
from chianti_tools.rt.bhw_adaptive_shielding import ray_columns
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.amr_pie import solve_amr_pie,PIEConvergenceError

ROOT=Path(__file__).resolve().parents[1]
LIB=Path(os.environ.get('CHIANTI_M12107_LIBRARY',ROOT/'src/chianti_tools/cpp/libctrt.so'))
def mixed_mesh():
    coarse=np.indices((2,2,2)).reshape(3,-1).T
    fine=np.indices((2,2,2)).reshape(3,-1).T
    return LeafMesh(np.array([-2.,-1.,-.5])*1e18,np.array([3.,2.,1.])*1e18,[2]*3,
        np.r_[np.zeros(7,int),np.ones(8,int)],np.r_[coarse[1:],fine])

class NativeAMR(unittest.TestCase):
    def setUp(self):
        self.m=mixed_mesh();self.loc=locator_for_mesh(self.m)
        self.lo=self.m.domain_left_cm;self.hi=self.m.domain_right_cm
        self.o=self.lo+(self.hi-self.lo)*np.array([.5,.5,.5])
        rng=np.random.default_rng(382)
        self.p=np.r_[self.lo+(self.hi-self.lo)*rng.random((70,3)),
                     [self.lo,self.hi,self.lo+(self.hi-self.lo)*np.array([.5,.5,0.])]]
        self.d=rng.random((self.m.nleaf,12));self.d[1]=0
        self.s=rng.random((12,45))*1e-19
        self.s[self.s<.4e-19]=0;self.s[4]=0;self.s[:,5]=0
    def cache(self,**kw):
        return build_ray_cache(self.loc,self.lo,self.hi,self.o,self.p,self.m.nleaf,library=LIB,**kw)
    def eval(self,c,**kw):
        parts=list(iter_transport(c,self.d,SparseOpacity.from_dense(self.s),library=LIB,**kw))
        return np.concatenate([x[1] for x in parts]),np.concatenate([x[2] for x in parts])
    def test_reference_columns_and_tau(self):
        c=self.cache();a,b=self.eval(c,batch_size=7)
        ref,err=ray_columns(self.loc,self.lo,self.hi,self.o,self.p,self.d,batch=8)
        np.testing.assert_allclose(a,ref,rtol=2e-12,atol=0)
        np.testing.assert_allclose(b,ref@self.s,rtol=2e-12,atol=0)
        self.assertLess(c.max_length_error,2e-12);self.assertTrue(np.all(b[:,5]==0))
    def test_thread_exactness(self):
        a=self.cache(threads=1);b=self.cache(threads=2)
        for k in ('offsets','rows','lengths_cm'):np.testing.assert_array_equal(getattr(a,k),getattr(b,k))
        for x,y in zip(self.eval(a,threads=1,batch_size=3),self.eval(b,threads=2,batch_size=7)):
            np.testing.assert_array_equal(x,y)
    def test_cache_receipt_and_corruption(self):
        with tempfile.TemporaryDirectory() as tmp:
            a=self.cache(cache_dir=tmp);b=self.cache(cache_dir=tmp)
            np.testing.assert_array_equal(a.lengths_cm,b.lengths_cm)
            file=Path(tmp)/(a.key+'.npz')
            with np.load(file) as z:payload={k:z[k] for k in z.files}
            payload['lengths'][0]*=.9;np.savez(file,**payload)
            with self.assertRaises(ValueError):self.cache(cache_dir=tmp)
    def test_key_changes_with_geometry(self):
        a=self.cache()
        b=build_ray_cache(self.loc,self.lo,self.hi,self.o,self.p[::-1],self.m.nleaf,library=LIB)
        self.assertNotEqual(a.key,b.key)
    def test_budgets(self):
        for kwargs in ({'max_cache_bytes':8},{'max_segments':1}):
            with self.assertRaises(ValueError):self.cache(**kwargs)
        with self.assertRaises(ValueError):self.eval(self.cache(),max_batch_bytes=8)
        a,b=self.eval(self.cache(),max_batch_bytes=8*(12+45+1)*2+8)
        self.assertEqual(a.shape,(len(self.p),12))
    def test_empty_rank_and_zero_opacity(self):
        c=build_ray_cache(self.loc,self.lo,self.hi,self.o,np.empty((0,3)),self.m.nleaf,library=LIB)
        self.assertEqual(c.nrays,0);self.assertEqual(list(iter_transport(c,self.d,SparseOpacity.from_dense(self.s),library=LIB)),[])
        a=self.cache();self.s[:]=0;_,b=self.eval(a);self.assertTrue(np.all(b==0))
    def test_degenerate_face_and_outside(self):
        for o,p in [(self.o,self.o[None,:]),(self.hi,self.hi[None,:]-[0.,1e17,1e17]),(self.o,self.hi[None,:]+1e18)]:
            with self.assertRaises(ValueError):build_ray_cache(self.loc,self.lo,self.hi,o,p,self.m.nleaf,library=LIB)
    def test_sparse_exact_storage(self):
        op=SparseOpacity.from_dense(self.s);restored=np.zeros_like(self.s)
        for i in range(op.nion):
            for j in range(op.ion_offsets[i],op.ion_offsets[i+1]):
                v=op.values[op.run_offsets[j]:op.run_offsets[j+1]];restored[i,op.starts[j]:op.starts[j]+len(v)]=v
        np.testing.assert_array_equal(restored,self.s)
    def test_coupled_native_and_restart(self):
        from test_m12_9_3 import fixture
        args=fixture(mesh=self.m)
        ref=solve_amr_pie(*args,library=LIB)
        with tempfile.TemporaryDirectory() as tmp:
            kw=dict(library=LIB,ray_backend='native_dyadic',ray_cache_dir=Path(tmp)/'cache')
            full=solve_amr_pie(*args,**kw)
            cp=Path(tmp)/'restart.npz'
            with self.assertRaises(PIEConvergenceError):solve_amr_pie(*args,**kw,checkpoint=cp,max_iterations=3)
            resume=solve_amr_pie(*args,**kw,checkpoint=cp,resume=True,threads=2)
            np.testing.assert_allclose(full.optical_depth,ref.optical_depth,rtol=2e-10,atol=1e-14)
            np.testing.assert_allclose(full.fixed_state.plasma.fractions,ref.fixed_state.plasma.fractions,rtol=2e-10,atol=1e-14)
            np.testing.assert_array_equal(full.fixed_state.plasma.fractions,resume.fixed_state.plasma.fractions)
            np.testing.assert_array_equal(full.optical_depth,resume.optical_depth)
            self.assertEqual(full.history,resume.history)
if __name__=='__main__':unittest.main()
