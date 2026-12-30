import csv, importlib.util, tempfile, unittest, zipfile
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('m12141',ROOT/'qualification/amr/qualify_m12_14_1.py')
q=importlib.util.module_from_spec(spec);spec.loader.exec_module(q)

class Suite(unittest.TestCase):
    def test_frozen_compact_33(self):
        if not (Path(__file__).resolve().parents[1]/"frozen-references").is_dir():
            self.skipTest("private frozen evidence not distributed")
        with tempfile.TemporaryDirectory(dir=ROOT) as td:
            out=Path(td); r=q.frozen_compact(out)
            self.assertEqual(r['status'],'PASS_M12141_COMPACT')
            self.assertEqual(r['ionizing_luminosity_erg_s'],1.567e45)
            self.assertFalse(r['raw_geometry_or_snapshot_checked'])
            self.assertAlmostEqual(r['a64_eligible_fraction'],1-8/32768,places=10)
            with (out/'production-33.csv').open() as f: rows=list(csv.DictReader(f))
            self.assertEqual(len(rows),33); self.assertEqual(len(set(x['line'] for x in rows)),33)
            self.assertEqual(q.sha(out/'production-33.csv'),r['table_sha256'])
            self.assertNotIn('native_to_global_ratio',rows[0])

    def fixture(self):
        # One refined parent, seven coarse parents; signed moment cancellation.
        parent=2; source=np.array([.25,.25,.25]); radius=.05
        l=np.zeros(3); r=np.ones(3)
        i=np.arange(8); v=np.full(8,1/8)
        mom=np.zeros((8,3,6))
        mom[:,1,0]=v; mom[:,1,1]=v*2; mom[:,1,2]=v*2e5; mom[:,1,3]=v*-1e5
        args=l,r,source,radius,parent
        base=(np.full(8,2),i,mom,np.arange(8)==0)
        fineids=q.flat(np.asarray(list(np.ndindex(2,2,2))),4)
        refined=(np.r_[np.full(7,2),np.full(8,4)],np.r_[i[1:],fineids],
                 np.concatenate([mom[1:],np.repeat(mom[:1]/8,8,axis=0)]),np.r_[np.zeros(7,bool),np.ones(8,bool)])
        return base,refined,args

    def test_matched_parent_partition(self):
        a,b,args=self.fixture()
        x,xm=q.parent_moments(*a,*args); y,ym=q.parent_moments(*b,*args)
        self.assertTrue(np.array_equal(xm,ym)); self.assertEqual(q.compare_parents(x,y),0)

    def test_mask_rejected(self):
        a,_,args=self.fixture(); m=a[3].copy();m[0]=False
        with self.assertRaisesRegex(ValueError,'mask'):q.parent_moments(*a[:3],m,*args)

    def test_overlap_gap_and_volume_rejected(self):
        a,b,args=self.fixture()
        with self.assertRaises(ValueError):q.parent_moments(*(x[:-1] for x in b),*args)
        ids=a[1].copy();ids[1]=ids[0]
        with self.assertRaises(ValueError):q.parent_moments(a[0],ids,a[2],a[3],*args)
        mom=a[2].copy();mom[0,1,0]*=2
        with self.assertRaisesRegex(ValueError,'volume'):q.parent_moments(a[0],a[1],mom,a[3],*args)
        # Fine leaf inside a retained coarse parent: overlap before coverage.
        ids=b[1].copy();ids[-1]=q.flat(np.array([[2,0,0]]),4)[0]
        with self.assertRaises(ValueError):q.parent_moments(b[0],ids,b[2],b[3],*args)

    def test_mismatched_parent_despite_global_total(self):
        a,_,args=self.fixture(); x,_=q.parent_moments(*a,*args); y=x.copy()
        y[1,1,1]*=1.5;y[2,1,1]*=.5
        np.testing.assert_allclose(x.sum(0),y.sum(0))
        with self.assertRaisesRegex(ValueError,'matched parent'):q.compare_parents(x,y)

    def test_native_33_conservative_projection(self):
        rng=np.random.default_rng(123); idx=np.asarray(list(np.ndindex(8,8,8))); order=rng.permutation(512)
        power=rng.random((512,33));code=np.ones((512,33),np.uint8);code[:20,1]=0;power[:20,1]=0
        v=np.full(512,2.)
        f,c,k,t=q.native_projection(idx[order],power[order],code[order],v[order],8)
        self.assertEqual(f.shape,(3,8,8,33));self.assertEqual(c.shape,(3,4,4,33))
        np.testing.assert_allclose(f.sum((1,2)),np.tile(power.sum(0),(3,1)))
        np.testing.assert_allclose(k.sum((1,2))[:,1],984)
        np.testing.assert_allclose(t.sum((1,2)),1024)

    def test_native_rejects_unknown_nonzero_and_duplicate(self):
        idx=np.asarray(list(np.ndindex(8,8,8)));p=np.ones((512,33));v=np.ones(512);c=np.ones_like(p,dtype=int)
        c[0,0]=0
        with self.assertRaisesRegex(ValueError,'support'):q.native_projection(idx,p,c,v,8)
        c[0,0]=1;idx[0]=idx[1]
        with self.assertRaisesRegex(ValueError,'partition'):q.native_projection(idx,p,c,v,8)

    def test_npz_limits_and_hash_fail_closed(self):
        with tempfile.TemporaryDirectory(dir=ROOT) as td:
            p=Path(td)/'a.npz';np.savez_compressed(p,x=np.zeros(1000))
            with self.assertRaisesRegex(ValueError,'budget'):q.bounded_npz(p,['x'],100)
            with self.assertRaisesRegex(ValueError,'fields'):q.bounded_npz(p,['y'],20000)
            with self.assertRaisesRegex(ValueError,'identity'):q.exact(p,'0'*64)
            self.assertEqual(q.bounded_npz(p,['x'],20000)['x'].shape,(1000,))

    def test_direct_field_attenuation_and_dilution(self):
        target=np.array([[1.,0.,0.],[2.,0.,0.]])
        tau=np.array([[0.,np.log(2)],[0.,np.log(2)]])
        p,e=q.direct_flux(tau,target,np.zeros(3),np.array([4*np.pi,4*np.pi]),np.array([8*np.pi,12*np.pi]))
        np.testing.assert_allclose(p,[[1,.5],[.25,.125]])
        np.testing.assert_allclose(e,[[2,1.5],[.5,.375]])
        with self.assertRaisesRegex(ValueError,'singularity'):q.direct_flux(tau,target,target[0],np.ones(2),np.ones(2))

    def test_partial_invalid_geometry(self):
        a,_,args=self.fixture()
        m=a[2].copy();m[1,0,0]=np.nan
        with self.assertRaises(ValueError):q.parent_moments(a[0],a[1],m,a[3],*args)

if __name__=='__main__':unittest.main()
