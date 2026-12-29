import sys,unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/amr'))
import qualify_m12_14_5 as w
import qualify_m12_14_1 as q
class ResourceTests(unittest.TestCase):
    def setUp(self):
        self.idx=np.indices((16,)*3).reshape(3,-1).T;self.ids=np.arange(4096)+900
        self.T=np.full(4096,1e6);self.nh=np.ones(4096)
        j=np.flatnonzero(np.all(self.idx<8,axis=1));self.base=dict(ids=self.ids[j],indices=self.idx[j],temperature_K=self.T[j],hydrogen_density_cm3=self.nh[j])
    def test_forecast(self):
        f=w.forecast();self.assertEqual(f['max_new_rows'],3584);self.assertLess(f['forecast_seconds'],w.WALL);self.assertLess(f['forecast_rss_bytes'],w.RSS);self.assertFalse(f['larger_runs_authorized'])
    def test_reject_larger(self):
        for n in (512,8192,20447232):
            with self.assertRaises(ValueError):w.forecast(n)
    def test_frozen_stage(self):
        _,s=w.receipt();self.assertEqual(s['rows'],4096);self.assertEqual(len(s['shards']),64);self.assertEqual(s['root'],[16]*3)
    def test_overlap_permutation(self):
        p=np.random.default_rng(4).permutation(4096);i=w.select_overlap(self.ids[p],self.idx[p],self.T[p],self.nh[p],self.base)
        np.testing.assert_array_equal(self.ids[p][i],self.base['ids'])
    def test_missing_duplicate_and_changed(self):
        for case in range(4):
            ids=self.ids.copy();idx=self.idx.copy();T=self.T.copy();nh=self.nh.copy()
            if case==0:ids[0]=ids[1]
            if case==1:ids[0]=-1
            if case==2:idx[0],idx[1]=idx[1].copy(),idx[0].copy()
            if case==3:T[0]*=2
            with self.assertRaises(ValueError):w.select_overlap(ids,idx,T,nh,self.base)
    def test_projection_missing_support(self):
        p=np.ones((4096,33));c=np.ones_like(p,dtype=np.int8);p[0]=0;c[0]=0
        f,co,k,v=q.native_projection(self.idx,p,c,np.ones(4096),16)
        np.testing.assert_array_equal(f.sum((1,2)),np.full((3,33),4095))
        np.testing.assert_array_equal(k.sum((1,2)),np.full((3,33),4095))
        np.testing.assert_array_equal(v.sum((1,2)),np.full(3,4096))
if __name__=='__main__':unittest.main()
