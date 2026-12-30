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
        if not (Path(__file__).resolve().parents[1]/"frozen-references").is_dir():
            self.skipTest("private frozen evidence not distributed")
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
    def test_rebuilt_identity_and_forecast(self):
        old='a'*64;new='b'*64
        self.assertEqual(w.binary_identity(old,old),'EXACT_ACCEPTED_BINARY')
        self.assertEqual(w.binary_identity(new,old,new),'REBUILT_BINARY_BRIDGE_REQUIRED')
        for req in (None,old,'wrong'):
            with self.assertRaises(ValueError):w.binary_identity(new,old,req)
        f=w.forecast(requalify=True);self.assertEqual(f['binary_bridge_rows'],64)
        self.assertEqual(f['max_evaluated_rows'],3648);self.assertLess(f['forecast_seconds'],w.WALL)
    def test_bridge_stratified_indices(self):
        take=w.bridge_indices(self.base);self.assertEqual(len(take),64)
        self.assertTrue(np.all(self.base['indices'][take]%2==0))
    def bridge_fixture(self):
        return dict(electron_density_cm3=np.ones(64),fractions=np.full((64,112),.01),
                    line_power_erg_s=np.ones((64,33)),line_code=np.ones((64,33),dtype=np.uint8),
                    photon_flux_cm2_s=np.ones(64),energy_flux_erg_cm2_s=np.ones(64))
    def test_bridge_accept_small_differences(self):
        b=self.bridge_fixture();a={k:v.copy() for k,v in b.items()};a['fractions']*=1+1e-8;a['line_power_erg_s']*=1+1e-8
        m=w.compare_bridge(a,b);self.assertTrue(m['line_code']['exact'])
        self.assertLess(m['line_power_erg_s']['max_line_normalized_l1'],1e-5)
    def test_bridge_reject_perturbation_support_and_nonfinite(self):
        b=self.bridge_fixture()
        for k,val in [('line_code',2),('line_power_erg_s',1.1),('fractions',.02),('electron_density_cm3',1.1),('photon_flux_cm2_s',1.1),('energy_flux_erg_cm2_s',np.nan)]:
            a={k:v.copy() for k,v in b.items()};a[k].flat[0]=val
            with self.assertRaises(ValueError):w.compare_bridge(a,b)
    def test_bridge_reject_zero_reference_fabrication(self):
        b=self.bridge_fixture();b['line_power_erg_s'][:,0]=0
        a={k:v.copy() for k,v in b.items()};a['line_power_erg_s'][0,0]=1e-30
        with self.assertRaises(ValueError):w.compare_bridge(a,b)
if __name__=='__main__':unittest.main()
