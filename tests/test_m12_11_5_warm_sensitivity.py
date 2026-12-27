import unittest
import numpy as np
from chianti_tools.rt.bhw_warm_sensitivity import parent_ids,accumulate,signed_summary
from chianti_tools.rt.bhw_coarsen import flatten

class TestWarmSensitivity(unittest.TestCase):
    def test_parent(self):
        c=np.array([[4,6,8],[5,7,9],[8,12,16],[11,15,19]])
        side=np.array([64,64,128,128]); ids=np.array([flatten(c[i:i+1],n)[0] for i,n in enumerate(side)])
        np.testing.assert_array_equal(parent_ids(side,ids),np.repeat(flatten(np.array([[2,3,4]]),32),4))
    def test_invalid_parent(self):
        for s,i in [(16,0),(48,0),(64,64**3),(32,-1)]:
            with self.assertRaises(ValueError):parent_ids(np.array([s]),np.array([i]))
    def test_ledger(self):
        power=np.zeros((3,3,4));code=np.zeros(power.shape,np.uint8);volume=np.ones((3,3))
        power[:,1,0]=[2,3,5];code[:,1,0]=[1,1,3]
        p,v,l=accumulate(np.array([0,0,1]),power,code,volume,6,base=2)
        self.assertEqual(p[0,1,0],5);self.assertEqual(p[1,1,0],5)
        self.assertEqual(l[1,0,1],5);self.assertEqual(l[1,0,3],5)
        self.assertEqual(v[:,1,1,0].sum(),3) # unavailable not physical zero
    def test_unsupported_luminosity(self):
        with self.assertRaises(ValueError):accumulate(np.array([0]),np.ones((1,3,4)),np.zeros((1,3,4),np.uint8),np.ones((1,3)),6,base=2)
    def test_zero_volume_power(self):
        with self.assertRaises(ValueError):accumulate(np.array([0]),np.ones((1,3,4)),np.ones((1,3,4),np.uint8),np.zeros((1,3)),6,base=2)
    def test_signed(self):
        x=signed_summary([1,5,0],[4,2,2]);self.assertEqual(x['net'],2);self.assertEqual(x['positive'],5);self.assertEqual(x['negative'],3);self.assertEqual(x['top_parent_ids'],[0,2])
        self.assertEqual(x['top_positive_fraction_1_10_100'],[.6,1.,1.])
    def test_no_excess(self):
        self.assertEqual(signed_summary([1,1],[1,0])['top_positive_fraction_1_10_100'],[None]*3)
    def test_control_receipts_and_rates(self):
        import tempfile,sys,json
        from pathlib import Path
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/amr'))
        from compare_m12_11_5_control import collect
        from qualify_m12_11_5 import sha
        from chianti_tools.rt.bhw_warm_sensitivity import LINES
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);r=root/'replay';c=root/'control';r.mkdir();c.mkdir()
            state=np.array([[1e5,1.,1.,.2,.3,.4,1e-9,1e-10]])
            vol=np.array([[0.,2.,0.]])
            power=np.zeros((1,3,4));power[:,1]=2.
            np.savez(r/'rank.npz',parent=[0],side=[32],ids=[0],eligible_volume=vol,power=power,warm_state=state)
            np.savez(c/'rank.npz',parent=[0],side=[32],ids=[0],volume=[2.],power=np.ones((1,4)),code=np.ones((1,4),int),warm_state=state,photo_rates=[[1.,2.]],line_names=LINES)
            meta=lambda path:dict(file='rank.npz',sha256=sha(path/'rank.npz'),rows=1,charge=0.,stationarity=0.,ray_length=0.)
            (r/'REPORT.json').write_text(json.dumps(dict(identity={'geometry':'u64'},ranks=[meta(r)])))
            (c/'REPORT.json').write_text(json.dumps(dict(status='PASS_MATCHED_PARENT_CONTROL',identity={'geometry':'u64','matched_parent_sha256':'abc'},ranks=[meta(c)])))
            common={};out,err=collect(r,c,[0],'abc',common)
            np.testing.assert_array_equal(out[0],[[2]*4,[1]*4]);self.assertEqual(err,0)
            with self.assertRaises(AssertionError):collect(r,c,[0],'abc',{0:np.array([1.,3.])})
if __name__=='__main__':unittest.main()
