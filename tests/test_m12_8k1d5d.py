import unittest
import numpy as np
from chianti_tools.rt import bhw_hybrid_refresh as r,bhw_xray_continuous as c
def point(t,v,mask):return dict(T_K=t,status='computed_finite_bound_model',coefficient_erg_cm3_s=v,density_enabled=mask)
def table():
    return dict(label='FeXXV',components=[{},{}],points=[point(1e8,[1.,2.],[True,True]),point(1.5e8,[2.,3.],[True,False]),point(2e8,[4.,5.],[True,True])],intervals=[dict(lo_K=1e8,hi_K=2e8,enabled=[True,False])])
class Tests(unittest.TestCase):
    def test_reference_parity(self):
        tab=table();t=np.array([1e7,1e8,1.2e8,1.5e8,2e8,3e8]);ne=np.ones(len(t))
        a,s=c.evaluate(tab,'FeXXV',t,ne);b,z=r.CompiledIon(tab).evaluate(t,ne)
        np.testing.assert_array_equal(s,z);np.testing.assert_allclose(a[s>0],b[z>0]);self.assertTrue((b[z==0]==0).all())
    def test_density(self):
        y,s=r.CompiledIon(table()).evaluate(np.array([1e8,1.2e8]),np.array([101.,101.]))
        self.assertFalse(s.any());self.assertFalse(y.any())
    def test_held(self):
        y,s=r.CompiledIon(dict(label='SXVI',components=[{},{}],points=[],intervals=[])).evaluate(np.array([1e8]),np.array([1.]))
        self.assertFalse(s.any())
    def test_combine(self):
        p=np.zeros((2,2,1,24));v=p.copy();p[0,1,0,0]=2;v[0,1,0,0]=1;p[1,1,0,18]=3;v[1,1,0,18]=1
        base=dict(hydrogenic_power_erg_s=np.zeros((2,1,6,2)),hydrogenic_known_volume_cm3=np.zeros((2,1,6,2)),
                  d2_power_erg_s=np.zeros((2,2,1,18)),d2_known_volume_cm3=np.zeros((2,2,1,18)),
                  legacy_line_names=['OVII_21p60','OVIII_18p97'],known_power_erg_s=np.ones((1,3)),legacy_line_power_erg_s=np.ones((2,1,2)),known_volume_cm3=np.array([2.]))
        q=r.combine(base,p,v,np.ones((2,1)))
        self.assertEqual(q['refreshed_selected_xray_known_power_erg_s'][0],7);self.assertEqual(q['refreshed_hydrogenic_power_erg_s'][1,0,0,0],3);self.assertFalse(base['hydrogenic_power_erg_s'].any())
        with self.assertRaises(ValueError):r.combine(base,p,v,np.zeros((2,1)))
if __name__=='__main__':unittest.main()
