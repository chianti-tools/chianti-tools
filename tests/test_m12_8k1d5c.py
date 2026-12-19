import unittest
import numpy as np
from chianti_tools.rt import bhw_xray_continuous as c

def p(t,fn=lambda t:1e-24*(t/1e8)**2,enabled=True):
    v=fn(t)
    return dict(T_K=t,status='computed_finite_bound_model',coefficient_erg_cm3_s=[v],density_enabled=[enabled])
def make(fn=lambda t:1e-24*(t/1e8)**2,mask=lambda t:True,depth=5):
    a,b=1e8,2e8;mid=np.sqrt(a*b)
    def point(t):return p(t,fn,mask(t))
    r=c.refine([point(a),point(b)],[point(mid)],point,1,depth)
    r['components']=[{}];return r
class Tests(unittest.TestCase):
    def test_exact_and_interpolated(self):
        r=make();t=np.array([1e8,1.1e8,2e8])
        y,s=c.evaluate(r,'FeXXV',t,1.)
        np.testing.assert_allclose(y[:,0],1e-24*(t/1e8)**2,rtol=1e-13)
        self.assertEqual(s[:,0].tolist(),[1,2,1])
        self.assertEqual(r['new_direct_points'],2)
    def test_adaptive_curvature(self):
        fn=lambda t:1e-24*np.exp(-30*1e8/t)
        r=make(fn)
        self.assertGreater(len(r['intervals']),1)
        self.assertTrue(all(i['enabled'][0] for i in r['intervals']))
        ts=np.geomspace(1e8,2e8,200)
        v,s=c.evaluate(r,'FeXXV',ts,1.)
        self.assertTrue(np.all(s))
        self.assertLess(np.max(c.relative(v[:,0],fn(ts))),.0051)
    def test_max_depth_mask(self):
        r=make(lambda t:1e-24*np.exp(-30*1e8/t),depth=0)
        self.assertFalse(r['intervals'][0]['enabled'][0])
        v,s=c.evaluate(r,'FeXXV',1.1e8,1.)
        self.assertEqual(s[0],0);self.assertTrue(np.isnan(v[0]))
    def test_bounds_density_held(self):
        r=make()
        for label,t,ne in [('SXVI',1e8,1),('FeXXV',3e8,1),('FeXXV',1e8,101),('FeXXV',9e7,1)]:
            v,s=c.evaluate(r,label,t,ne);self.assertEqual(s[0],0);self.assertTrue(np.isnan(v[0]))
    def test_mask_and_zero(self):
        r=make(mask=lambda t:t<1.5e8)
        self.assertFalse(any(i['enabled'][0] for i in r['intervals']))
        r=make(lambda t:0.)
        v,s=c.evaluate(r,'FeXXV',1e8,1.);self.assertEqual(s[0],0);self.assertTrue(np.isnan(v[0]))
    def test_component_specific(self):
        def point(t):
            return dict(T_K=t,status='computed_finite_bound_model',coefficient_erg_cm3_s=[1e-25,1e-25],density_enabled=[True,False])
        r=c.refine([point(1e8),point(2e8)],[point(np.sqrt(2e16))],point,2);r['components']=[{},{}]
        self.assertEqual(r['intervals'][0]['enabled'],[True,False])
        v,s=c.evaluate(r,'FeXXV',1.1e8,1);self.assertEqual(s.tolist(),[2,0]);self.assertTrue(np.isnan(v[1]))
    def test_invalid(self):
        for t,ne in [(0,1),(np.nan,1),(1e8,-1)]:
            with self.assertRaises(ValueError):c.evaluate(make(),'FeXXV',t,ne)
    def test_probe_not_midpoint_only(self):
        # Midpoint is exact but quarter points have nonzero curvature.
        fn=lambda t:1e-24*np.exp(.1*np.sin(2*np.pi*np.log(t/1e8)/np.log(2)))
        r=make(fn,depth=0)
        self.assertFalse(r['intervals'][0]['enabled'][0])
if __name__=='__main__':unittest.main()
