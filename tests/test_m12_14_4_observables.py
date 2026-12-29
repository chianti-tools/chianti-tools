import unittest
import numpy as np
from chianti_tools.rt import scientific_observables as o
class TestObservables(unittest.TestCase):
    def fixture(self):
        i=np.indices((4,4,4)).reshape(3,-1).T
        p=np.arange(1,34,dtype=float)[None,:]*np.ones((64,1))
        c=np.ones(p.shape,np.uint8)
        return i,p,c,np.ones(64)
    def test_projection_restriction_support(self):
        i,p,c,v=self.fixture();c[0,0]=0;p[0,0]=0
        a,k,b=o.projected_lines(i,p,c,v,4)
        np.testing.assert_allclose(a.sum((1,2)),np.broadcast_to(p.sum(0),(3,33)))
        self.assertEqual(k[0,0,0,0],3);np.testing.assert_allclose(o.restrict2(a[0]).sum((0,1)) ,p.sum(0))
    def test_projection_reject_duplicate_unknown_power(self):
        i,p,c,v=self.fixture();i[0]=i[1]
        with self.assertRaises(ValueError):o.projected_lines(i,p,c,v,4)
        i,p,c,v=self.fixture();c[0,0]=0
        with self.assertRaises(ValueError):o.projected_lines(i,p,c,v,4)
    def test_ratio_unknown_and_zero_denominator(self):
        names=list(dict.fromkeys(x for pair in o.RATIOS for x in pair));p=np.ones((2,2,len(names)));v=np.ones((2,2));k=p.copy()
        k[0,0,names.index('Halpha')]=.5;p[1,1,names.index('Hbeta')]=0
        r,ok=o.ratio_maps(p,k,v,names);j=o.RATIOS.index(('Halpha','Hbeta'))
        self.assertFalse(ok[0,0,j]);self.assertTrue(np.isnan(r[1,1,j]));self.assertEqual(r[0,1,j],1)
    def test_stick_budget(self):
        p=np.array([1.,2.,3.]);w=o.HC_EV_A/np.array([2.,10.,500.]);s=np.ones(3)
        a=o.rest_spectra(w,p,s);self.assertEqual(sum(x[1].sum() for x in a.values()),6)
    def test_annular_projection_and_columns(self):
        r=np.array([1.,2.,3.]);b=np.linspace(0,3,9);z=np.array([1]);f=np.array([[.5,.5],[.25,.75]])
        x,y,d=o.ionic_columns(r,np.array([2.,3.]),np.array([1.]),z,f,b)
        np.testing.assert_allclose(x,[1.75,3.25])
        np.testing.assert_allclose((np.pi*np.diff(b*b))@y,4*np.pi/3*np.diff(r**3)@d)
        f[0,0]=.8
        with self.assertRaises(ValueError):o.ionic_columns(r,np.array([2.,3.]),np.array([1.]),z,f,b)
    def test_transport_budget(self):
        e=np.arange(1.,6.);i=np.ones(4);f=np.array([i,i*.5,i*.25]);a=f[:-1]-f[1:]
        x,c=o.direct_budget(e,i,f,a);np.testing.assert_allclose(x[1]+x[2],x[0]);np.testing.assert_allclose(c.sum(1),x.sum(1))
        a[0,0]=.7
        with self.assertRaises(ValueError):o.direct_budget(e,i,f,a)
    def test_ppv_gaussian_fixture(self):
        i,p,c,v=self.fixture();t=np.full(64,1e6);vel=np.zeros((64,3));vel[:,0]=20
        a,d=o.ppv(i,p,c,t,vel,['Halpha']*33,4)
        np.testing.assert_allclose(a['known_profile_erg_s'].sum(-1),np.broadcast_to(p.sum(0),(3,33)),rtol=2e-10)
        np.testing.assert_allclose(a['strict_moments'][0,:,1],20,atol=1e-12)
        self.assertLess(d['channel_restriction_l1'],1e-10)
        b=o.broadened_spectra(np.full(33,6564.),a['velocity_edges_kms'],a['known_profile_erg_s'][0])
        self.assertAlmostEqual(b['optical'][1].sum(),p.sum())
if __name__=='__main__':unittest.main()
