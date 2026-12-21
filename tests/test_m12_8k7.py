import unittest
import numpy as np
from scipy.special import ndtr
from chianti_tools.rt.bhw_observations import *

class TestObservation(unittest.TestCase):
    def test_identity(self):
        x=np.array([-3.,-1,0,2,4]);m,t=gaussian_response(x,x,0)
        np.testing.assert_array_equal(m,np.eye(4));np.testing.assert_array_equal(t,0)
    def test_overlap(self):
        m,t=gaussian_response([0,2,3],[1,2.5],0)
        np.testing.assert_allclose(m,[[.5,.5]]);np.testing.assert_allclose(t,[[.5,0],[0,.5]])
    def test_gaussian(self):
        # Wide source cell; comparison to analytic uniform-Gaussian integral.
        from scipy.integrate import quad
        x=[-2.,4.];y=[-3,0,1,5];sigma=.7;m,t=gaussian_response(x,y,sigma)
        for i in range(3):
            v=quad(lambda z:(ndtr((y[i+1]-z)/sigma)-ndtr((y[i]-z)/sigma))/6,-2,4,epsabs=1e-13)[0]
            self.assertAlmostEqual(m[i,0],v,places=12)
        self.assertAlmostEqual(m.sum()+t.sum(),1,places=12)
    def test_narrow_line(self):
        m,t=gaussian_response([-1e-6,1e-6],[-5,-1,0,1,5],1)
        np.testing.assert_allclose(m[:,0],np.diff(ndtr([-5,-1,0,1,5])),rtol=1e-10)
    def test_nonuniform(self):
        x=[-100,-2,0,1,10,100];p=np.array([1.,3,0,7,2]);r=gaussian_response(x,x,2)
        q,t=spectral(p,r);np.testing.assert_allclose(q.sum()+t.sum(),p.sum(),rtol=1e-12)
    def test_nonwrap(self):
        e=np.arange(8.);r=gaussian_response(e,e,.3);p=np.zeros((7,7));p[0,0]=1
        m,l=spatial(p,r,r);self.assertGreater(l,0);self.assertLess(m[-1,-1],1e-25);self.assertAlmostEqual(m.sum()+l,1,places=12)
    def test_spatial_aperture(self):
        r=gaussian_response(np.arange(5),np.arange(5),.5);p=np.arange(16.).reshape(4,4)
        w=aperture_weights(r,r,[[1,3],[2,4]]);m,l=spatial(p,r,r)
        self.assertAlmostEqual((w*p).sum(),m[1:3,2:4].sum(),places=12)
    def test_joint(self):
        x=np.arange(5.);r=gaussian_response(x,x,1);v=gaussian_response([-3,-1,1,5],[-3,0,5],.5)
        c=np.arange(48.).reshape(4,4,3);w=aperture_weights(r,r,[[0,2],[1,4]])
        a,_=spectral(weighted_spectrum(c,w),v)
        b,_=spectral(c,v);d=np.stack([spatial(b[:,:,k],r,r)[0] for k in range(2)],-1)
        np.testing.assert_allclose(a,d[:2,1:].sum((0,1)),rtol=1e-12)
    def test_linearity(self):
        r=gaussian_response([-3,-2,1,3],[-3,-1,2,3],.6);a=np.array([1.,2,3]);b=np.array([4.,5,6])
        q,t=spectral(a+b,r);u,v=spectral(a,r);w,z=spectral(b,r)
        np.testing.assert_allclose(q,u+w);np.testing.assert_allclose(t,v+z)
    def test_distance(self):
        self.assertAlmostEqual(flux_scale(100)/flux_scale(200),4)
        np.testing.assert_allclose(angular_edges([0,MPC_CM],100),[0,0.01/ARCSEC_RAD])
    def test_invalid(self):
        for x,y,s in [([0,0],[0,1],1),([0,1],[1,0],1),([0,1],[0,1],-1),([0,1],[0,1],float('nan')),([0,1],[0,1],1e-9)]:
            with self.assertRaises(ValueError):gaussian_response(x,y,s)
        with self.assertRaises(ValueError):flux_scale(0)
        with self.assertRaises(ValueError):spectral([-1],gaussian_response([0,1],[0,1],0))
    def test_zero(self):
        r=gaussian_response([0,1,2],[0,1,2],1);q,t=spectral([0,0],r);np.testing.assert_equal(q,0);np.testing.assert_equal(t,0)
