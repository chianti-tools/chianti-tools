import unittest
import numpy as np
from chianti_tools.rt.bhw_spatial_selection import *
from chianti_tools.rt.bhw_ppv import deposit

class TestSelection(unittest.TestCase):
    def setUp(self):
        self.e=np.tile([0.,1.,3.,6.],(3,1));self.b=[[0,3],[1,3],[0,2]]
        self.v=np.arange(27.).reshape(3,3,3)
    def test_axes(self):
        for a in range(3):
            q=select_project(self.v,self.e,self.b,a)
            np.testing.assert_equal(q['projected'],self.v[:,1:,:2].sum(a))
            self.assertEqual(q['total'],self.v[:,1:,:2].sum())
    def test_geometry(self):
        for a in range(3):
            q=select_project(self.v,self.e,self.b,a)
            self.assertEqual(q['geometric_volume_cm3'].sum(),6*5*3)
    def test_trailing(self):
        q=select_project(np.stack([self.v,2*self.v],-1),self.e,self.b,1)
        np.testing.assert_equal(q['total'],[self.v[:,1:,:2].sum(),2*self.v[:,1:,:2].sum()])
    def test_exact_edges(self):
        np.testing.assert_equal(physical_bounds(self.e,[[0,6],[1,6],[0,3]]),self.b)
        with self.assertRaises(ValueError):physical_bounds(self.e,[[0,5],[1,6],[0,3]])
    def test_partition(self):
        q=select_project(self.v,self.e,[[0,3]]*3,0)
        a=select_project(self.v,self.e,[[0,1],[0,3],[0,3]],0)
        b=select_project(self.v,self.e,[[1,3],[0,3],[0,3]],0)
        np.testing.assert_equal(q['projected'],a['projected']+b['projected'])
    def test_intersection(self):
        np.testing.assert_equal(intersect(self.b,[[1,3],[1,3]],3,0),[[0,3],[1,3],[1,2]])
        with self.assertRaises(ValueError):intersect([[0,1]]*3,[[1,3],[1,3]],3,0)
    def test_invalid(self):
        for b in ([[0,4]]*3,[[0,0]]*3,[[0.,2.]]*3,[[-1,2]]*3):
            with self.assertRaises(ValueError):select_project(self.v,self.e,b,0)
        with self.assertRaises(ValueError):select_project(-self.v,self.e,self.b,0)
        with self.assertRaises(ValueError):select_project(self.v,self.e,self.b,3)
    def test_prism(self):
        for a in range(3):
            w=[[1,3],[0,2]]
            q=select_project(self.v,self.e,prism(w,3,a),a)
            np.testing.assert_equal(q['projected'],self.v.sum(a)[1:,:2])
    def test_cube(self):
        c=np.arange(36.).reshape(3,3,4)
        s,m=window_cube(c,np.arange(5.),[[1,3],[0,2]])
        np.testing.assert_equal(s,c[1:,:2].sum((0,1)))
        self.assertEqual(m[0],s.sum())
    def test_raw_aggregate(self):
        d=deposit([0,1],[0,4],[1,1],[1,3],[-10,10],4)
        r=d['raw_moments'].reshape(4,2,2)
        z={'raw_moments':np.stack([r,r,r*2])}
        for k in ('known_volume_cm3','kinematic_known_volume_cm3','phase_volume_cm3','kinematic_unprofiled_power_erg_s','frozen_line_power_erg_s','geometric_volume_cm3','pixel_area_cm2'):z[k]=np.ones((2,2))
        z['window_power_erg_s']=np.ones((2,2,2,2));z['window_tails_erg_s']=np.ones((2,2,2,2,2))
        q=window_moments(z,[[0,1],[0,2]])
        np.testing.assert_allclose(q['analytic_moments'][0],[4,3,np.sqrt(3),1,2])
