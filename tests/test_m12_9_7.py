"""New integration only; no previously accepted atomic campaigns."""
import unittest
from types import SimpleNamespace
import numpy as np
from chianti_tools.rt.bhw_coarsen import Domain
from chianti_tools.rt.bhw_amr_workstation import phase_moments,select_leaves,observer_mapping,sky_mapping,leaf_attenuation,restrict
from chianti_tools.rt.bhw_ppv import deposit

class Integration(unittest.TestCase):
    def setUp(self):
        self.n=8;self.dom=Domain(np.zeros(3),np.ones(3),np.full(3,.5),.001,1.,5/3)
        pos=(np.indices((8,)*3).reshape(3,-1).T+.5)/8
        t=np.resize([100.,1e5,1e9],512);rho=1+np.arange(512)/512
        self.c=SimpleNamespace(position_cm=pos.T,width_cm=np.full((3,512),1/8),cell_volume=np.full(512,1/512),
            mass_density=rho,temperature=t,velocity_cm_s=(pos.T-.5)*1e6)
        self.s,self.total,self.count=phase_moments([self.c],self.dom,8)
    def test_phase_conservation(self):
        np.testing.assert_allclose(self.s.sum(0),self.total)
        self.assertEqual(self.count,512)
        np.testing.assert_allclose(restrict(self.s,8).sum(0),self.total)
    def test_uniform_and_adaptive(self):
        for geometry,budget in (("uniform",512),("adaptive",256)):
            side,ids,q=select_leaves(self.s,self.dom,geometry,budget,8)
            if geometry=="adaptive":self.assertLessEqual(len(ids),budget);self.assertEqual(set(side),{4,8})
            vox,own,w=observer_mapping(side,ids,8)
            self.assertEqual(len(np.unique(vox)),512)
            np.testing.assert_allclose(np.bincount(own,weights=w),1)
            np.testing.assert_allclose(q[:,:,:3].sum(0),self.total[:,:3])
    def test_sky_and_ppv_closure(self):
        side,ids,q=select_leaves(self.s,self.dom,"adaptive",256,8)
        for axis in range(3):
            pix,own,w=sky_mapping(side,ids,axis,8)
            np.testing.assert_allclose(np.bincount(own,weights=w),1)
            power=q[:,0,0]+q[:,1,0]+q[:,2,0]
            z=deposit(pix,np.full(len(pix),10.),np.full(len(pix),2.),power[own]*w,np.linspace(-20,20,9),64)
            self.assertAlmostEqual(z["thermal"].sum()+z["thermal_tails"].sum(),power.sum())
    def test_analytic_attenuation(self):
        c=np.array([[.125,.125,.125],[.875,.875,.875]])
        w=np.full_like(c,.25);lo=np.zeros(3);hi=np.ones(3)
        for axis in range(3):
            np.testing.assert_allclose(leaf_attenuation(np.zeros((2,)*3),c,w,lo,hi,axis),1)
            expected=np.exp(-2*np.array([.75,0]))*(-np.expm1(-.5))/.5
            np.testing.assert_allclose(leaf_attenuation(np.full((2,)*3,2.),c,w,lo,hi,axis),expected)
    def test_reject_partition_gap(self):
        self.c.cell_volume[0]=0
        with self.assertRaises(ValueError):phase_moments([self.c],self.dom,8)
    def test_reject_budget(self):
        with self.assertRaises(ValueError):select_leaves(self.s,self.dom,"adaptive",64,8)
