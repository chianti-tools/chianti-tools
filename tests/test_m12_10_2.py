"""New shielding refinement, exact source/observer intersections and budgets."""
import unittest
import numpy as np
from chianti_tools.rt.bhw_coarsen import Domain,coords
from chianti_tools.rt.bhw_adaptive_shielding import *
from chianti_tools.rt.amr_geometry import LeafIndex
from chianti_tools.rt.amr_rays import Ray,trace_ray
from chianti_tools.rt.bhw_amr_workstation import leaf_attenuation
from chianti_tools.rt.bhw_emission_refinement import sky_mapping

class Shielding(unittest.TestCase):
    def setUp(self):
        self.dom=Domain(np.zeros(3),np.ones(3),np.full(3,.5),.01,1.,5/3)
        n=16;x=probe_positions(self.dom.left,self.dom.right,n)
        q=np.zeros((n**3,3,6));v=1/n**3
        q[:,1,0]=v;q[:,1,1]=(1+x[:,0])*v;q[:,1,2]=1e4*q[:,1,1]
        q[:,1,3:]=q[:,1,1,None]*(x-.5)*1e5
        self.grids=moment_hierarchy(q,16,base=4)
        self.base=np.full(64,4);self.ids=np.arange(64)
        scores=np.zeros(64);scores[:4]=4
        s,i,q,h=refine_stage(self.base,self.ids,self.grids,scores,4,100)
        scores=np.zeros(len(i));scores[np.flatnonzero(s==8)[:4]]=4
        self.s,self.i,self.q,_=refine_stage(s,i,self.grids,scores,8,128)
        self.mesh=dyadic_mesh(self.dom,self.s,self.i,base=4)
        self.loc=row_locator(self.s,self.i,16)
    def test_three_levels_volume_momentum(self):
        self.assertEqual(set(self.s),{4,8,16})
        self.assertLessEqual(len(self.i),128)
        np.testing.assert_allclose(self.mesh.volume_cm3,self.q[:,:,0].sum(1))
        check_moments(self.q.sum(0),self.grids[16].sum(0))
        self.assertEqual(len(np.unique(self.loc)),len(self.i))
    def test_duplicate_partition_rejected(self):
        with self.assertRaises(ValueError):row_locator(np.r_[self.s,self.s[0]],np.r_[self.i,self.i[0]],16)
    def test_no_forced_splits(self):
        s,i,q,h=refine_stage(self.base,self.ids,self.grids,np.zeros(64),4,100)
        self.assertEqual(h["split"],0);self.assertEqual(len(i),64)
    def test_priority_budget_deterministic(self):
        score=np.full(64,2.)
        s,i,q,h=refine_stage(self.base,self.ids,self.grids,score,4,78,2)
        self.assertEqual(h["split"],1)
        np.testing.assert_array_equal(i[s==4],np.arange(1,64))
    def test_child_density_predictor(self):
        f=child_density_factor(self.base,self.ids,self.grids,4)
        self.assertTrue(np.all(f>1))
    def test_optical_depth_indicator(self):
        f=np.tile([1.,0.],(len(self.i),1));k=np.zeros((len(self.i),2));k[0]=100
        score,o,front=frontier_scores(self.s,self.i,self.mesh,self.loc,f,k,np.ones(2))
        self.assertGreater(score[0],1);self.assertEqual(np.count_nonzero(score>=1),1)
        self.assertEqual(front.max(),0)
    def test_front_indicator_across_levels(self):
        f=np.c_[self.mesh.centers_cm[:,0]<.5,self.mesh.centers_cm[:,0]>=.5].astype(float)
        score,o,front=frontier_scores(self.s,self.i,self.mesh,self.loc,f,np.zeros((len(self.i),2)),np.ones(2))
        self.assertEqual(front.max(),1);self.assertEqual(o.max(),0);self.assertGreater(np.count_nonzero(score>=1),0)
    def test_constant_ray_column_analytic(self):
        origin=self.dom.source;pts=np.r_[self.mesh.centers_cm,angular_targets(self.dom.left,self.dom.right,origin)]
        c,e=ray_columns(self.loc,self.dom.left,self.dom.right,origin,pts,np.tile([2.,5.],(len(self.i),1)))
        np.testing.assert_allclose(c,np.linalg.norm(pts-origin,axis=1)[:,None]*[2.,5.],rtol=2e-14)
        self.assertLess(e,2e-12)
    def test_mixed_ray_bvh_independent_parity(self):
        rng=np.random.default_rng(378);origin=np.array([.32,.5,.5])
        pts=np.r_[rng.uniform(0,1,(40,3)),[[1,.5,.5],[0,.5,.5],[.5,.5,1],[.5,0,0]]]
        dens=rng.uniform(.1,4,(len(self.i),3));idx=LeafIndex(self.mesh)
        c,e=ray_columns(self.loc,self.dom.left,self.dom.right,origin,pts,dens,batch=7)
        for i,p in enumerate(pts):
            d=p-origin;path=trace_ray(idx,Ray(origin,d,np.linalg.norm(d)))
            np.testing.assert_allclose(c[i],path.length_cm@dens[path.rows],rtol=2e-13,atol=1e-14)
    def test_opaque_layer_analytic(self):
        d=np.where(self.mesh.centers_cm[:,0]<.5,2.,8.)[:,None]
        c,_=ray_columns(self.loc,self.dom.left,self.dom.right,np.array([0.,.5,.5]),np.array([[1.,.5,.5],[.25,.5,.5]]),d)
        np.testing.assert_allclose(c[:,0],[5.,.5])
        np.testing.assert_allclose(np.exp(-c[:,0]),[np.exp(-5),np.exp(-.5)])
    def test_reject_invalid_ray(self):
        with self.assertRaises(ValueError):ray_columns(self.loc,self.dom.left,self.dom.right,self.dom.source,np.array([[2.,0.,0.]]),np.ones((len(self.i),1)))
    def test_observer_constant_opacity_analytic(self):
        for a in range(3):
            pix,own,frac=sky_mapping(self.s,self.i,a,16)
            att=observer_attenuation(np.full((16,)*3,2.),self.mesh.centers_cm,self.mesh.widths_cm,self.dom.left,self.dom.right,a,pix,own,16)
            self.assertAlmostEqual(np.sum(self.mesh.volume_cm3[own]*frac*att),-np.expm1(-2)/2,places=13)
    def test_observer_uniform_old_parity(self):
        rng=np.random.default_rng(9);k=rng.uniform(0,5,(2,)*3)
        for a in range(3):
            pix,own,frac=sky_mapping(self.s,self.i,a,16)
            new=observer_attenuation(k,self.mesh.centers_cm,self.mesh.widths_cm,self.dom.left,self.dom.right,a,pix,own,16)
            old=leaf_attenuation(k,self.mesh.centers_cm,self.mesh.widths_cm,self.dom.left,self.dom.right,a)
            np.testing.assert_allclose(new,old[own],rtol=1e-13)
    def test_observer_nonuniform_crossing_sky_tiles(self):
        # A transparent half sky, opaque half sky. Whole-domain emitter.
        k=np.zeros((4,)*3);k[:,2:,:]=4.
        c=np.array([[.5,.5,.5]]);w=np.ones_like(c)
        pix=np.arange(16);own=np.zeros(16,int)
        att=observer_attenuation(k,c,w,np.zeros(3),np.ones(3),0,pix,own,4)
        np.testing.assert_allclose(att.reshape(4,4)[:2],1.)
        np.testing.assert_allclose(att.reshape(4,4)[2:],-np.expm1(-4)/4)
    def test_observer_serial_layer_order(self):
        k=np.zeros((4,)*3);k[2:]=8.
        c=np.array([[.25,.5,.5],[.75,.5,.5]]);w=np.array([[.5,1,1],[.5,1,1]])
        a=observer_attenuation(k,c,w,np.zeros(3),np.ones(3),0,np.array([0,0]),np.array([0,1]),4)
        np.testing.assert_allclose(a,[np.exp(-4),-np.expm1(-4)/4])
    def test_angular_escape_energy_closure(self):
        pts=angular_targets(self.dom.left,self.dom.right,self.dom.source,48)
        c,_=ray_columns(self.loc,self.dom.left,self.dom.right,self.dom.source,pts,np.full((len(self.i),2),100.))
        np.testing.assert_allclose(np.exp(-c)+(-np.expm1(-c)),1,rtol=0,atol=1e-15)
    def test_target_specific_field_not_parent_center(self):
        # Two targets inside the same shield leaf see different optical depths.
        pts=np.array([[.51,.51,.51],[.6,.6,.6]])
        c,_=ray_columns(self.loc,self.dom.left,self.dom.right,self.dom.source,pts,np.ones((len(self.i),1)))
        self.assertGreater(c[1,0],c[0,0])
    def test_refinement_improves_clump_fixed_opacity(self):
        # Unresolved absorbing slabs inside one quadrant. Mass-averaged
        # opacity is conserved but oblique/angular transmission is nonlinear.
        n=16;pos=probe_positions(np.zeros(3),np.ones(3),n)
        dense=np.where((pos[:,0]>.5)&(pos[:,0]<.625)&(pos[:,1]>.5)&(pos[:,1]<.625),40.,0.)
        q=self.grids[16].copy()
        # construct extensive mass consistent with volume
        q[:,1,1]=(1+dense)*q[:,1,0];q[:,1,2]=1e4*q[:,1,1];grids=moment_hierarchy(q,16,base=4)
        # refine exactly the parent containing the clump, then its children
        s=self.base.copy();i=self.ids.copy();score=np.zeros(64)
        score[grids[4][:,1,1]/grids[4][:,1,0]>1]=10
        s,i,q,h=refine_stage(s,i,grids,score,4,128)
        score=np.zeros(len(i));m=s==8;score[m]=(q[m,1,1]/q[m,1,0]>1)*10
        s,i,q,h=refine_stage(s,i,grids,score,8,128)
        origin=np.array([0.,.56,.56])
        target=np.array([[1.,.56,.56],[1.,.72,.56]])
        def depth(s,i,q):
            loc=row_locator(s,i,16);k=(q[:,1,1]/q[:,1,0]-1)[:,None]
            return ray_columns(loc,np.zeros(3),np.ones(3),origin,target,k)[0]
        d0=depth(self.base,self.ids,grids[4]);d1=depth(s,i,q);df=depth(np.full(n**3,n),np.arange(n**3),grids[n])
        self.assertLess(np.linalg.norm(d1-df),np.linalg.norm(d0-df))
        self.assertLess(len(i),n**3)
if __name__=="__main__":unittest.main()
