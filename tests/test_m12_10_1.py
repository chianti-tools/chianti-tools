"""Focused new M12.10.1 fixtures; never regenerate accepted atomic data."""
import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from chianti_tools.rt.bhw_coarsen import Domain
from chianti_tools.rt.bhw_amr_workstation import phase_moments,restrict,leaf_attenuation
from chianti_tools.rt.bhw_emission_refinement import (stream_moments,select_multilevel,validate_partition,source_mask,
    observer_mapping,sky_mapping,scores,emissivity_gradients,shielding_digest)
from chianti_tools.rt.bhw_ppv import deposit,moments
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location("m12101audit",ROOT/"qualification/amr/qualify_m12_10_1.py")
audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)

class Refinement(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dom=Domain(np.zeros(3),np.ones(3),np.full(3,.5),.01,1.,5/3)
        n=16;p=(np.indices((n,)*3).reshape(3,-1).T+.5)/n
        cls.c=SimpleNamespace(position_cm=p.T,width_cm=np.full((3,len(p)),1/n),cell_volume=np.full(len(p),1/n**3),
            mass_density=1+p[:,0],temperature=np.resize([100.,1e5,1e9],len(p)),velocity_cm_s=(p.T-.5)*1e6)
        cls.s,cls.sh,cls.total,cls.count=stream_moments([cls.c],cls.dom,n,8)
    def mesh(self,kind="adaptive",fine=16,base=4,cap=260,mask=4,**kwargs):
        s=self.s;n=16
        while n>fine:s=restrict(s,n);n//=2
        return select_multilevel(s,self.dom,kind,fine,base,cap,source_mask_side=mask,**kwargs)
    def test_fixed_shield_seed(self):
        direct,total,count=phase_moments([self.c],self.dom,8)
        self.assertTrue(np.array_equal(self.sh,direct))
        for n in (4,8,16):
            a,b,t,c=stream_moments([self.c],self.dom,n,8)
            self.assertTrue(np.array_equal(b,direct))
            self.assertEqual(shielding_digest(b),shielding_digest(direct))
            np.testing.assert_allclose(a[:,:,:3].sum(0),total[:,:3],rtol=2e-8)
            self.assertEqual(c,count)
    def test_three_levels(self):
        side,ids,q=self.mesh()
        self.assertEqual(set(side),{4,8,16});self.assertEqual(len(ids),260)
        validate_partition(side,ids)
        np.testing.assert_allclose(q[:,:,:3].sum(0),self.total[:,:3],rtol=2e-8)
        np.testing.assert_allclose(q[:,:,3:].sum(0),self.total[:,3:],atol=1e-8)
    def test_budget_and_repeatability(self):
        for cap in (64,65,71,260,800,4096):
            a=self.mesh(cap=cap);b=self.mesh(cap=cap)
            self.assertLessEqual(len(a[0]),cap)
            self.assertEqual((len(a[0])-64)%7,0)
            for x,y in zip(a,b):np.testing.assert_array_equal(x,y)
    def test_uniform_meshes(self):
        for fine in (4,8,16):
            s,i,q=self.mesh("uniform",fine)
            self.assertEqual(len(i),fine**3);validate_partition(s,i)
    def test_source_volume_invariance(self):
        for g,f,b,c in (("uniform",4,4,64),("uniform",8,4,512),("uniform",16,4,4096),("adaptive",8,4,260),("adaptive",16,4,260)):
            s,i,q=self.mesh(g,f,b,c)
            excluded=source_mask(s,i,self.dom,4)
            np.testing.assert_allclose(q[excluded,:,0].sum(),8/4**3)
    def test_legacy_mask_source_priority(self):
        s,i,q=self.mesh(mask=8)
        mask=source_mask(s,i,self.dom,8)
        self.assertAlmostEqual(q[mask,:,0].sum(),8/8**3)
        with self.assertRaises(ValueError):self.mesh(cap=64,mask=8)
    def test_reject_bad_partition(self):
        s,i,_=self.mesh()
        for side,ids in ((s[:-1],i[:-1]),(np.r_[s,s[0]],np.r_[i,i[0]]),(np.r_[s,32],np.r_[i,0])):
            with self.assertRaises(ValueError):validate_partition(side,ids)
    def test_bad_budget(self):
        for cap in (63,4097):
            with self.assertRaises(ValueError):self.mesh(cap=cap)
    def test_finer_and_coarser_voxel_mapping(self):
        for g,f,cap in (("uniform",4,64),("uniform",16,4096),("adaptive",16,260)):
            s,i,q=self.mesh(g,f,cap=cap)
            v,o,w=observer_mapping(s,i,8)
            np.testing.assert_allclose(np.bincount(o,weights=w,minlength=len(i)),1.)
            np.testing.assert_allclose(np.bincount(v,weights=w*q[o,:,0].sum(1),minlength=512),1/512)
    def test_sky_mapping_and_ppv(self):
        for g,f in (("uniform",4),("uniform",16),("adaptive",16)):
            s,i,q=self.mesh(g,f)
            for axis in range(3):
                pix,o,w=sky_mapping(s,i,axis,8)
                p=q[o,:,0].sum(1)*w
                z=deposit(pix,np.full(len(pix),10.),np.full(len(pix),2.),p,np.linspace(-20,20,9),64)
                np.testing.assert_allclose(z["thermal"].sum(1)+z["thermal_tails"].sum(1),1/64)
                m=moments(z["raw_moments"])
                np.testing.assert_allclose(m[1],10.);np.testing.assert_allclose(m[4],2.)
    def test_attenuation_and_projection(self):
        # Uniform emissivity & homogeneous opacity: integral invariant for
        # any leaf geometry resolved by the fixed shielding grid.
        for g,f in (("uniform",4),("uniform",8),("uniform",16),("adaptive",16)):
            s,i,q=self.mesh(g,f)
            c=np.empty((len(i),3));w=np.empty_like(c)
            for n in np.unique(s):
                m=s==n;c[m]=self.dom.center(i[m],int(n));w[m]=self.dom.width(int(n))
            for ax in range(3):
                a=leaf_attenuation(np.full((2,)*3,2.),c,w,self.dom.left,self.dom.right,ax)
                self.assertAlmostEqual(np.sum(q[:,:,0].sum(1)*a),-np.expm1(-2)/2,places=12)
    def test_nonlinear_emissivity_convergence(self):
        # Manufactured smooth rho=1+x, identical warm phase; density^2
        # emissivity computed from mass mean. Analytic volume integral 7/3.
        n=16;pos=np.column_stack(self.c.position_cm)
        c=SimpleNamespace(**vars(self.c));c.temperature=np.full(len(pos),1e5)
        c.mass_density=1+pos[:,0]
        a,_,_,_=stream_moments([c],self.dom,n,8)
        errors=[]
        for side in (4,8,16):
            q=a;m=n
            while m>side:q=restrict(q,m);m//=2
            p=np.sum(q[:,1,1]**2/q[:,1,0]);errors.append(abs(p-7/3))
        self.assertGreater(errors[0],errors[1]);self.assertGreater(errors[1],errors[2])
    def test_score_controls(self):
        for w in ((1,0,0,0),(0,1,0,0),(0,0,1,0)):
            s=scores(self.s,16,w);self.assertEqual(s.shape,(8**3,));self.assertTrue(np.isfinite(s).all())
        with self.assertRaises(ValueError):scores(self.s,16,(0,0,0,1))
    def test_selected_parent_score_parity(self):
        w=(1,2,3,0)
        ids=np.array([0,5,18,507])
        np.testing.assert_allclose(scores(self.s,16,w,parent_ids=ids),scores(self.s,16,w)[ids],rtol=0,atol=0)
    def test_actual_reference_gradient(self):
        p=np.zeros((1,8**3));p[0,256:]=1
        g=emissivity_gradients(p,8,[4,8,16])
        self.assertEqual(set(g),{4,8,16});self.assertEqual(g[8].max(),1);self.assertEqual(g[8].min(),0)
        s=scores(self.s,16,(0,0,0,1),g[8]);np.testing.assert_array_equal(s,g[8])
        side,ids,q=self.mesh(weights=(0,0,0,1),gradients=g)
        validate_partition(side,ids)
    def test_reject_invalid_hydro(self):
        c=SimpleNamespace(**vars(self.c));c.cell_volume=self.c.cell_volume.copy();c.cell_volume[0]=0
        with self.assertRaises(ValueError):stream_moments([c],self.dom,16,8)
    def test_metrics_zero_and_support(self):
        self.assertEqual(audit.tv([0.,0.],[0.,0.]),0)
        self.assertEqual(audit.tv([0.,0.],[1.,0.]),1)
        self.assertAlmostEqual(audit.tv([1.,3.],[3.,1.]),.5)
        a=np.array([[1.,0.],[10.,np.nan],[0.,np.nan],[0.,np.nan],[3.,np.nan]])
        b=a.copy();b[1,0]=14.;self.assertEqual(audit.moment_rms(a,b,1),4.)
        b[0]=0;self.assertIsNone(audit.moment_rms(a,b,1))
    def test_metric_fail_closed(self):
        with self.assertRaises(ValueError):audit.tv([1.,np.nan],[1.,1.])
        with self.assertRaises(ValueError):audit.tv([1.,-1.],[1.,1.])

if __name__=="__main__":unittest.main()
