"""New manufactured coarse-to-native comparison and product contracts."""
import unittest,tempfile
from pathlib import Path
import numpy as np
from test_m12_8h2 import fixture
from chianti_tools.rt.bhw_coarsen import Domain,dense
from chianti_tools.rt.bhw_coarse_pie import *

class TestCoarsePIE(unittest.TestCase):
    def setUp(self):
        self.dom=Domain([0,0,0],[1,1,1],[5,5,5],.01,2.,5/3)
        self.q=fixture()
        self.q.prepared.start=0
        b=dense(4);b.add_chunk(self.q,self.dom);self.b=b.merge_into(dense(2))
        # Native fixture D referenced a different source; replace before mapping.
        c=self.q.prepared.cells
        d=1/(4*np.pi*np.linalg.norm(c.members['source_center_cm']-self.dom.source,axis=1)**2)
        self.q.geometric_dilution_cm2_inv=d
        b=dense(4);b.add_chunk(self.q,self.dom);self.b=b.merge_into(dense(2));self.d=self.b.product(self.dom)
    def test_hash_and_product_state(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'uniform-64.npz';h=self.b.save(p,self.dom)
            rec=dict(file=p.name,sha256=h,bytes=p.stat().st_size,summary=self.b.summary(self.dom))
            v=load_grid(d,rec,self.dom);np.testing.assert_array_equal(v['ids'],self.d['ids'])
            rec['sha256']='0'*64
            with self.assertRaisesRegex(ValueError,'identity'):load_grid(d,rec,self.dom)
    def test_scope_mask(self):
        d={k:v.copy() for k,v in self.d.items()}
        d['eligible_for_coarse_trial'][0]=False;d['temperature_K'][1]=1
        flags=solve_mask(d,1e4,1e8)
        self.assertEqual(flags[0],1);self.assertEqual(flags[1],2)
        self.assertTrue(np.all(flags[2:]==0))
    def test_exact_membership(self):
        rs=select_grid(self.d,'uniform64',1e4,1e8)
        vals,mem=collect_members([self.q],self.dom,rs,1e4,1e8)
        self.assertTrue(len(vals)>0)
        self.assertTrue(all(len(v)==8 for v in mem.values()))
        rs[0]['mass']*=2
        with self.assertRaisesRegex(ValueError,'moment closure'):collect_members([self.q],self.dom,rs,1e4,1e8)
    def test_large_group_not_claimed(self):
        rs=select_grid(self.d,'uniform64',1e4,1e8,limit=4)
        self.assertTrue(rs and all(not r['complete'] for r in rs))
        vals,mem=collect_members([self.q],self.dom,rs,1e4,1e8)
        self.assertEqual(vals,{});self.assertEqual(mem,{})
    def test_selection_deterministic(self):
        r=select_grid(self.d,'adaptive',1e4,1e8)
        self.assertEqual(choose_samples(r),choose_samples(list(reversed(r))))
    def test_homogeneous_exact(self):
        f=np.array([.25,.75,.3,.4,.3])
        c=compare_bin(f,3.,2.,4.,np.tile(f,(2,1)),np.array([3.,3.]),np.array([2.,2.]),np.array([1.,3.]),(0,2,5))
        self.assertLess(c['max_element_TV'],1e-15);self.assertLess(c['max_element_ionic_EM_L1'],1e-15)
    def test_clumping_not_silent_correction(self):
        f=np.array([.25,.75])
        c=compare_bin(f,2.,2.,2.,np.tile(f,(2,1)),np.array([1.,3.]),np.array([1.,3.]),np.ones(2),(0,2))
        self.assertAlmostEqual(c['max_element_TV'],0.)
        self.assertAlmostEqual(c['max_element_ionic_EM_L1'],.2)
        self.assertAlmostEqual(c['relative_electron_number_error'],0.)
    def test_fraction_mass_weighting(self):
        c=compare_bin(np.array([.5,.5]),2.,2.,2.,np.array([[1.,0.],[0.,1.]]),np.array([1.,3.]),np.array([1.,3.]),np.ones(2),(0,2))
        np.testing.assert_allclose(c['native_fraction'],[.25,.75])
        self.assertAlmostEqual(c['max_element_TV'],.25)
    def test_membership_shared_across_representations(self):
        r=select_grid(self.d,'uniform64',1e4,1e8)
        rr=r+[dict(x,rep='adaptive') for x in r]
        vals,mem=collect_members([self.q],self.dom,rr,1e4,1e8)
        self.assertEqual(len(mem),2*len(r));self.assertLessEqual(len(vals),64)
    def test_nested_region_selection(self):
        # 128-grid 8 child keys in root cell 0, plus unrelated child.
        from chianti_tools.rt.bhw_coarsen import flatten
        ids=flatten(np.array(list(np.ndindex(2,2,2))+[(2,0,0)]),128)
        e=np.zeros((9,11));e[:,V]=1.;e[:,M]=2.
        d=dict(n=np.int64(128),ids=ids,eligible_count=np.ones(9,dtype=int),
            eligible_moments=e,eligible_for_coarse_trial=np.ones(9,bool),
            temperature_K=np.full(9,1e5),nH_cm3=np.ones(9),center_dilution_cm2_inv=np.ones(9))
        parent=dict(id=0)
        rr=matched_descendants(d,'uniform128',[(0,parent)],1e4,1e8)
        self.assertEqual(len(rr),8);self.assertAlmostEqual(sum(r['mass'] for r in rr),16.)
        d['eligible_for_coarse_trial'][0]=False
        with self.assertRaisesRegex(ValueError,'unqualified child'):
            matched_descendants(d,'uniform128',[(0,parent)],1e4,1e8)
    def test_matched_region_ionic_em(self):
        # Same total volume and H count; independent density-weighted EM.
        f=np.array([[1.,0.],[0.,1.]])
        nh=np.array([1.,3.]);v=np.ones(2)
        c=compare_region(f,nh,nh,v,f,nh,nh,v,(0,2))
        self.assertAlmostEqual(c['max_element_TV'],0.)
        self.assertAlmostEqual(c['max_element_ionic_EM_L1'],0.)
        self.assertAlmostEqual(c['relative_electron_number_error'],0.)
        with self.assertRaisesRegex(ValueError,'volume closure'):
            compare_region(f,nh,nh,2*v,f,nh,nh,v,(0,2))
if __name__=='__main__':unittest.main()
