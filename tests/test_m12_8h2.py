"""Manufactured conservative binning only; no previously qualified campaigns."""
import tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from chianti_tools.rt.bhw_coarsen import *

def fixture(n=4,flags=None):
    ids=np.arange(n**3);center=(coords(ids,n)+.5)/n;w=np.full_like(center,1./n);vol=np.full(len(ids),n**-3)
    rho=1+ids%7;T=1e4*(1+ids%3);v=np.column_stack((ids%3-1,ids%2,ids*0.))
    if flags is None:flags=np.zeros(len(ids),np.uint8)
    flags=np.asarray(flags,np.uint8)
    d=1/(4*np.pi*np.linalg.norm(center-np.array([.5,.5,.5]),axis=1)**2)
    d[flags&8!=0]=np.nan
    c=SimpleNamespace(members={'source_center_cm':center,'source_width_cm':w,'velocity_km_s':v,
                        'level':np.full(len(ids),10)},cell_volume=vol,mass_density=rho,temperature=T,
                        pressure=2*rho*T,metallicity_solar=np.ones(len(ids)))
    p=SimpleNamespace(cells=c,hydrogen_density_adopted=rho/2.)
    return SimpleNamespace(prepared=p,flags=flags,geometric_dilution_cm2_inv=d,xi_band_erg_cm_s=10*d/rho)

class TestCoarsen(unittest.TestCase):
    def setUp(self):self.dom=Domain([0,0,0],[1,1,1],[.5,.5,.5],.01,2.,5/3)
    def test_uniform_conservation(self):
        q=fixture();u=dense(4);u.add_chunk(q,self.dom);u.validate(self.dom)
        v=u.merge_into(dense(2));v.validate(self.dom)
        a=u.summary(self.dom);b=v.summary(self.dom)
        np.testing.assert_allclose(a['all_moments'],b['all_moments'],rtol=2e-14,atol=1e-8)
        self.assertAlmostEqual(b['all_moments'][V],1.)
        self.assertEqual(b['native_cells'],64)
        c=q.prepared.cells;m=c.mass_density*c.cell_volume
        self.assertAlmostEqual(b['all_moments'][M],m.sum())
        self.assertAlmostEqual(b['all_moments'][MT],np.dot(m,c.temperature))
        self.assertAlmostEqual(b['all_moments'][PV],np.dot(c.pressure,c.cell_volume))
        np.testing.assert_allclose(b['all_moments'][PX:PZ+1],(m[:,None]*c.members['velocity_km_s']*1e5).sum(axis=0))
    def test_mask_partition_and_subvolume(self):
        flags=np.zeros(64,np.uint8);flags[0]=1;flags[1]=2;flags[2]=8
        q=fixture(flags=flags);b=dense(2);b.add_chunk(q,self.dom);b.validate(self.dom)
        p=b.product(self.dom);c=q.prepared.cells;m=c.mass_density*c.cell_volume
        self.assertEqual(b.eligible_count.sum(),61)
        self.assertAlmostEqual(b.eligible[:,M].sum(),m[flags==0].sum())
        self.assertAlmostEqual(b.eligible[:,V].sum(),61/64)
        self.assertTrue(np.any(p['coarse_flags']&PARTIAL_FILL))
        self.assertEqual(np.count_nonzero(p['eligible_for_coarse_trial']),0) # all eight closed octants touch source
        self.assertTrue(np.isnan(p['center_dilution_cm2_inv']).all())
    def test_mass_weighted_temperature_and_clumping(self):
        q=fixture();b=dense(1);b.add_chunk(q,self.dom);p=b.product(self.dom)
        c=q.prepared.cells;m=c.mass_density*c.cell_volume
        self.assertAlmostEqual(p['temperature_K'][0],np.dot(m,c.temperature)/m.sum())
        self.assertAlmostEqual(p['nH_cm3'][0],m.sum()/2)
        self.assertAlmostEqual(p['clumping_nH'][0],(q.prepared.hydrogen_density_adopted**2).mean()/(q.prepared.hydrogen_density_adopted.mean()**2))
    def test_children_parent_identity(self):
        q=fixture();b=dense(2);b.add_chunk(q,self.dom)
        parent=b.take(np.array([0,7]));child=children(parent)
        child.add_chunk(q,self.dom,parent=parent)
        verify_children(parent,child,self.dom)
        self.assertEqual(child.count.sum(),16)
        child.all[0,M]*=2
        with self.assertRaisesRegex(ValueError,'closure'):verify_children(parent,child,self.dom)
    def test_native_leaf_not_split(self):
        q=fixture(2);b=dense(4)
        with self.assertRaisesRegex(ValueError,'crosses target'):b.add_chunk(q,self.dom)
    def test_adaptive_budget_deterministic(self):
        b=Bins(64,np.array([0,1,2,3]))
        b.count[:]=8;b.eligible_count[:]=8;b.min_level[:]=0
        b.all[:,V]=b.eligible[:,V]=(1/64)**3
        b.all[:,M]=b.eligible[:,M]=[1,4,4,2]
        b.eligible[:,N2]=(b.eligible[:,M]/2)**2/b.eligible[:,V]
        b.low[:]=1;b.high[:]=3
        mask,d=select_splits(b,self.dom,max_n=128,budget_remaining=7)
        np.testing.assert_array_equal(mask,[False,True,False,False])
        self.assertEqual(d['budget_limited'],3)
        mask,_=select_splits(b,self.dom,max_n=64,budget_remaining=100)
        self.assertFalse(mask.any())
    def test_product_persistence(self):
        q=fixture();b=dense(4);b.add_chunk(q,self.dom)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'grid.npz';self.assertEqual(b.save(p,self.dom),digest(p))
            with np.load(p,allow_pickle=False) as v:
                np.testing.assert_array_equal(v['ids'],b.ids)
                np.testing.assert_array_equal(v['eligible_moments'],b.eligible)
                self.assertEqual(v['temperature_K'].shape,(64,))
            with self.assertRaises(ValueError):b.save(p,self.dom)
if __name__=='__main__':unittest.main()
