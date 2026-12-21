import unittest
import numpy as np
from chianti_tools.rt.bhw_ppv import deposit,pixel_ids,moments,channel_moments
from chianti_tools.rt.bhw_velocity_profiles import profile
class TestPPV(unittest.TestCase):
    def test_axes(self):
        i=np.ravel_multi_index(([1],[2],[3]),(4,4,4))
        self.assertEqual([pixel_ids(i,4,a)[0] for a in range(3)],[11,7,6])
    def test_marginal(self):
        j=np.array([0,1,0,3]);v=np.array([1.,-9,4,0]);s=np.array([2.,0,3,0]);p=np.array([4.,1,3,1]);e=np.linspace(-5,5,21)
        q=deposit(j,v,s,p,e,4);r=profile(v,s,p,e)
        for k in ('bulk','thermal','bulk_tails','thermal_tails'):np.testing.assert_allclose(q[k].sum(0),r[k],rtol=1e-12,atol=1e-15)
    def test_pixel_closure(self):
        q=deposit([0,1,1],[0,3,5],[1,1,1],[4,7,2],[-1,1],3)
        for k in ('bulk','thermal'):np.testing.assert_allclose(q[k].sum(1)+q[k+'_tails'].sum(1),[4,9,0])
    def test_mixture(self):
        q=deposit([0,0],[-2,2],[1,3],[1,1],[-10,10],2);m=moments(q['raw_moments'])
        np.testing.assert_allclose(m[:,0],[2,0,2,np.sqrt(5),3]);self.assertTrue(np.isnan(m[1:,1]).all())
    def test_channel(self):
        c=np.array([[0.,2,2],[0,0,0]]);m=channel_moments(c,np.array([-3.,-1,1,3]))
        np.testing.assert_allclose(m[:,0],[4,1,1]);self.assertTrue(np.isnan(m[1:,1]).all())
    def test_zero(self):
        q=deposit([1],[0],[2],[0],[-1,1],2);self.assertEqual(q['thermal'].sum(),0)
    def test_edge(self):
        q=deposit([0,0],[-1,1],[0,0],[1,2],[-1,0,1],1);np.testing.assert_array_equal(q['thermal'],[[1,2]])
    def test_invalid(self):
        for j,s,p in [([2],[1],[1]),([0],[-1],[1]),([0],[1],[-1])]:
            with self.assertRaises(ValueError):deposit(j,[0],s,p,[-1,1],2)
    def test_nested(self):
        e=np.linspace(-10,10,41);a=deposit([0,0,1],[1,3,-2],[2,5,1],[1,2,3],e,2);b=deposit([0,0,1],[1,3,-2],[2,5,1],[1,2,3],e[::2],2)
        np.testing.assert_allclose(a['thermal'].reshape(2,-1,2).sum(-1),b['thermal'],rtol=1e-12)

    def test_sparse_roundtrip(self):
        import tempfile
        from pathlib import Path
        from scipy.sparse import csr_matrix
        from chianti_tools.rt.bhw_ppv import load_cube
        a=deposit([0,1],[0.,2.],[1.,1.],[1.,3.],[-3,0,3],4)
        b=deposit([1,2],[2.,-1.],[2.,1.],[5.,2.],[-3,0,3],4)
        d={'shape':[2,2,2,2]}
        for k in ('bulk','thermal'):
            for ph,x in [('warm_PIE',a),('hot_CIE',b)]:
                c=csr_matrix(x[k]);prefix=k+'_'+ph
                d.update({prefix+'_data':c.data,prefix+'_indices':c.indices,prefix+'_indptr':c.indptr})
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'cube.npz';np.savez_compressed(p,**d)
            for k in ('bulk','thermal'):
                np.testing.assert_equal(load_cube(p,'warm_PIE',k).reshape(4,2),a[k])
                np.testing.assert_equal(load_cube(p,'combined',k).reshape(4,2),a[k]+b[k])
