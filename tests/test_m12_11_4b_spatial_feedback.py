import os,sys,json,tempfile,unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.amr_spatial_feedback import geometry,local_paths,solve_spatial
from chianti_tools.rt.amr_batched_equilibrium import BatchedEquilibrium
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/amr'))
from qualify_m12_11_4 import manufactured
from qualify_m12_11_4b import read

class Serial:
    rank=0;size=1
    def allgather(self,x):return [x]
    def allreduce(self,x):return x
    def gather(self,x,root=0):return [x]

def mesh(hole=False):
    ix=np.indices((2,2,2)).reshape(3,-1).T
    if hole:ix=ix[:-1]
    return LeafMesh(np.zeros(3),np.ones(3)*1e19,np.full(3,2),np.zeros(len(ix),int),ix,allow_holes=hole)
O=np.array([.01,.02,.03])*1e19

class GeometryTests(unittest.TestCase):
    def test_missing_gas_rejected(self):
        with self.assertRaises(ValueError):geometry(mesh(True),O)
    def test_source_target_collision(self):
        m=mesh()
        with self.assertRaises(ValueError):geometry(m,m.centers_cm[0])
    def test_cross_owner_path_length(self):
        m=mesh();rays,r=geometry(m,O)
        a,n=local_paths(m,rays,0,4);b,k=local_paths(m,rays,4,8)
        self.assertGreater(n,0);self.assertGreater(k,0)
        np.testing.assert_allclose([x[1].sum()+y[1].sum() for x,y in zip(a,b)],r,rtol=2e-12)
    def test_segment_budget(self):
        m=mesh();rays,_=geometry(m,O)
        with self.assertRaises(MemoryError):local_paths(m,rays,0,8,max_segments=1)

@unittest.skipUnless(os.environ.get('CHIANTI_M12114B_LIBRARY'),'native library required')
class FeedbackTests(unittest.TestCase):
    def setUp(self):
        t,ab,k,s,g,j,q,e,_=manufactured()
        self.solver=BatchedEquilibrium(t,ab,k,library=os.environ['CHIANTI_M12114B_LIBRARY'],batch_rows=4)
        self.spec=(s,g,j,q,e);self.m=mesh();self.T=np.full(8,1e4);self.nh=np.ones(8)
    def solve(self,out,**kw):
        return solve_spatial(Serial(),self.m,O,self.T,self.nh,self.solver,*self.spec,1e19,out,identity={'test':True},**kw)
    def test_restart(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);x=self.solve(p/'pause',stop_after=2);self.assertEqual(x['status'],'PAUSED')
            y=self.solve(p/'finish',resume=p/'pause');z=self.solve(p/'direct')
            self.assertEqual(y['status'],'CONVERGED');self.assertEqual(y['iteration'],z['iteration'])
            _,a=read(p/'finish');_,b=read(p/'direct')
            np.testing.assert_array_equal(a['fractions'],b['fractions'])
            np.testing.assert_array_equal(a['ionic_columns_cm2'],b['ionic_columns_cm2'])
    def test_fail_closed(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);self.assertEqual(self.solve(p/'non',max_iterations=1)['status'],'NONCONVERGED')
            with self.assertRaises(MemoryError):self.solve(p/'budget',max_work_bytes=1)
            self.T[0]=1e9
            with self.assertRaises(ValueError):self.solve(p/'invalid')
if __name__=='__main__':unittest.main()
