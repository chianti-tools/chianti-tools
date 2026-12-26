"""New ray-tube feedback focus only; no historical campaign."""
import os,sys,tempfile,unittest,json
from pathlib import Path
import numpy as np
from chianti_tools.rt.amr_opacity_feedback import validate_path,field_tile,spectral_contract,solve_tube,_read_checkpoint
from chianti_tools.rt.amr_batched_equilibrium import BatchedEquilibrium
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/amr'))
from qualify_m12_11_4 import manufactured

class Serial:
    rank=0;size=1
    def allgather(self,x):return [x]
    def allreduce(self,x):return x
    def gather(self,x,root=0):return [x]

def path():
    return np.arange(4),np.arange(4)*1e18,np.arange(1,5)*1e18,np.full(4,1e4),np.ones(4)

class TestTransport(unittest.TestCase):
    def test_reject_gaps_overlap_duplicate(self):
        ids,a,b,T,nh=path()
        for aa in (a+np.array([0,1e17,0,0]),a-np.array([0,1e17,0,0])):
            with self.assertRaises(ValueError):validate_path(ids,aa,b,T,nh)
        with self.assertRaises(ValueError):validate_path(np.zeros(4,int),a,b,T,nh)
        validate_path(ids,a,b,T,nh)

    def test_analytic_two_group(self):
        c=np.array([[1.,3.],[2.,1.]])
        before=np.array([[0.,0.],[1.,3.]])
        sig=np.array([[1.,.01],[.3,.02]])
        q=np.array([7.,9.]);e=np.array([11.,21.])
        mid,aq,ae,oq,oe,tau=field_tile(before,c,sig,q,e)
        np.testing.assert_allclose(mid,q*np.exp(-((before+.5*c)@sig)))
        np.testing.assert_allclose(oq[-1],q*np.exp(-c.sum(0)@sig))
        np.testing.assert_allclose(oq[-1]+aq.sum(0),q,rtol=2e-15)
        np.testing.assert_allclose(oe[-1]+ae.sum(0),e,rtol=2e-15)

    def test_thin_loss_resolved(self):
        c=np.array([[1e-19]]);sig=np.ones((1,1))
        _,aq,ae,oq,oe,_=field_tile(np.zeros_like(c),c,sig,np.ones(1),np.ones(1))
        self.assertEqual(float(aq[0,0]),1e-19)
        self.assertEqual(float(ae[0,0]),1e-19)

    def test_thick_finite(self):
        c=np.array([[1e6]]);q=np.ones(1)
        mid,aq,ae,oq,oe,_=field_tile(np.zeros_like(c),c,np.ones((1,1)),q,q)
        self.assertEqual(float(mid[0,0]),0.)
        self.assertEqual(float(aq[0,0]),1.)
        self.assertEqual(float(oq[0,0]),0.)

@unittest.skipUnless(os.environ.get('CHIANTI_M12114_LIBRARY'),'built native library required')
class TestFeedback(unittest.TestCase):
    def setUp(self):
        t,ab,keys,s,g,j,q,e,_=manufactured()
        self.solver=BatchedEquilibrium(t,ab,keys,library=os.environ['CHIANTI_M12114_LIBRARY'],batch_rows=4)
        self.spec=(s,g,j,q,e);self.comm=Serial()

    def solve(self,d,**kw):
        return solve_tube(self.comm,path(),self.solver,*self.spec,d,identity={'fixture':'unit'},**kw)

    def test_branch_event_closure(self):
        spectral_contract(self.solver,*self.spec)
        s,g,j,q,e=self.spec
        with self.assertRaises(AssertionError):spectral_contract(self.solver,s*2,g,j,q,e)

    def test_nonconvergence_and_checkpoint(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'first';r=self.solve(p,max_iterations=1)
            self.assertEqual(r['status'],'NONCONVERGED')
            m=json.loads((p/'CHECKPOINT.json').read_text())
            f=p/m['shards'][0]['file'];f.write_bytes(f.read_bytes()+b'bad')
            with self.assertRaises(ValueError):_read_checkpoint(p,r['signature'],path()[0],0,4)

    def test_restart_convergence_and_deposition(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);r=self.solve(p/'pause',stop_after=2);self.assertEqual(r['status'],'PAUSED')
            a=self.solve(p/'a',resume=p/'pause');b=self.solve(p/'b')
            self.assertEqual(a['status'],'CONVERGED');self.assertEqual(a['iteration'],b['iteration'])
            with np.load(p/'a/rank-000000.npz') as x,np.load(p/'b/rank-000000.npz') as y:
                np.testing.assert_array_equal(x['fractions'],y['fractions'])
                np.testing.assert_allclose(x['absorbed_photons_per_cm2_s'].sum(),a['photon_absorbed'],rtol=2e-15)
                np.testing.assert_allclose(x['absorbed_energy_erg_cm2_s'].sum(),a['energy_absorbed'],rtol=2e-15)

    def test_reject_unknown_temperature(self):
        ids,a,b,T,nh=path();T[1]=1e9
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(ValueError):solve_tube(self.comm,(ids,a,b,T,nh),self.solver,*self.spec,Path(d)/'x',identity={})

if __name__=='__main__':unittest.main()
