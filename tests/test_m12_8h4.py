"""Focused H4 contract controls; no earlier qualification replay."""
import os,unittest
import numpy as np
from pathlib import Path
from chianti_tools.rt.state import IonLayout
from chianti_tools.rt.bhw_pie import FactorizedRadiation,solve_batch
from chianti_tools.rt.bhw_pie_h4 import solve_batch_h4
from chianti_tools.rt.fs10 import FS10Deposition
ROOT=Path(__file__).resolve().parents[1]
LIB=os.environ.get('CT_H4_LIB',str(ROOT/'src/chianti_tools/cpp/libctrt_h4.so'))
class Table:
    layout=IonLayout((1,2))
    def evaluate_balance(self,t):
        return np.tile([1e-12,0,2e-12,1e-12,0],(len(t),1)),np.tile([0,1e-12,0,2e-12,1e-12],(len(t),1))
class H4(unittest.TestCase):
    def setUp(self):
        self.table=Table();lay=self.table.layout
        dep=FS10Deposition(ROOT/'atomic/sec');ch=np.ones((len(dep.ionized_fraction),5,3))*1e-24
        self.rad=FactorizedRadiation(lay,np.array([1e-10,0,1e-10,1e-10,0]),((2,0,2),),np.array([1e-11]),ch,dep,np.zeros(5),np.array([1.,0,1.,1.,0]),{})
        self.t=np.array([1e4,2e4,1e5]);self.n=np.array([.1,1.,100.]);self.a=np.array([1.,.083]);self.d=np.array([1.,.01,1e-6])
    def call(self,**kw):return solve_batch_h4(self.table,self.t,self.n,self.a,self.d,self.rad,None,library=LIB,**kw)
    def test_parity(self):
        old=solve_batch(self.table,self.t,self.n,self.a,self.d,self.rad,None,library=LIB)
        for sch in ('static','dynamic','guided'):
            new=self.call(schedule=sch,threads=2)
            np.testing.assert_allclose(new.fractions,old.fractions,atol=1e-10,rtol=1e-8)
            np.testing.assert_allclose(new.electron_density,old.electron_density,rtol=1e-8)
    def test_invalid_density(self):
        self.n[0]=0
        with self.assertRaises(ValueError):self.call()
    def test_nonconvergence(self):
        with self.assertRaises(ValueError):self.call(maxiter=1)
    def test_invalid_schedule(self):
        with self.assertRaises(ValueError):self.call(schedule='invalid')
if __name__=='__main__':unittest.main()
