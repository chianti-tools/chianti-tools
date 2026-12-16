"""Focused checkpoint failure tests; MPI real-kernel fixture is in qualification driver."""
import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.bhw_uniform_population import commit,read,inventory,validate,paths
from chianti_tools.rt.bhw_pie import PopulationResult
from chianti_tools.rt.state import IonLayout

class CheckpointTests(unittest.TestCase):
    def setUp(self):
        self.t=tempfile.TemporaryDirectory();self.p=Path(self.t.name)
        self.identity={'plan':'fixture'}
        self.inputs=dict(ids=np.array([0,1]),solved_ids=np.array([0]),states=np.array([[1e4,10.,1e-19]]))
        zero=np.zeros(1)
        self.x=PopulationResult(np.array([[.5,.5]]),np.array([5.]),zero,zero,zero,np.ones(1,int),zero,0,0)
    def tearDown(self):self.t.cleanup()
    def test_roundtrip(self):
        validate(self.x,self.inputs['states'],IonLayout((1,)),np.array([1.]))
        commit(self.p,0,self.inputs,self.identity,self.x)
        self.assertEqual(inventory(self.p,2),[0])
        self.assertTrue(np.array_equal(read(self.p,0,self.inputs,self.identity).fractions,self.x.fractions))
    def test_wrong_identity(self):
        commit(self.p,0,self.inputs,self.identity,self.x)
        with self.assertRaises(ValueError):read(self.p,0,self.inputs,{'plan':'different'})
    def test_wrong_inputs(self):
        commit(self.p,0,self.inputs,self.identity,self.x)
        with self.assertRaises(ValueError):read(self.p,0,{**self.inputs,'ids':np.array([1,2])},self.identity)
    def test_orphan(self):
        paths(self.p,0)[0].touch()
        with self.assertRaises(ValueError):inventory(self.p,2)
    def test_corruption(self):
        commit(self.p,0,self.inputs,self.identity,self.x)
        with paths(self.p,0)[0].open('ab') as f:f.write(b'corrupt')
        with self.assertRaises(ValueError):read(self.p,0,self.inputs,self.identity)
    def test_no_overwrite(self):
        commit(self.p,0,self.inputs,self.identity,self.x)
        with self.assertRaises(ValueError):commit(self.p,0,self.inputs,self.identity,self.x)
    def test_charge(self):
        self.x.electron_density[:]=9
        with self.assertRaises(ValueError):validate(self.x,self.inputs['states'],IonLayout((1,)),np.array([1.]))
    def test_unknown(self):
        (self.p/'chunk-000000.npz.tmp').touch()
        with self.assertRaises(ValueError):inventory(self.p,2)

if __name__=='__main__':unittest.main()
