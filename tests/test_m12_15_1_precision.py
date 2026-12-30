"""Focused qualification harness checks, no external atomic database."""
import unittest, sys, tempfile
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/amr'))
from qualify_m12_15_1 import expected,filecheck,sha,population,transport,decimal_slab
class AuditTests(unittest.TestCase):
    def test_digest_guard(self):
        with self.assertRaises(ValueError):expected('x'*64)
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as d:
            root=Path(d);p=root/'a';p.write_bytes(b'a');h=sha(p);filecheck(root,'a',h)
            p.write_bytes(b'b')
            with self.assertRaises(ValueError):filecheck(root,'a',h)
            with self.assertRaises(ValueError):filecheck(root,'../a',h)
    def test_population_charge_and_normalization(self):
        f=np.array([[.25,.75],[.5,.5]]);nh=np.array([2.,4.])
        self.assertEqual(population(f,nh,[1.5,2.],[1],[1.])['charge'],0)
        with self.assertRaises(ValueError):population(f,nh,[1.5,2.1],[1],[1.])
        with self.assertRaises(ValueError):population(f*.5,nh,[1.5,2.],[1],[1.])
    def test_transport_signed_and_zero(self):
        k=np.array([[.5,0.],[1.,0.]]);inc=np.array([2.,0.]);w=np.array([1.,2.])
        face=np.exp(-np.vstack([np.zeros(2),np.cumsum(k*w[:,None],axis=0)]))*inc
        dep=face[:-1]*(-np.expm1(-k*w[:,None]))
        self.assertLess(transport(w,k,inc,face,dep),2e-15)
        dep[0,1]=1e-4
        with self.assertRaises(ValueError):transport(w,k,inc,face,dep)
        dep[0,1]=-1.
        with self.assertRaises(ValueError):transport(w,k,inc,face,dep)
    def test_decimal_thin_and_thick(self):
        self.assertEqual(decimal_slab(0),(2.,6.))
        self.assertGreater(decimal_slab(1e-15)[1],5.99999999999999)
        self.assertEqual(decimal_slab(1000),(0.,.006))

if __name__=='__main__':unittest.main()
