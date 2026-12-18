import unittest
import numpy as np
from chianti_tools.rt import bhw_hydrogenic_emission as b
from chianti_tools.rt.state import IonLayout
class Fake:
 def evaluate(self,key,t,interpolate=False):
  if key.startswith("Z2/A/impact"):return np.full(t.shape,np.nan),np.zeros(t.shape,np.uint8)
  return np.full(t.shape,2.),np.full(t.shape,2,np.uint8)
class Tests(unittest.TestCase):
 def setUp(self):
  self.l=IonLayout((1,2));self.f=np.array([[.2,.8,.1,.3,.6]])
  self.args=(np.array([1e4]),np.array([10.]),np.array([2.]),self.f,np.array([3.]),self.l,[1,.1],Fake())
 def test_finite_model_opt_in(self):
  v,s=b.synthesize(*self.args);self.assertTrue(np.isnan(v).all());self.assertTrue((s==0).all())
 def test_parent_HII(self):
  v,s=b.synthesize(*self.args,allow_finite_model=True);self.assertAlmostEqual(v[0,0,0],32.)
 def test_neutral_H(self):
  v,s=b.synthesize(*self.args,allow_finite_model=True);self.assertAlmostEqual(v[0,0,1],8.)
 def test_parent_HeIII(self):
  v,s=b.synthesize(*self.args,allow_finite_model=True);self.assertAlmostEqual(v[0,4,0],2.4)
 def test_no_He_impact(self):
  v,s=b.synthesize(*self.args,allow_finite_model=True);self.assertTrue(np.isnan(v[0,4:,1]).all())
 def test_density(self):
  a=list(self.args);a[2]=np.array([101.]);v,s=b.synthesize(*a,allow_finite_model=True);self.assertTrue(np.isnan(v).all())
 def test_aggregation(self):
  v,s=b.synthesize(*self.args,allow_finite_model=True);p=np.zeros((1,6,2));c=p.copy();n=p.copy();b.accumulate(np.array([0]),self.args[4],v,s,p,c,n);self.assertEqual(p[0,0,0],96);self.assertEqual(c[0,4,1],0)
 def test_genuine_zero(self):
  a=list(self.args);a[2]=np.array([0.]);v,s=b.synthesize(*a,allow_finite_model=True);self.assertEqual(v[0,0,0],0);self.assertGreater(s[0,0,0],0)
 def test_invalid_fraction(self):
  a=list(self.args);a[3]=self.f*.5
  with self.assertRaises(ValueError):b.synthesize(*a)
 def test_extension(self):
  v,s=b.extra_eval({"T_K":[1.,4.],"coefficient":[2.,8.],"intervals":[True]},np.array([1.,2.,8.]));self.assertAlmostEqual(v[1],4.);self.assertEqual(s.tolist(),[7,8,0])
 def test_projection(self):
  p=np.ones((2,2,2,1,1));v=np.ones_like(p);out=b.project(p,v,[np.arange(3.)]*3)
  for i,c,l in out.values():self.assertAlmostEqual(float(i.sum()),8/(4*np.pi));self.assertTrue((c==1).all());self.assertEqual(l.sum(),8)
 def test_missing_projection(self):
  p=np.zeros((2,2,2,1,1));out=b.project(p,p,[np.arange(3.)]*3);self.assertTrue(np.isnan(out["x"][0]).all())
if __name__=="__main__":unittest.main()
