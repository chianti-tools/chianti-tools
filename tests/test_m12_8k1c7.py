import unittest,tempfile
from pathlib import Path
import numpy as np
from chianti_tools.rt import hydrogenic_coefficients as c
class TestTables(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.p=Path(self.tmp.name);c.clear_cache()
  a={"T_K":[100.,200.,400.,800.],"coefficient":[1.,2.,4.,8.],"status":[1,1,2,2],"interpolation_intervals":[True,False,False],"unit":"erg cm3 s-1"}
  data=c.canonical({"schema":c.SCHEMA,"version":c.VERSION,"series":{"x":a}})
  manifest=c.canonical({"schema":c.SCHEMA,"version":c.VERSION,"data_file":"coefficients.json","data_sha256":c.digest(data),"evaluator_sha256":c.digest(Path(c.__file__).read_bytes()),"redistribution_cleared":False})
  (self.p/'manifest.json').write_bytes(manifest);(self.p/'coefficients.json').write_bytes(data);self.h=c.digest(manifest)
 def tearDown(self):self.tmp.cleanup()
 def table(self):return c.load(self.p,self.h)
 def test_exact(self):
  v,s=self.table().evaluate("x",[100,200,400,800]);np.testing.assert_array_equal(v,[1,2,4,8]);np.testing.assert_array_equal(s,[1,1,2,2])
 def test_no_default_interpolation(self):self.assertEqual(self.table().evaluate("x",150)[1],0)
 def test_allowed(self):
  v,s=self.table().evaluate("x",150,interpolate=True);self.assertAlmostEqual(float(v),1.5);self.assertEqual(s,5)
 def test_scope_gap(self):self.assertEqual(self.table().evaluate("x",300,interpolate=True)[1],0)
 def test_failed_interval(self):self.assertEqual(self.table().evaluate("x",600,interpolate=True)[1],0)
 def test_invalid(self):
  v,s=self.table().evaluate("x",[0,-1,99,801,np.nan,np.inf],interpolate=True);self.assertTrue(np.isnan(v).all());self.assertTrue((s==0).all())
 def test_missing_key(self):self.assertEqual(self.table().evaluate("bad",100)[1],0)
 def test_cache_reuse(self):self.assertIs(self.table(),self.table())
 def test_cache_tamper(self):
  self.table();p=self.p/'coefficients.json';p.write_bytes(p.read_bytes()+b' ')
  with self.assertRaises(ValueError):self.table()
 def test_manifest_tamper(self):
  p=self.p/'manifest.json';p.write_bytes(p.read_bytes()+b' ')
  with self.assertRaises(ValueError):self.table()
 def test_readonly(self):
  with self.assertRaises(ValueError):self.table().series["x"].coefficient.setflags(write=True)
 def test_shape(self):self.assertEqual(self.table().evaluate("x",[[100,200]])[0].shape,(1,2))
if __name__=="__main__":unittest.main()
