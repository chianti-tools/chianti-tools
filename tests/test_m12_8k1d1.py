import unittest,tempfile
from pathlib import Path
import numpy as np
from chianti_tools import io
from chianti_tools.rt import bhw_xray_inventory as x
from chianti_tools.rt.state import IonLayout
class Tests(unittest.TestCase):
 def setUp(self):
  self.layout=IonLayout((1,2,26))
  self.ab=np.array([1.,.1,.001])
  self.f=np.zeros((1,self.layout.nstages))
  for z,q in [(1,1),(2,2),(26,25)]:self.f[0,self.layout.stage_index(z,q)]=1
  self.args=[np.array([1e8]),np.array([2.]),np.array([2.45]),self.f,np.array([3.]),self.layout,self.ab]
 def test_charge_weights(self):
  stage,h,m=x.charge_em_weights(*self.args)
  self.assertAlmostEqual(h,2.45*2*3*1.4)
  self.assertAlmostEqual(m,2.45*2*3*.001*625)
  self.assertAlmostEqual(stage[self.layout.stage_index(26,25)],2.45*2*3*.001)
 def test_neutral_metal_not_weighted(self):
  a=self.args.copy();f=self.f.copy();f[0,self.layout.stage_index(26,25)]=0;f[0,self.layout.stage_index(26,0)]=1;a[3]=f;a[2]=np.array([2.4]);self.assertEqual(x.charge_em_weights(*a)[2],0)
 def test_bad_ne(self):
  a=self.args.copy();a[2]=np.array([2.])
  with self.assertRaises(ValueError):x.charge_em_weights(*a)
 def test_bad_norm(self):
  a=self.args.copy();a[3]=self.f*.5
  with self.assertRaises(ValueError):x.charge_em_weights(*a)
 def test_negative_vol(self):
  a=self.args.copy();a[4]=np.array([-1.])
  with self.assertRaises(ValueError):x.charge_em_weights(*a)
 def test_candidate_mapping(self):
  lev=[io.Level(1,"ground","1S",1,"S",0,1,0,0,0),io.Level(2,"upper","1P",1,"P",1,3,1e7,1e7,1e7)]
  rad=[io.RadiativeTransition(1,2,-1.85,1.,2.)]
  col=[io.CollisionTransition(1,2,1,1,1,2,1,np.array([0.,1.]),np.array([1.,1.]),"scups")]
  r=x.candidate_rows(lev,rad,col,1.83,1.88)[0]
  self.assertTrue(r["wavelength_theoretical"]);self.assertTrue(r["direct_collision_pair"]);self.assertEqual(r["status"],"candidate_only_requires_physical_identification")
 def test_bad_mapping(self):
  lev=[io.Level(1,"ground","1S",1,"S",0,1,0,0,0)]
  with self.assertRaises(ValueError):x.candidate_rows(lev,[io.RadiativeTransition(1,2,1.85,1,2)],[],1.83,1.88)
 def test_missing_reference(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/"VERSION").write_text("11.0.2")
   r=x.inventory(p,p)
   self.assertEqual(len(r["ions"]),6);self.assertTrue(all(i["status"]=="missing_required_data" for i in r["ions"]));self.assertFalse(r["hot_metal_continuum_qualified"])
 def test_wrong_version(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/"VERSION").write_text("10.1")
   with self.assertRaises(ValueError):x.inventory(p,p)
 def test_live_like_fixture(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/"VERSION").write_text("11.0.2");q=p/"fe"/"fe_25";q.mkdir(parents=True)
   (q/"fe_25.elvlc").write_text("1 1s2 1 S 0.0 0.0 0.0\n2 1s2p 1 P 1.0 54054054 54054054\n-1\n")
   (q/"fe_25.wgfa").write_text("1 2 1.8500 1.0 1.0e12\n-1\n")
   (q/"fe_25.scups").write_text("1 2 500 1 1 3 2 1\n0.0 0.5 1.0\n1.0 1.0 1.0\n-1\n")
   inv=x.inventory(p,p)
   row=next(q for q in inv["ions"] if q["label"]=="FeXXV")
   self.assertEqual(row["counts"],dict(levels=2,radiative=1,collision=1))
   self.assertEqual(inv["candidate_ion_count"],1)
   self.assertFalse(inv["all_priority_data_present"])
   self.assertTrue(row["candidates"][0]["direct_collision_pair"])
