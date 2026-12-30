"""Focused M12.13.6 tests; no historical campaign replay."""
import os,tempfile,unittest,sys
from pathlib import Path
import numpy as np
from chianti_tools.rt import SlabColumn,run_slab_columns
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qualification/amr"))
from qualify_m12_13_6 import fixture,parity

class BatchTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(dir=os.getcwd());self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name);self.k,self.c=fixture(4,16,3)
        explicit=os.environ.get("CHIANTI_M12136_LIBRARY")
        self.lib=explicit or str(Path(__file__).resolve().parents[1]/"src/chianti_tools/cpp/libctrt.so")
        if explicit is None and not Path(self.lib).is_file():
            self.skipTest("build libctrt.so or set CHIANTI_M12136_LIBRARY")
    def runbatch(self,d=None,**kw):
        return run_slab_columns(d or self.root/"run",self.k,self.c,**(dict(library=self.lib,order=8)|kw))
    def test_immutable_input_and_invalid(self):
        c=self.c[0]
        with self.assertRaises(ValueError):c.absorption_cm1.setflags(write=True)
        with self.assertRaises(ValueError):SlabColumn("bad",1,-c.absorption_cm1,c.scattering_cm1,c.emission,c.left,c.right)
        with self.assertRaises(ValueError):SlabColumn("bad",0,c.absorption_cm1,c.scattering_cm1,c.emission,c.left,c.right)
    def test_resource_preflight(self):
        with self.assertRaisesRegex(ValueError,"workspace"):self.runbatch(max_workspace_bytes=1,workers=2)
        self.assertFalse((self.root/"run").exists())
        with self.assertRaises(ValueError):self.runbatch(workers=33)
        with self.assertRaises(ValueError):self.runbatch(workers=8,native_threads=16)
    def test_order_and_duplicate(self):
        with self.assertRaises(ValueError):self.runbatch(order=3)
        self.c.append(self.c[0])
        with self.assertRaisesRegex(ValueError,"duplicate"):self.runbatch()
    def test_complete_and_noop(self):
        a=self.runbatch();b=self.runbatch(workers=2)
        self.assertEqual(a["computed"],3);self.assertEqual(b["computed"],0)
        self.assertEqual(b["reused"],3);self.assertEqual(a["completion"],b["completion"])
    def test_parallel_parity(self):
        a=self.root/"a";b=self.root/"b"
        self.runbatch(a);self.runbatch(b,workers=2)
        self.assertEqual(parity(a,b,3)[0],0)
    def test_interrupt_restart(self):
        with self.assertRaises(InterruptedError):self.runbatch(_interrupt_after=1)
        d=self.root/"run";self.assertFalse((d/"complete.json").exists())
        (d/".pending-abandoned").write_bytes(b"partial")
        a=self.runbatch(workers=2)
        self.assertEqual((a["reused"],a["computed"]),(1,2))
    def test_corrupt_record(self):
        self.runbatch();p=self.root/"run/000001.json";p.write_text("{}")
        with self.assertRaises(ValueError):self.runbatch()
    def test_foreign_identity(self):
        self.runbatch()
        with self.assertRaisesRegex(ValueError,"identity"):self.runbatch(order=16)
        self.c.reverse()
        with self.assertRaisesRegex(ValueError,"identity"):self.runbatch()
    def test_missing_completed_and_orphan(self):
        self.runbatch();(self.root/"run/000000.json").unlink()
        with self.assertRaisesRegex(ValueError,"completion"):self.runbatch()
        d=self.root/"orphan";d.mkdir();(d/"000000.json").write_text("{}")
        with self.assertRaisesRegex(ValueError,"orphan"):self.runbatch(d)
    def test_failed_solver_no_promotion(self):
        with self.assertRaises(RuntimeError):self.runbatch(max_iterations=1)
        d=self.root/"run";self.assertFalse((d/"complete.json").exists())
        self.assertEqual(list(d.glob("[0-9]*.json")),[])
if __name__=="__main__":unittest.main()
