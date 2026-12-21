"""Manufactured integration guard tests; no plasma computation."""
import sys, tempfile, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qualification/rt"))
import qualify_m12_8l as q
class FreezeTests(unittest.TestCase):
    def test_exact_hash(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"checkpoint";p.write_bytes(b"frozen")
            q.check(p,q.sha(b"frozen"))
            p.write_bytes(b"changed")
            with self.assertRaises(ValueError):q.check(p,q.sha(b"frozen"))
    def test_mismatch(self):
        with self.assertRaises(ValueError):q.close([1.,2.],[1.,1.],"ledger")
    def test_nonfinite(self):
        with self.assertRaises(ValueError):q.close([np.nan],[np.nan],"ledger")
    def test_shape(self):
        with self.assertRaises(ValueError):q.close([1.],1.,"ledger")
    def test_zero(self):self.assertEqual(q.close([0.,1.],[0.,1.],"ledger"),0)
    def test_source_transition(self):self.assertEqual(len(q.source()),64)
if __name__=="__main__":unittest.main()
