"""Freeze infrastructure regression; no previous scientific qualifier is executed."""
import json
import sys
import tempfile
import unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'qualification/rt'))
import qualify_m12_7h as H

class TestFreezeH(unittest.TestCase):
    def test_chain(self):
        r,a=H.verify_chain()
        self.assertEqual(len(r),8)
        self.assertEqual(r['m12_7g']['gates'],41)
        self.assertEqual(sum(x['focused_tests'] for x in r.values()),116)
    def test_active(self):
        r=H.active_manifest()
        self.assertEqual(set(r['changed']),H.TRANSITION)
        self.assertEqual(r['entries'],r['unchanged'])
    def test_original_bytes(self):
        m=H.read_json(H.receipt_dir(ROOT,'m12_7g')/'source-manifest.json')
        for k in H.TRANSITION:
            self.assertEqual(H.digest(H.historical_file(ROOT,k)),m[k])
            self.assertNotEqual(H.digest(ROOT/k),m[k])
    def test_version(self):
        import chianti_tools
        self.assertEqual(chianti_tools.__version__,H.version_check())
    def test_j_view(self):
        with H.historical_j_view() as v:
            self.assertEqual(H.J.active_manifest(v)['entries'],1187)
            self.assertEqual(H.J.verify_chain(v)[0]['i']['unchanged'],1174)
    def test_missing_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError,'missing accepted archive'):
                H.original_archives({'a':{'archive':'not-present.tar.gz'}},[Path(tmp)])
    def test_archive_reject_bad_digest(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);(p/'x.tar.gz').write_bytes(b'bad')
            with self.assertRaises(ValueError):
                H.original_archives({'a':{'archive':'x.tar.gz','archive_sha256':'0'*64,'member_sha256':{}}},[p])
    def test_bad_historical_path(self):
        with self.assertRaises(ValueError):H.historical_file(ROOT,'../escape')
    def test_exact_predecessor_gate(self):
        self.assertEqual(H.CHAIN[-1][1],H.digest(H.receipt_dir(ROOT,'m12_7g')/'acceptance.json'))
    def test_regression_minimum(self):
        self.assertEqual(H.MIN_TESTS,1621)
if __name__=='__main__':unittest.main()
