"""Focused integrated freeze infrastructure tests, no science replay."""
import hashlib
import importlib.util
import json
from pathlib import Path
import tarfile
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
SPEC=importlib.util.spec_from_file_location('m126j',ROOT/'qualification/rt/qualify_m12_6j.py')
J=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(J)

# Only the source-identity checks use the reconstructed immutable J view.
# All other regression assertions remain unchanged.
import sys
sys.path.insert(0, str(ROOT/'qualification/rt'))
from qualify_m12_7h import historical_j_view

class TestFreeze(unittest.TestCase):
    def test_chain(self):
        with historical_j_view(ROOT) as prior:
            rows,receipts=J.verify_chain(prior)
        self.assertEqual(list(rows),['ab','c','d','e','f','g','h','i'])
        self.assertEqual(rows['i']['unchanged'],1174)
        self.assertEqual(len(rows['h']['external_members']),34)
        self.assertEqual(len(rows['i']['external_members']),4)
        self.assertEqual(sum(x['gates'] for x in rows.values()),200)
        self.assertEqual(sum(x['focused_tests'] for x in rows.values()),140)

    def test_active_manifest(self):
        with historical_j_view(ROOT) as prior:
            v=J.active_manifest(prior)
        self.assertGreater(v['entries'],1174)
        self.assertEqual(v['entries'],v['unchanged'])
        self.assertFalse(v['changed_documentation'])

    def test_manifest_tamper(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'a').write_bytes(b'a')
            m={'a':J.digest(p/'a')}
            self.assertEqual(J.manifest_check(p,m)['unchanged'],1)
            (p/'a').write_bytes(b'b')
            with self.assertRaisesRegex(ValueError,'manifest mismatch'):J.manifest_check(p,m)

    def test_manifest_documentation_exception(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'README.md').write_text('before')
            m={'README.md':J.digest(p/'README.md')}
            (p/'README.md').write_text('after')
            self.assertEqual(J.manifest_check(p,m,{'README.md'})['changed_documentation'],['README.md'])
            (p/'README.md').unlink()
            with self.assertRaises(ValueError):J.manifest_check(p,m,{'README.md'})

    def test_path_rejection(self):
        for name in ('../file','/file','a/../b','a//b','a/./b',''):
            with self.assertRaises(ValueError):J.valid_path(name)

    def test_json_rejects_duplicate_and_nan(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'j.json'
            for text in ('{"a":1,"a":2}','{"a":NaN}'):
                p.write_text(text)
                with self.assertRaises(ValueError):J.read_json(p)

    def test_failed_receipt_rejected(self):
        for q in ({'pass':False,'gates':{'a':True}},{'pass':True,'gates':{'a':False}},
                  {'pass':True,'gates':{'a':1}},{'pass':True,'gates':{}}):
            with self.assertRaises(ValueError):J.gate_report(q,1)
        J.gate_report({'pass':True,'gates':{'a':True}},1)

    def test_archive_member_integrity(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'a').write_bytes(b'abc')
            with tarfile.open(p/'a.tar.gz','w:gz') as t:t.add(p/'a',arcname='a')
            self.assertEqual(J.verify_original(p/'a.tar.gz',J.digest(p/'a.tar.gz'),{'a':J.sha_bytes(b'abc')}),1)
            with self.assertRaises(ValueError):J.verify_original(p/'a.tar.gz',J.digest(p/'a.tar.gz'),{'a':J.sha_bytes(b'bad')})
            with self.assertRaises(ValueError):J.verify_original(p/'a.tar.gz','0'*64,{'a':J.sha_bytes(b'abc')})

    def test_archive_duplicate_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'a').write_bytes(b'abc')
            with tarfile.open(p/'a.tar.gz','w:gz') as t:
                t.add(p/'a',arcname='a');t.add(p/'a',arcname='a')
            with self.assertRaisesRegex(ValueError,'duplicate'):J.verify_original(p/'a.tar.gz',J.digest(p/'a.tar.gz'),{'a':J.sha_bytes(b'abc')})

    def test_pytest_summary(self):
        q=J.parse_pytest('progress\n=== 1507 passed, 26 subtests passed in 70.2s ===\n',1507)
        self.assertEqual((q['passed'],q['subtests_passed']),(1507,26))
        for s in ('1506 passed in 1s','1507 passed, 1 skipped in 1s','1507 passed, 1 failed in 1s','no tests ran'):
            with self.assertRaises(ValueError):J.parse_pytest(s,1507)

    def test_collection(self):
        self.assertEqual(J.parse_collect('x\n1507 tests collected in 2s'),1507)
        with self.assertRaises(ValueError):J.parse_collect('no tests ran')

    def test_junit(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'x.xml'
            p.write_text('<testsuites><testsuite tests="1" failures="0" errors="0" skipped="0"><testcase name="a"/></testsuite></testsuites>')
            self.assertEqual(J.junit_clean(p),1)
            p.write_text('<testsuites><testsuite tests="1" failures="0" errors="0" skipped="1"><testcase name="a"><skipped/></testcase></testsuite></testsuites>')
            with self.assertRaises(ValueError):J.junit_clean(p)

if __name__=='__main__':unittest.main()
