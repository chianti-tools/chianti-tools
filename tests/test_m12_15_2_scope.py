"""New tests for the audit contract only; no solver imports or campaign replay."""
import importlib.util
from pathlib import Path
import tempfile
import unittest

P = Path(__file__).resolve().parents[1]/"qualification/amr/qualify_m12_15_2.py"
S = importlib.util.spec_from_file_location("scope_audit",P)
q = importlib.util.module_from_spec(S); S.loader.exec_module(q)

class ScopeTests(unittest.TestCase):
    def test_nonpass_is_not_equivalent_to_pass(self):
        self.assertTrue(q.metric_check("NOT_MET","eq","NOT_MET"))
        self.assertFalse(q.metric_check("MET","eq","NOT_MET"))
        self.assertFalse(q.metric_check(0,"eq",False))
    def test_bound_rejects_nonfinite_and_bool(self):
        for v in (float("nan"),float("inf"),True,-1,1.1):
            self.assertFalse(q.metric_check(v,"max",1))
        self.assertTrue(q.metric_check(1.,"max",1))
    def test_convergence_requires_decrease(self):
        self.assertTrue(q.metric_check([.1,.01],"decreasing_final",.02))
        for x in ([.01,.02],[.1,.03],[.01],[.1,0],[.1,float("nan")]):
            self.assertFalse(q.metric_check(x,"decreasing_final",.02))
    def test_manifest_and_changed_bytes_refused(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);f=root/"test";f.write_text("original")
            m=root/"manifest";m.write_text('{"test":"'+q.sha(f)+'"}')
            self.assertEqual(len(q.verify_manifest(root,"manifest",q.sha(m))),1)
            with self.assertRaises(ValueError):q.verify_manifest(root,"manifest","0"*64)
            f.write_text("changed")
            with self.assertRaises(ValueError):q.verify_manifest(root,"manifest",q.sha(m))
    def test_bad_path_and_symlink(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);(root/"link").symlink_to(root)
            for p in ("../escape","/absolute","link/x","a//b"):
                with self.assertRaises(ValueError):q.path_for(root,p)
    def test_duplicate_nonfinite_json_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"data"
            for s in ('{"x":1,"x":2}','{"x":NaN}'):
                p.write_text(s)
                with self.assertRaises(ValueError):q.load(p)
    def test_missing_receipt_field(self):
        self.assertEqual(q.field({"array":[{"v":2}]},["array",0,"v"]),2)
        with self.assertRaises(ValueError):q.field({"x":1},["y"])
    def test_exceptions_kept(self):
        rr=list(q.exceptions({"speedup_targets":{"small":"NOT_MET"},
                "physical_diffuse_qualified":False,"deferred":{"status":"DEFERRED_SECOND_PAIR"},
                "x":5}))
        self.assertEqual([x["value"] for x in rr],["DEFERRED_SECOND_PAIR",False,"NOT_MET"])
    def test_extension_rejects_drift(self):
        base={str(i):"a"*64 for i in range(2021)}
        cand=dict(base);cand[q.BASE]=q.BASE_SHA
        for p in (q.REGISTER,"qualification/amr/qualify_m12_15_2.py",
                  "qualification/amr/run_m12_15_2.sh","tests/test_m12_15_2_scope.py",
                  "docs/M12.15.2-Technical-Development-Record.md","docs/M12.15.2-workstation.md"):
            cand[p]="b"*64
        self.assertEqual(len(q.validate_extension(base,cand,q.BASE_SHA)),6)
        cand["0"]="c"*64
        with self.assertRaises(ValueError):q.validate_extension(base,cand,q.BASE_SHA)
if __name__=="__main__":unittest.main()
