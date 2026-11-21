import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch
from consolidate_evidence import STAGING, collect, cleanup

class ConsolidationTest(unittest.TestCase):
    def test_cleanup_only_verified_current_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/"in"; out=Path(tmp)/"out"; verified=Path(tmp)/"download"
            root.mkdir()
            for name in STAGING:
                (root/name).mkdir()
                (root/name/"log.txt").write_text(name)
            (root/"release-wheel-linux-0.3.134").mkdir()
            (root/"release-wheel-linux-0.3.134"/"wheel.whl").write_text("wheel")
            env={"GITHUB_RUN_ID":"123","GITHUB_SHA":"abc","GITHUB_REPOSITORY":"owner/repo",
                 "JOB_RESULTS":json.dumps({k:{"result":"success"} for k in ("portable","python-compatibility","source","assemble")})}
            rows=[{"name":name,"id":i+1,"expired":False,"workflow_run":{"id":123}} for i,name in enumerate(sorted(STAGING))]
            rows.append({"name":"unrelated","id":999,"expired":False,"workflow_run":{"id":123}})
            with patch.dict(os.environ,env):
                collect(root,out)
                self.assertFalse(list(out.rglob("*.whl")))
                shutil.copytree(out,verified)
                with patch("consolidate_evidence.subprocess.check_output",return_value=json.dumps([{"artifacts":rows}])), patch("consolidate_evidence.subprocess.run") as run:
                    cleanup(root,out,verified)
                    self.assertEqual(run.call_count,len(STAGING))
                    self.assertNotIn("999",str(run.call_args_list))
                (verified/"candidate-source-evidence/log.txt").write_text("tampered")
                with patch("consolidate_evidence.subprocess.run") as run:
                    with self.assertRaises(AssertionError): cleanup(root,out,verified)
                    run.assert_not_called()

if __name__=="__main__":
    unittest.main()
