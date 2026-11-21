"""Host-independent tests for approval validation; no live publication."""
import copy
import unittest
from pathlib import Path
from unittest.mock import patch
from runtime_approval import verify

class ApprovalTest(unittest.TestCase):
    def setUp(self):
        self.t={"version":"0.3.135","run_id":"123","commit":"abc","distribution_hashes":{"wheel":"x"},
                "binaries":[{"wheel":"wheel","member":"a.dll","binary_sha256":"b",
                             "candidate_origins":[{"sha256_before_repair":"orig"}]}]}
        self.r=copy.deepcopy(self.t)
        self.r.update(status="APPROVED",reviewer="reviewer",source_access_reviewed=True,notices_reviewed=True,
                      lgpl_reviewed=True,publication_authorized=True,sources={"s":{"url":"https://example.org/src.tar.gz",
                      "sha256":"a"*64,"description":"test archive","source_and_patches_reviewed":True}})
        self.r["binaries"][0].update(origin_sha256="orig",package="package",review_notes="verified",source_ids=["s"])
    def check(self,r):
        with patch("runtime_approval.template",return_value=self.t),patch("runtime_approval.fetch_hash",return_value=("a"*64,123)):
            return verify(Path("."),r,"123","0.3.135","abc")
    def test_complete(self):
        self.assertEqual(self.check(self.r)["status"],"PASS")
    def test_incomplete(self):
        for key,value in (("status","PENDING"),("publication_authorized",False),("run_id","456"),("binaries",[]),("sources",{})):
            r=copy.deepcopy(self.r);r[key]=value
            with self.subTest(key=key),self.assertRaises(AssertionError):self.check(r)
    def test_mismatch(self):
        for key,value in (("binary_sha256","wrong"),("origin_sha256","wrong"),("source_ids",[])):
            r=copy.deepcopy(self.r);r["binaries"][0][key]=value
            with self.subTest(key=key),self.assertRaises(AssertionError):self.check(r)
    def test_source_hash(self):
        r=copy.deepcopy(self.r);r["sources"]["s"]["sha256"]="b"*64
        with self.assertRaises(AssertionError):self.check(r)
if __name__=="__main__":unittest.main()
