"""Public input-kit validation tests; no licensed data or MPI needed."""
from pathlib import Path
import importlib.util
import tempfile
import tarfile
import io
import hashlib
import unittest
from unittest.mock import patch

P=Path(__file__).resolve().parents[1]/"examples/bhw_uniform64/prepare_inputs.py"
spec=importlib.util.spec_from_file_location("bhw_example_inputs",P)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)

class ExampleInputTests(unittest.TestCase):
    def test_reference_manifest(self):
        d=m.manifest()
        self.assertEqual(len(d["archives"]),9)
        self.assertEqual(len(d["legacy_line_provenance"]),9)
        self.assertEqual(len(d["snapshot_sha256"]),64)
        self.assertEqual(d["xray_inventory_validation"]["counts"]["identified_components"],18)
        for spec in d["archives"].values():
            self.assertEqual(len(spec["sha256"]),64)
            for member in spec["members"].values():
                self.assertEqual(len(member["sha256"]),64)
                self.assertFalse(Path(member["file"]).is_absolute())
                self.assertNotIn("..",Path(member["file"]).parts)
    def test_authentication_no_overwrite(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);archive=root/"a.tar.gz";data=b"test"
            with tarfile.open(archive,"w:gz") as t:
                info=tarfile.TarInfo("private/one");info.size=len(data)
                t.addfile(info,io.BytesIO(data))
            ref={"archives":{"a.tar.gz":{"sha256":m.sha(archive),"members":{
                 "private/one":{"file":"one","sha256":hashlib.sha256(data).hexdigest()}}}}}
            with patch.object(m,"manifest",return_value=ref):
                m.extract(root,root/"inputs")
                self.assertEqual((root/"inputs/one").read_bytes(),data)
                with self.assertRaises(FileExistsError):m.extract(root,root/"inputs")
                (root/"inputs/one").write_bytes(b"bad")
                with self.assertRaises(ValueError):m.verify_inputs(root/"inputs")
                archive.write_bytes(b"wrong")
                with self.assertRaises(ValueError):m.extract(root,root/"broken")
                self.assertFalse((root/"broken").exists())

if __name__=="__main__":unittest.main()
