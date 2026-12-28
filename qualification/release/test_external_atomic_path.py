"""Data-free discovery tests, not scientific qualification."""
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from chianti_tools import cie, pie
from chianti_tools._atomic_path import locate_atomic_root

class ExternalAtomicPathTest(unittest.TestCase):
    def test_explicit_priority_and_env(self):
        with tempfile.TemporaryDirectory() as root:
            a=Path(root)/"a"; b=Path(root)/"b"
            a.mkdir();b.mkdir()
            with patch.dict(os.environ,CHIANTI_TOOLS_ATOMIC_ROOT=str(a)):
                self.assertEqual(cie.default_atomic_path(b),b)
                self.assertEqual(cie.default_atomic_path(),a)
                self.assertEqual(pie.bundled_atomic_path(),a)
            with patch.dict(os.environ,CHIANTI_TOOLS_ATOMIC_ROOT=str(a/"missing")):
                with self.assertRaises(FileNotFoundError):
                    locate_atomic_root()
    def test_metadata_only_not_selected(self):
        with tempfile.TemporaryDirectory() as root:
            root=Path(root)
            old=Path.cwd()
            try:
                os.chdir(root)
                a=root/"atomic"; a.mkdir()
                (a/"README.md").write_text("metadata only")
                with patch.dict(os.environ,{},clear=True):
                    with self.assertRaises(FileNotFoundError):
                        locate_atomic_root()
                    (a/"col").mkdir()
                    (a/"col/cfit.dat").touch()
                    self.assertEqual(locate_atomic_root(),a)
            finally:
                os.chdir(old)

if __name__=="__main__":
    unittest.main()
