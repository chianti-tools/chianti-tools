"""Regression for Windows directory deletion semantics, host independent."""
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import pip_smoke

REAL_TEMP = tempfile.TemporaryDirectory


class WindowsCleanup:
    """Model Windows rejecting deletion of a directory occupied by the process."""
    def __init__(self, *args, **kwargs):
        self.temp = REAL_TEMP(*args, **kwargs)

    def __enter__(self):
        return self.temp.__enter__()

    def __exit__(self, *exc):
        path = Path(self.temp.name).resolve()
        try:
            if Path.cwd().resolve().is_relative_to(path):
                raise PermissionError("Windows cannot delete the current working directory")
        finally:
            self.temp.__exit__(*exc)


class IsolationTest(unittest.TestCase):
    def test_restore_before_cleanup(self):
        original = Path.cwd()
        with patch.object(pip_smoke.tempfile, "TemporaryDirectory", WindowsCleanup):
            with pip_smoke.isolated_working_directory() as path:
                self.assertEqual(Path.cwd().resolve(), path.resolve())
                (path / "probe").write_text("test")
            self.assertEqual(Path.cwd(), original)
            self.assertFalse(path.exists())

    def test_restore_on_exception(self):
        original = Path.cwd()
        with patch.object(pip_smoke.tempfile, "TemporaryDirectory", WindowsCleanup):
            with self.assertRaisesRegex(ValueError, "smoke failed"):
                with pip_smoke.isolated_working_directory() as path:
                    raise ValueError("smoke failed")
            self.assertEqual(Path.cwd(), original)
            self.assertFalse(path.exists())


if __name__ == "__main__":
    unittest.main()
