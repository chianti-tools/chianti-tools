"""Host-independent tests of discovery and receipt handling."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import subprocess
import macos_toolchain as toolchain


class ToolchainTests(unittest.TestCase):
    def test_versioned_keg_and_selection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            keg = root / "Cellar/gcc@15/15.3.0"
            compiler = keg / "bin/gfortran-15"
            compiler.parent.mkdir(parents=True)
            compiler.touch()
            (keg / "INSTALL_RECEIPT.json").write_text(json.dumps({"poured_from_bottle": True}))
            runtime = keg / "lib/libgfortran.dylib"
            runtime.parent.mkdir()
            runtime.touch()
            alias = root / "gfortran-15"
            alias.symlink_to(compiler)
            self.assertEqual(toolchain.installed_keg(alias), keg)
            def simulate(args):
                if str(args[-1]).startswith("-print-file-name"):
                    return str(runtime)
                if args[0] == "lipo":
                    return "x86_64"
                if args[-1] == "--version":
                    return "GNU Fortran 15.3.0"
                if len(args) == 1:
                    return "42"
                return ""
            with patch.object(toolchain.platform, "system", return_value="Darwin"), \
                 patch.object(toolchain.platform, "machine", return_value="x86_64"), \
                 patch.object(toolchain, "candidates", return_value=iter([root / "missing", alias])), \
                 patch.object(toolchain, "output", side_effect=simulate):
                self.assertEqual(toolchain.select(), compiler)
            with patch.object(toolchain.platform, "system", return_value="Darwin"), \
                 patch.object(toolchain.platform, "machine", return_value="arm64"), \
                 patch.object(toolchain, "candidates", return_value=iter([alias])), \
                 patch.object(toolchain, "output", side_effect=simulate):
                with self.assertRaisesRegex(RuntimeError, "source builds are disabled"):
                    toolchain.select()

    def test_missing_compiler_fails_fast(self):
        with patch.object(toolchain.platform, "system", return_value="Darwin"), \
             patch.object(toolchain.platform, "machine", return_value="arm64"), \
             patch.object(toolchain, "candidates", return_value=iter([])):
            with self.assertRaisesRegex(RuntimeError, "No usable preinstalled"):
                toolchain.select()

    def test_unknown_distribution_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            compiler = Path(tmp) / "gfortran"
            compiler.touch()
            with self.assertRaises(ValueError):
                toolchain.installed_keg(compiler)


if __name__ == "__main__":
    unittest.main()
