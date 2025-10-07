"""Setuptools build hooks for chianti-tools.

The C++ and Fortran CEL backends are part of the supported package build.  A
source installation therefore attempts to build both shared libraries so that
``diag_solver='cpp_fast'`` and ``pop_solver='cpp_fast'`` do not silently fall
back to slow Python/NumPy paths.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

from setuptools import setup
from setuptools.command.build_py import build_py as _build_py

BACKEND_BUILD_FAILURE_MESSAGE = """

chianti-tools requires compiled CEL backends for MC diagnostics/abundances.
Could not build the C++/Fortran backends.

Please install:
  g++, gfortran, make

Fedora:
  sudo dnf install gcc gcc-c++ gcc-gfortran make

Ubuntu:
  sudo apt install build-essential gfortran make

macOS:
  brew install gcc make
""".strip()


def _backend_build_error(label: str, detail: str) -> RuntimeError:
    return RuntimeError(
        f"{BACKEND_BUILD_FAILURE_MESSAGE}\n\n"
        f"Backend: {label}\n"
        f"Build detail: {detail}"
    )

try:
    from wheel.bdist_wheel import bdist_wheel as _bdist_wheel
except Exception:  # pragma: no cover - wheel is in build-system requirements
    _bdist_wheel = None


class build_py(_build_py):
    """Build required C++/Fortran CEL shared libraries before packaging Python."""

    def run(self):
        root = Path(__file__).resolve().parent
        if os.environ.get("CHIANTI_TOOLS_SKIP_BACKEND_BUILD") == "1":
            self.announce(
                "Skipping compiled CEL backend build because "
                "CHIANTI_TOOLS_SKIP_BACKEND_BUILD=1",
                level=2,
            )
        else:
            self._build_backend(root / "src" / "chianti_tools" / "cpp", "C++ CEL", "libctcel.so")
            self._build_backend(root / "src" / "chianti_tools" / "f90", "Fortran CEL", "libctcel_f90.so")
        super().run()

    def _build_backend(self, directory: Path, label: str, library: str) -> None:
        self.announce(f"Building {label} backend in {directory}", level=2)
        try:
            subprocess.run(["make", "clean", "all"], cwd=directory, check=True)
        except FileNotFoundError as exc:
            raise _backend_build_error(label, "make was not found") from exc
        except subprocess.CalledProcessError as exc:
            raise _backend_build_error(label, f"make clean all exited with status {exc.returncode}") from exc
        built = directory / library
        if not built.is_file():
            raise _backend_build_error(label, f"build finished but {built} was not created")


if _bdist_wheel is not None:
    class bdist_wheel(_bdist_wheel):
        """Mark wheels as platform-specific because they contain compiled .so files."""

        def finalize_options(self):
            super().finalize_options()
            self.root_is_pure = False
else:  # pragma: no cover
    bdist_wheel = None


_cmdclass = {"build_py": build_py}
if bdist_wheel is not None:
    _cmdclass["bdist_wheel"] = bdist_wheel

setup(cmdclass=_cmdclass)
