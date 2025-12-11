"""Setuptools build hooks for chianti-tools.

The C++ CEL/PIE and Fortran CEL backends are part of the supported package build.  A
source installation therefore attempts to build the shared libraries so that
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

chianti-tools requires compiled CEL/PIE backends for MC diagnostics/abundances.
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




def _env_truthy(name: str) -> bool:
    value = os.environ.get(name, "")
    return value.strip().lower() in {"1", "true", "yes", "on"}


def _skip_cel_backend_build() -> bool:
    """Return True for documented pure-Python opt-out installs.

    CHIANTI_TOOLS_SKIP_BACKEND_BUILD is kept as a deprecated alias for local
    developer builds made before v0.2.51.
    """
    return _env_truthy("CHIANTI_TOOLS_SKIP_CEL_BACKEND") or _env_truthy("CHIANTI_TOOLS_SKIP_BACKEND_BUILD")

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
        skip_backend = _skip_cel_backend_build()
        if skip_backend:
            self.announce(
                "Skipping compiled CEL backend build because "
                "CHIANTI_TOOLS_SKIP_CEL_BACKEND=1",
                level=2,
            )
        else:
            self._build_backend(root / "src" / "chianti_tools" / "cpp", "C++ CEL", "libctcel.so")
            self._build_backend(root / "src" / "chianti_tools" / "cpp", "C++ PIE", "libctpie.so")
            self._build_backend(root / "src" / "chianti_tools" / "f90", "Fortran CEL", "libctcel_f90.so")
        super().run()
        if skip_backend:
            self._remove_compiled_backends_from_build()

    def _remove_compiled_backends_from_build(self) -> None:
        """Remove bundled/shared-library artifacts for pure-Python opt-out builds."""
        build_root = Path(self.build_lib) / "chianti_tools"
        patterns = (
            "cpp/libctcel.so", "cpp/libctpop.so", "cpp/libctpie.so",
            "cpp/libctcel.dylib", "cpp/libctpop.dylib", "cpp/libctpie.dylib",
            "cpp/ctcel.dll", "cpp/ctpop.dll", "cpp/ctpie.dll",
            "f90/libctcel_f90.so", "f90/libctpop_f90.so",
            "f90/libctcel_f90.dylib", "f90/libctpop_f90.dylib",
            "f90/ctcel_f90.dll", "f90/ctpop_f90.dll",
            "f90/ct_cel_backend_f90_mod.mod",
        )
        for rel in patterns:
            path = build_root / rel
            if path.exists():
                self.announce(f"Removing skipped CEL backend artifact {path}", level=2)
                path.unlink()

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
        """Mark wheels as platform-specific unless CEL backends are skipped."""

        def finalize_options(self):
            super().finalize_options()
            self.root_is_pure = bool(_skip_cel_backend_build())
else:  # pragma: no cover
    bdist_wheel = None


_cmdclass = {"build_py": build_py}
if bdist_wheel is not None:
    _cmdclass["bdist_wheel"] = bdist_wheel

setup(cmdclass=_cmdclass)
