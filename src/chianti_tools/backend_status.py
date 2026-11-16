"""Compiled-backend validation helpers for chianti-tools."""

from __future__ import annotations

from . import cpp_backend, f90_backend, native_runtime


def compiled_backend_status() -> dict[str, dict[str, object]]:
    """Return detailed C++/Fortran CEL and C++ PIE backend validation status.

    A backend is usable only when its shared-library file is found, can be
    loaded on this machine, and exposes the symbols required by the compiled
    diagnostic and CEL abundance APIs.
    """

    return {
        "cpp": cpp_backend.backend_status(),
        "f90": f90_backend.backend_status(),
        "pie": native_runtime.backend_status("pie", "C++ PIE", native_runtime.PIE_REQUIRED_SYMBOLS),
    }
