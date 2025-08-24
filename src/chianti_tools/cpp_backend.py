"""Optional ctypes wrapper for the C++ population-solver backend."""

from __future__ import annotations

import ctypes
import os
from pathlib import Path
from typing import Iterable

import numpy as np

_LIB = None
_LIB_ERROR: Exception | None = None


def candidate_library_paths() -> list[Path]:
    """Return possible locations for the optional C++ shared library."""

    here = Path(__file__).resolve().parent
    names = ["libctpop.so", "ctpop.dll", "libctpop.dylib"]
    dirs: list[Path] = [here, here / "cpp"]
    env = os.environ.get("CHIANTI_TOOLS_CPP_LIB")
    paths: list[Path] = []
    if env:
        paths.append(Path(env).expanduser())
    for d in dirs:
        for name in names:
            paths.append(d / name)
    return paths


def find_library_path() -> Path | None:
    """Find the optional C++ shared library, if present."""

    for path in candidate_library_paths():
        try:
            if path.is_file():
                return path
        except OSError:
            continue
    return None


def is_available() -> bool:
    """Return True if the optional C++ shared library can be loaded."""

    try:
        load_library()
    except Exception:
        return False
    return True


def load_library():
    """Load and configure the optional C++ shared library."""

    global _LIB, _LIB_ERROR
    if _LIB is not None:
        return _LIB
    path = find_library_path()
    if path is None:
        _LIB_ERROR = FileNotFoundError(
            "C++ population backend library was not found. Build it with "
            "`cd src/chianti_tools/cpp && ./build_lib.sh`, or set "
            "CHIANTI_TOOLS_CPP_LIB=/path/to/libctpop.so."
        )
        raise _LIB_ERROR
    try:
        lib = ctypes.CDLL(str(path))
        lib.ct_solve_populations_from_rates.argtypes = [
            ctypes.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")),
        ]
        lib.ct_solve_populations_from_rates.restype = ctypes.c_int
    except Exception as exc:
        _LIB_ERROR = exc
        raise
    _LIB = lib
    return _LIB


def solve_populations_from_rates(rate_matrix) -> np.ndarray:
    """Solve populations from a zero-based rate matrix with the C++ backend.

    Parameters
    ----------
    rate_matrix:
        Square matrix where ``rate_matrix[i, j]`` is the rate from level ``i``
        to level ``j``.
    """

    R = np.ascontiguousarray(rate_matrix, dtype=np.float64)
    if R.ndim != 2 or R.shape[0] != R.shape[1]:
        raise ValueError("rate_matrix must be a square 2D array")
    n = int(R.shape[0])
    pop = np.zeros(n, dtype=np.float64)
    lib = load_library()
    status = int(lib.ct_solve_populations_from_rates(n, R, pop))
    if status != 0:
        raise RuntimeError(f"C++ population solver failed with status {status}")
    return pop
