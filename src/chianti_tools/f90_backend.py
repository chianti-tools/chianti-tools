"""Optional ctypes wrapper for the Fortran90 population/diagnostic backend."""

from __future__ import annotations

import ctypes
import os
from pathlib import Path

import numpy as np

_LIB = None
_LIB_ERROR: Exception | None = None


def candidate_library_paths() -> list[Path]:
    """Return possible locations for the optional Fortran shared library."""

    here = Path(__file__).resolve().parent
    names = ["libctpop_f90.so", "ctpop_f90.dll", "libctpop_f90.dylib"]
    dirs = [here, here / "f90"]
    paths: list[Path] = []
    env = os.environ.get("CHIANTI_TOOLS_F90_LIB")
    if env:
        paths.append(Path(env).expanduser())
    for d in dirs:
        for name in names:
            paths.append(d / name)
    return paths


def find_library_path() -> Path | None:
    """Find the optional Fortran shared library, if present."""

    for path in candidate_library_paths():
        try:
            if path.is_file():
                return path
        except OSError:
            continue
    return None


def is_available() -> bool:
    """Return True if the optional Fortran shared library can be loaded."""

    try:
        load_library()
    except Exception:
        return False
    return True


def load_library():
    """Load and configure the optional Fortran shared library."""

    global _LIB, _LIB_ERROR
    if _LIB is not None:
        return _LIB
    path = find_library_path()
    if path is None:
        _LIB_ERROR = FileNotFoundError(
            "Fortran population backend library was not found. Build it with "
            "`cd src/chianti_tools/f90 && make`, or set "
            "CHIANTI_TOOLS_F90_LIB=/path/to/libctpop_f90.so."
        )
        raise _LIB_ERROR
    try:
        lib = ctypes.CDLL(str(path))
        lib.ct_f90_solve_populations_from_rates.argtypes = [
            ctypes.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")),
        ]
        lib.ct_f90_solve_populations_from_rates.restype = ctypes.c_int
        lib.ct_f90_solve_density_equib.argtypes = [
            ctypes.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
        ]
        lib.ct_f90_solve_density_equib.restype = ctypes.c_int
        lib.ct_f90_solve_temperature_equib.argtypes = [
            ctypes.c_int,
            ctypes.c_int,
            ctypes.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
        ]
        lib.ct_f90_solve_temperature_equib.restype = ctypes.c_int
    except Exception as exc:
        _LIB_ERROR = exc
        raise
    _LIB = lib
    return _LIB


def solve_populations_from_rates(rate_matrix) -> np.ndarray:
    """Solve populations from a zero-based rate matrix with the Fortran backend."""

    R = np.ascontiguousarray(rate_matrix, dtype=np.float64)
    if R.ndim != 2 or R.shape[0] != R.shape[1]:
        raise ValueError("rate_matrix must be a square 2D array")
    n = int(R.shape[0])
    pop = np.zeros(n, dtype=np.float64)
    lib = load_library()
    status = int(lib.ct_f90_solve_populations_from_rates(n, R, pop))
    if status != 0:
        raise RuntimeError(f"Fortran population solver failed with status {status}")
    return pop


def solve_density_equib(
    radiative_rates,
    collisional_rates_per_density,
    numerator_coeff,
    denominator_coeff,
    target_ratio: float,
    density_min: float,
    density_max: float,
    density_guess: float | None = None,
    n_sample: int = 4,
    n_iter: int = 9,
) -> tuple[float, float]:
    """Solve a density diagnostic with the Fortran coarse-to-fine loop."""

    A = np.ascontiguousarray(radiative_rates, dtype=np.float64)
    C = np.ascontiguousarray(collisional_rates_per_density, dtype=np.float64)
    num = np.ascontiguousarray(numerator_coeff, dtype=np.float64)
    den = np.ascontiguousarray(denominator_coeff, dtype=np.float64)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("radiative_rates must be a square 2D array")
    if C.shape != A.shape:
        raise ValueError("collisional_rates_per_density must match radiative_rates shape")
    n = int(A.shape[0])
    out_density = ctypes.c_double(0.0)
    out_ratio = ctypes.c_double(0.0)
    lib = load_library()
    status = int(lib.ct_f90_solve_density_equib(
        n, A, C, num, den,
        float(target_ratio), float(density_min), float(density_max),
        float(1000.0 if density_guess is None else density_guess),
        int(n_sample), int(n_iter), ctypes.byref(out_density), ctypes.byref(out_ratio)
    ))
    if status != 0:
        raise RuntimeError(f"Fortran density diagnostic solver failed with status {status}")
    return float(out_density.value), float(out_ratio.value)


def solve_temperature_equib(
    radiative_rates,
    level_g,
    level_energy_cm,
    level1,
    level2,
    temperatures,
    strengths,
    numerator_coeff,
    denominator_coeff,
    target_ratio: float,
    density: float,
    temp_min: float,
    temp_max: float,
    temp_guess: float | None = None,
    n_sample: int = 4,
    n_iter: int = 9,
) -> tuple[float, float]:
    """Solve a temperature diagnostic with the Fortran coarse-to-fine loop."""

    A = np.ascontiguousarray(radiative_rates, dtype=np.float64)
    g = np.ascontiguousarray(level_g, dtype=np.float64)
    e = np.ascontiguousarray(level_energy_cm, dtype=np.float64)
    l1 = np.ascontiguousarray(level1, dtype=np.int32)
    l2 = np.ascontiguousarray(level2, dtype=np.int32)
    temps = np.ascontiguousarray(temperatures, dtype=np.float64)
    ups = np.ascontiguousarray(strengths, dtype=np.float64)
    num = np.ascontiguousarray(numerator_coeff, dtype=np.float64)
    den = np.ascontiguousarray(denominator_coeff, dtype=np.float64)
    if ups.ndim != 2 or ups.shape[0] != l1.size or ups.shape[1] != temps.size:
        raise ValueError("strengths must have shape (n_transitions, n_temperatures)")
    out_temperature = ctypes.c_double(0.0)
    out_ratio = ctypes.c_double(0.0)
    lib = load_library()
    status = int(lib.ct_f90_solve_temperature_equib(
        int(A.shape[0]), int(l1.size), int(temps.size), A, g, e, l1, l2, temps, ups, num, den,
        float(target_ratio), float(density), float(temp_min), float(temp_max),
        float(10000.0 if temp_guess is None else temp_guess), int(n_sample), int(n_iter),
        ctypes.byref(out_temperature), ctypes.byref(out_ratio)
    ))
    if status != 0:
        raise RuntimeError(f"Fortran temperature diagnostic solver failed with status {status}")
    return float(out_temperature.value), float(out_ratio.value)
