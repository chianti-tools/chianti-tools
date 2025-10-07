"""ctypes wrapper for the Fortran90 CEL/statistical-equilibrium backend."""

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
    names = ["libctcel_f90.so", "ctcel_f90.dll", "libctcel_f90.dylib", "libctpop_f90.so", "ctpop_f90.dll", "libctpop_f90.dylib"]
    dirs = [here, here / "f90"]
    paths: list[Path] = []
    env = os.environ.get("CHIANTI_TOOLS_CEL_F90_LIB") or os.environ.get("CHIANTI_TOOLS_F90_LIB")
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



_REQUIRED_SYMBOLS = ['ct_f90_solve_populations_from_rates', 'ct_f90_solve_temperature_equib', 'ct_f90_solve_density_equib', 'ct_f90_solve_temperature_mc', 'ct_f90_solve_density_mc', 'ct_f90_solve_cross_temden_mc', 'ct_f90_solve_abundance', 'ct_f90_solve_abundance_mc']


def backend_status() -> dict[str, object]:
    """Return detailed validation status for the Fortran CEL backend.

    The library is considered usable only if the file exists, can be loaded
    by ctypes on this machine, and exposes all symbols required by the public
    compiled diagnostic/abundance APIs.
    """

    path = find_library_path()
    status: dict[str, object] = {
        "backend": "Fortran",
        "file_found": path is not None,
        "loadable": False,
        "usable": False,
        "path": str(path) if path is not None else None,
        "error": None,
        "missing_symbols": [],
        "required_symbols": list(_REQUIRED_SYMBOLS),
    }
    if path is None:
        status["error"] = "library file not found"
        return status
    try:
        lib = ctypes.CDLL(str(path))
        missing_required = [name for name in _REQUIRED_SYMBOLS if not hasattr(lib, name)]
        if missing_required:
            raise RuntimeError(
                "Compiled CEL backend is present but is not compatible with this chianti-tools version; "
                "missing required symbols: " + ", ".join(missing_required)
            )
        status["loadable"] = True
        missing = [name for name in _REQUIRED_SYMBOLS if not hasattr(lib, name)]
        status["missing_symbols"] = missing
        if missing:
            status["error"] = "missing required symbols: " + ", ".join(missing)
        else:
            status["usable"] = True
    except Exception as exc:
        status["error"] = str(exc)
    return status


def require_available(feature: str | None = None) -> None:
    """Raise a clear RuntimeError if the Fortran CEL backend is unusable."""

    st = backend_status()
    if st.get("usable"):
        return
    label = "Fortran CEL backend"
    requested = f" for {feature}" if feature else ""
    path = st.get("path") or "not found"
    error = st.get("error") or "unknown error"
    raise RuntimeError(
        f"{label}{requested} is required but is not usable.\n"
        f"Path checked: {path}\n"
        f"Backend error: {error}\n\n"
        "Rebuild/install the compiled CEL backends on this machine.\n"
        "Source-tree build commands:\n"
        "  make -C src/chianti_tools/cpp clean all\n"
        "  make -C src/chianti_tools/f90 clean all\n\n"
        "Compiler packages:\n"
        "  Fedora: sudo dnf install gcc gcc-c++ gcc-gfortran make\n"
        "  Ubuntu: sudo apt install build-essential gfortran make\n"
        "  macOS: brew install gcc make"
    )

def is_available() -> bool:
    """Return True if the optional shared library is usable on this machine."""

    return bool(backend_status().get("usable"))


def load_library():
    """Load and configure the optional Fortran shared library."""

    global _LIB, _LIB_ERROR
    if _LIB is not None:
        return _LIB
    path = find_library_path()
    if path is None:
        _LIB_ERROR = FileNotFoundError(
            "Fortran CEL backend library was not found. Build it with "
            "`cd src/chianti_tools/f90 && make`, or install chianti-tools from source with compiled backends enabled. You may also set "
            "CHIANTI_TOOLS_CEL_F90_LIB=/path/to/libctcel_f90.so."
        )
        raise _LIB_ERROR
    try:
        lib = ctypes.CDLL(str(path))
        missing_required = [name for name in _REQUIRED_SYMBOLS if not hasattr(lib, name)]
        if missing_required:
            raise RuntimeError(
                "Compiled CEL backend is present but is not compatible with this chianti-tools version; "
                "missing required symbols: " + ", ".join(missing_required)
            )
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

        if hasattr(lib, "ct_f90_solve_abundance"):
            lib.ct_f90_solve_abundance.argtypes = [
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
                ctypes.c_double,
                ctypes.c_double,
                ctypes.c_double,
                ctypes.c_double,
                ctypes.POINTER(ctypes.c_double),
                ctypes.POINTER(ctypes.c_double),
            ]
            lib.ct_f90_solve_abundance.restype = ctypes.c_int

        if hasattr(lib, "ct_f90_solve_abundance_mc"):
            lib.ct_f90_solve_abundance_mc.argtypes = [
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
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
                ctypes.c_int,
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")),
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")),
                ctypes.POINTER(ctypes.c_int),
            ]
            lib.ct_f90_solve_abundance_mc.restype = ctypes.c_int
        lib.ct_f90_solve_temperature_mc.argtypes = [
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
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
            ctypes.c_int,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_int,
            ctypes.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")),
        ]
        lib.ct_f90_solve_temperature_mc.restype = ctypes.c_int
        lib.ct_f90_solve_density_mc.argtypes = lib.ct_f90_solve_temperature_mc.argtypes
        lib.ct_f90_solve_density_mc.restype = ctypes.c_int
        if hasattr(lib, "ct_f90_solve_cross_temden_mc"):
            _temp_args = lib.ct_f90_solve_temperature_mc.argtypes
            lib.ct_f90_solve_cross_temden_mc.argtypes = _temp_args[:12] + _temp_args[:12] + [
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED")),
                ctypes.c_int,
                ctypes.c_double, ctypes.c_double, ctypes.c_double,
                ctypes.c_double, ctypes.c_double, ctypes.c_double,
                ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_int,
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")),
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")),
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")),
                np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE")),
            ]
            lib.ct_f90_solve_cross_temden_mc.restype = ctypes.c_int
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



def solve_abundance(
    radiative_rates,
    level_g,
    level_energy_cm,
    level1,
    level2,
    temperatures,
    strengths,
    line_coeff,
    temperature: float,
    density: float,
    line_hbeta_ratio: float,
    hbeta_emissivity: float,
) -> tuple[float, float]:
    """Solve one CEL abundance with the full Fortran scalar abundance backend."""

    A = np.ascontiguousarray(radiative_rates, dtype=np.float64)
    g = np.ascontiguousarray(level_g, dtype=np.float64)
    e = np.ascontiguousarray(level_energy_cm, dtype=np.float64)
    l1 = np.ascontiguousarray(level1, dtype=np.int32)
    l2 = np.ascontiguousarray(level2, dtype=np.int32)
    temps = np.ascontiguousarray(temperatures, dtype=np.float64)
    ups = np.ascontiguousarray(strengths, dtype=np.float64)
    coeff = np.ascontiguousarray(line_coeff, dtype=np.float64)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("radiative_rates must be a square 2D array")
    n = int(A.shape[0])
    if g.shape != (n,) or e.shape != (n,) or coeff.shape != (n,):
        raise ValueError("level and coefficient arrays must have length nlevel")
    if l1.shape != l2.shape:
        raise ValueError("level1 and level2 must have the same shape")
    if ups.ndim != 2 or ups.shape[0] != l1.size or ups.shape[1] != temps.size:
        raise ValueError("strengths must have shape (n_transitions, n_temperatures)")
    out_abundance = ctypes.c_double(0.0)
    out_line_emissivity = ctypes.c_double(0.0)
    lib = load_library()
    if not hasattr(lib, "ct_f90_solve_abundance"):
        raise RuntimeError("Fortran library does not provide ct_f90_solve_abundance; rebuild libctcel_f90.so")
    status = int(lib.ct_f90_solve_abundance(
        n,
        int(l1.size),
        int(temps.size),
        A,
        g,
        e,
        l1,
        l2,
        temps,
        ups,
        coeff,
        float(temperature),
        float(density),
        float(line_hbeta_ratio),
        float(hbeta_emissivity),
        ctypes.byref(out_abundance),
        ctypes.byref(out_line_emissivity),
    ))
    if status != 0:
        raise RuntimeError(f"Fortran abundance solver failed with status {status}")
    return float(out_abundance.value), float(out_line_emissivity.value)



def solve_abundance_mc(
    radiative_rates,
    level_g,
    level_energy_cm,
    level1,
    level2,
    temperatures,
    strengths,
    line_coeff,
    temperature_samples,
    density_samples,
    line_flux_samples,
    hbeta_flux_samples,
    hbeta_emissivity_samples,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Solve CEL abundance samples with the Fortran compiled MC loop."""

    A = np.ascontiguousarray(radiative_rates, dtype=np.float64)
    g = np.ascontiguousarray(level_g, dtype=np.float64)
    e = np.ascontiguousarray(level_energy_cm, dtype=np.float64)
    l1 = np.ascontiguousarray(level1, dtype=np.int32)
    l2 = np.ascontiguousarray(level2, dtype=np.int32)
    temps = np.ascontiguousarray(temperatures, dtype=np.float64)
    ups = np.ascontiguousarray(strengths, dtype=np.float64)
    coeff = np.ascontiguousarray(line_coeff, dtype=np.float64)
    ts = np.ascontiguousarray(temperature_samples, dtype=np.float64)
    ns = np.ascontiguousarray(density_samples, dtype=np.float64)
    lfs = np.ascontiguousarray(line_flux_samples, dtype=np.float64)
    hbs = np.ascontiguousarray(hbeta_flux_samples, dtype=np.float64)
    jhbs = np.ascontiguousarray(hbeta_emissivity_samples, dtype=np.float64)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("radiative_rates must be a square 2D array")
    n = int(A.shape[0])
    if g.shape != (n,) or e.shape != (n,) or coeff.shape != (n,):
        raise ValueError("level and coefficient arrays must have length nlevel")
    if l1.shape != l2.shape:
        raise ValueError("level1 and level2 must have the same shape")
    if ups.ndim != 2 or ups.shape[0] != l1.size or ups.shape[1] != temps.size:
        raise ValueError("strengths must have shape (n_transitions, n_temperatures)")
    sample_shape = ts.shape
    if ns.shape != sample_shape or lfs.shape != sample_shape or hbs.shape != sample_shape or jhbs.shape != sample_shape:
        raise ValueError("sample arrays must have the same shape")
    out_abundance = np.empty_like(ts, dtype=np.float64)
    out_jline = np.empty_like(ts, dtype=np.float64)
    failures = ctypes.c_int(0)
    lib = load_library()
    if not hasattr(lib, "ct_f90_solve_abundance_mc"):
        raise RuntimeError("Fortran library does not provide ct_f90_solve_abundance_mc; rebuild libctcel_f90.so")
    status = int(lib.ct_f90_solve_abundance_mc(
        n,
        int(l1.size),
        int(temps.size),
        A,
        g,
        e,
        l1,
        l2,
        temps,
        ups,
        coeff,
        ts,
        ns,
        lfs,
        hbs,
        jhbs,
        int(ts.size),
        out_abundance,
        out_jline,
        ctypes.byref(failures),
    ))
    if status != 0:
        raise RuntimeError(f"Fortran abundance MC solver failed with status {status}")
    return out_abundance, out_jline, int(failures.value)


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


def solve_abundance_mc_summary(
    radiative_rates,
    level_g,
    level_energy_cm,
    level1,
    level2,
    temperatures,
    strengths,
    line_coeff,
    temperature_samples,
    density_samples,
    line_flux_samples,
    hbeta_flux_samples,
    hbeta_emissivity_samples,
    percentiles=(16.0, 50.0, 84.0),
) -> tuple[float, float, float, int, int]:
    """Return summary statistics for Fortran abundance MC samples.

    The Fortran path uses the compiled MC loop to compute samples, then computes
    percentiles in Python.  This mirrors the public summary API while keeping the
    optimized no-per-sample-Python-call behavior.
    """
    samples, _jline, failures = solve_abundance_mc(
        radiative_rates,
        level_g,
        level_energy_cm,
        level1,
        level2,
        temperatures,
        strengths,
        line_coeff,
        temperature_samples,
        density_samples,
        line_flux_samples,
        hbeta_flux_samples,
        hbeta_emissivity_samples,
    )
    arr = np.asarray(samples, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return float("nan"), float("nan"), float("nan"), 0, int(failures)
    p_lo, p_mid, p_hi = [float(x) for x in percentiles]
    vlo, vmid, vhi = np.percentile(arr, [p_lo, p_mid, p_hi])
    return float(vmid), float(vmid - vlo), float(vhi - vmid), int(arr.size), int(failures)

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



def _prepare_temperature_inputs(
    radiative_rates,
    level_g,
    level_energy_cm,
    level1,
    level2,
    temperatures,
    strengths,
    numerator_coeff,
    denominator_coeff,
):
    A = np.ascontiguousarray(radiative_rates, dtype=np.float64)
    g = np.ascontiguousarray(level_g, dtype=np.float64)
    e = np.ascontiguousarray(level_energy_cm, dtype=np.float64)
    l1 = np.ascontiguousarray(level1, dtype=np.int32)
    l2 = np.ascontiguousarray(level2, dtype=np.int32)
    temps = np.ascontiguousarray(temperatures, dtype=np.float64)
    ups = np.ascontiguousarray(strengths, dtype=np.float64)
    num = np.ascontiguousarray(numerator_coeff, dtype=np.float64)
    den = np.ascontiguousarray(denominator_coeff, dtype=np.float64)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("radiative_rates must be a square 2D array")
    n = int(A.shape[0])
    if g.shape != (n,) or e.shape != (n,) or num.shape != (n,) or den.shape != (n,):
        raise ValueError("level and coefficient arrays must have length nlevel")
    if l1.shape != l2.shape:
        raise ValueError("level1 and level2 must have the same shape")
    if ups.ndim != 2 or ups.shape[0] != l1.size or ups.shape[1] != temps.size:
        raise ValueError("strengths must have shape (n_transitions, n_temperatures)")
    return A, g, e, l1, l2, temps, ups, num, den


def solve_temperature_mc(
    radiative_rates,
    level_g,
    level_energy_cm,
    level1,
    level2,
    temperatures,
    strengths,
    numerator_coeff,
    denominator_coeff,
    target_ratios,
    densities,
    temp_min: float,
    temp_max: float,
    temp_guess: float | None = None,
    n_sample: int = 4,
    n_iter: int = 9,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Solve many Monte Carlo temperature diagnostics in one Fortran call."""

    A, g, e, l1, l2, temps, ups, num, den = _prepare_temperature_inputs(
        radiative_rates, level_g, level_energy_cm, level1, level2,
        temperatures, strengths, numerator_coeff, denominator_coeff
    )
    ratios = np.ascontiguousarray(target_ratios, dtype=np.float64)
    dens = np.ascontiguousarray(densities, dtype=np.float64)
    if ratios.ndim != 1 or dens.ndim != 1 or ratios.size != dens.size:
        raise ValueError("target_ratios and densities must be one-dimensional arrays of the same length")
    out_values = np.empty(ratios.size, dtype=np.float64)
    out_ratios = np.empty(ratios.size, dtype=np.float64)
    lib = load_library()
    failures = int(lib.ct_f90_solve_temperature_mc(
        int(A.shape[0]), int(l1.size), int(temps.size), A, g, e, l1, l2, temps, ups, num, den,
        ratios, dens, int(ratios.size), float(temp_min), float(temp_max),
        float(10000.0 if temp_guess is None else temp_guess), int(n_sample), int(n_iter),
        out_values, out_ratios,
    ))
    if failures < 0:
        raise RuntimeError(f"Fortran temperature MC solver failed with status {failures}")
    return out_values, out_ratios, failures


def solve_density_mc(
    radiative_rates,
    level_g,
    level_energy_cm,
    level1,
    level2,
    temperatures,
    strengths,
    numerator_coeff,
    denominator_coeff,
    target_ratios,
    sample_temperatures,
    density_min: float,
    density_max: float,
    density_guess: float | None = None,
    n_sample: int = 4,
    n_iter: int = 9,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Solve many Monte Carlo density diagnostics in one Fortran call."""

    A, g, e, l1, l2, temps, ups, num, den = _prepare_temperature_inputs(
        radiative_rates, level_g, level_energy_cm, level1, level2,
        temperatures, strengths, numerator_coeff, denominator_coeff
    )
    ratios = np.ascontiguousarray(target_ratios, dtype=np.float64)
    sample_t = np.ascontiguousarray(sample_temperatures, dtype=np.float64)
    if ratios.ndim != 1 or sample_t.ndim != 1 or ratios.size != sample_t.size:
        raise ValueError("target_ratios and sample_temperatures must be one-dimensional arrays of the same length")
    out_values = np.empty(ratios.size, dtype=np.float64)
    out_ratios = np.empty(ratios.size, dtype=np.float64)
    lib = load_library()
    failures = int(lib.ct_f90_solve_density_mc(
        int(A.shape[0]), int(l1.size), int(temps.size), A, g, e, l1, l2, temps, ups, num, den,
        ratios, sample_t, int(ratios.size), float(density_min), float(density_max),
        float(1000.0 if density_guess is None else density_guess), int(n_sample), int(n_iter),
        out_values, out_ratios,
    ))
    if failures < 0:
        raise RuntimeError(f"Fortran density MC solver failed with status {failures}")
    return out_values, out_ratios, failures


def solve_cross_temden_mc(
    temp_radiative_rates, temp_level_g, temp_level_energy_cm, temp_level1, temp_level2,
    temp_temperatures, temp_strengths, temp_numerator_coeff, temp_denominator_coeff,
    dens_radiative_rates, dens_level_g, dens_level_energy_cm, dens_level1, dens_level2,
    dens_temperatures, dens_strengths, dens_numerator_coeff, dens_denominator_coeff,
    temp_target_ratios, dens_target_ratios,
    temp_min: float, temp_max: float, temp_guess: float | None,
    density_min: float, density_max: float, density_guess: float | None,
    max_cross_iter: int = 20, tol: float = 1.0e-3, n_sample: int = 4, n_iter: int = 9,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, int]:
    """Solve coupled Te--ne Monte Carlo samples in one Fortran call."""

    tA, tg, te, tl1, tl2, ttemps, tups, tnum, tden = _prepare_temperature_inputs(
        temp_radiative_rates, temp_level_g, temp_level_energy_cm, temp_level1, temp_level2,
        temp_temperatures, temp_strengths, temp_numerator_coeff, temp_denominator_coeff
    )
    dA, dg, de, dl1, dl2, dtemps, dups, dnum, dden = _prepare_temperature_inputs(
        dens_radiative_rates, dens_level_g, dens_level_energy_cm, dens_level1, dens_level2,
        dens_temperatures, dens_strengths, dens_numerator_coeff, dens_denominator_coeff
    )
    tr = np.ascontiguousarray(temp_target_ratios, dtype=np.float64)
    dr = np.ascontiguousarray(dens_target_ratios, dtype=np.float64)
    if tr.ndim != 1 or dr.ndim != 1 or tr.size != dr.size:
        raise ValueError("temp_target_ratios and dens_target_ratios must be one-dimensional arrays of the same length")
    out_t = np.empty(tr.size, dtype=np.float64)
    out_d = np.empty(tr.size, dtype=np.float64)
    out_tr = np.empty(tr.size, dtype=np.float64)
    out_dr = np.empty(tr.size, dtype=np.float64)
    lib = load_library()
    if not hasattr(lib, "ct_f90_solve_cross_temden_mc"):
        raise RuntimeError("Fortran library does not provide ct_f90_solve_cross_temden_mc; rebuild libctcel_f90.so")
    failures = int(lib.ct_f90_solve_cross_temden_mc(
        int(tA.shape[0]), int(tl1.size), int(ttemps.size), tA, tg, te, tl1, tl2, ttemps, tups, tnum, tden,
        int(dA.shape[0]), int(dl1.size), int(dtemps.size), dA, dg, de, dl1, dl2, dtemps, dups, dnum, dden,
        tr, dr, int(tr.size), float(temp_min), float(temp_max), float(10000.0 if temp_guess is None else temp_guess),
        float(density_min), float(density_max), float(1000.0 if density_guess is None else density_guess),
        int(max_cross_iter), float(tol), int(n_sample), int(n_iter), out_t, out_d, out_tr, out_dr
    ))
    if failures < 0:
        raise RuntimeError(f"Fortran cross Te-ne MC solver failed with status {failures}")
    return out_t, out_d, out_tr, out_dr, failures
