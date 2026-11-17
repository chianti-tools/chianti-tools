"""Shared native-library discovery and loading (no scientific calculations)."""
from __future__ import annotations

import ctypes
import os
import platform
import sys
from pathlib import Path
from threading import RLock

# Strict editable installs link Python sources but keep native artifacts in the link tree.
PACKAGE_ROOT = Path(__file__).absolute().parent
_STEMS = {
    "cpp": ("ctcel", "ctpop"),
    "f90": ("ctcel_f90", "ctpop_f90"),
    "pie": ("ctpie", "pieicf_hheo_v1_41", "pieicf_hheo"),
}
_ENV = {
    "cpp": ("CHIANTI_TOOLS_CEL_CPP_LIB", "CHIANTI_TOOLS_CPP_LIB"),
    "f90": ("CHIANTI_TOOLS_CEL_F90_LIB", "CHIANTI_TOOLS_F90_LIB"),
    "pie": ("CHIANTI_TOOLS_PIE_CPP_LIB", "CHIANTI_TOOLS_PIE_LIB"),
}
PIE_REQUIRED_SYMBOLS = (
    "pieicf_solve_adjacent_chain",
    "pieicf_solve_adjacent_chain_many",
    "pieicf_solve_ohe_family_grid",
    "ctpie_eval_ohe_teff_grid_many",
    "ctpie_eval_teff_logu_proxy_many",
)
_DLL_HANDLES = {}
_DLL_LOCK = RLock()


def library_names(stem: str) -> tuple[str, ...]:
    system = platform.system()
    if system == "Windows":
        return (f"{stem}.dll", f"lib{stem}.dll")
    if system == "Darwin":
        return (f"lib{stem}.dylib",)
    return (f"lib{stem}.so",)


def candidate_library_paths(backend: str) -> list[Path]:
    """Host-native names only; explicit overrides may have arbitrary names."""
    stems = _STEMS[backend]
    override = next((os.environ[k] for k in _ENV[backend] if os.environ.get(k)), None)
    paths = [Path(override).expanduser()] if override else []
    if backend == "pie":
        # Preserve the historical source-directory and cwd search order,
        # adding the installed package root before the cwd.
        dirs = (PACKAGE_ROOT / "cpp", PACKAGE_ROOT, Path.cwd())
        paths.extend(d / name for stem in stems for d in dirs for name in library_names(stem))
    else:
        dirs = (PACKAGE_ROOT, PACKAGE_ROOT / ("cpp" if backend == "cpp" else "f90"))
        paths.extend(d / name for d in dirs for stem in stems for name in library_names(stem))
    return list(dict.fromkeys(paths))


def find_library_path(backend: str, explicit=None) -> Path | None:
    # Explicit PIE paths historically do not silently fall back.
    if explicit not in (None, "", "auto"):
        return Path(explicit).expanduser()
    for path in candidate_library_paths(backend):
        try:
            if path.is_file():
                return path
        except OSError:
            continue
    return None


def dll_search_directories(path: Path) -> list[Path]:
    """Existing trusted dependency directories for Windows CPython."""
    if platform.system() != "Windows":
        return []
    paths = [path.resolve().parent, PACKAGE_ROOT, PACKAGE_ROOT / "cpp",
             PACKAGE_ROOT / "f90", PACKAGE_ROOT.parent / "chianti_tools.libs",
             PACKAGE_ROOT / ".libs", Path(sys.prefix) / "Library" / "bin",
             Path(sys.prefix) / "DLLs"]
    for var, suffix in (("CONDA_PREFIX", ("Library", "bin")), ("MINGW_PREFIX", ("bin",))):
        if os.environ.get(var):
            paths.append(Path(os.environ[var]).joinpath(*suffix))
    paths.extend(Path(p).expanduser() for p in os.environ.get("CHIANTI_TOOLS_DLL_DIRS", "").split(os.pathsep) if p)
    return list(dict.fromkeys(p.resolve() for p in paths if p.is_dir()))


def open_library(path: Path):
    """Load by absolute path; retain Windows DLL directory handles."""
    path = Path(path).resolve()
    if platform.system() == "Windows":
        with _DLL_LOCK:
            for directory in dll_search_directories(path):
                key = os.path.normcase(str(directory))
                if key not in _DLL_HANDLES:
                    _DLL_HANDLES[key] = os.add_dll_directory(str(directory))
    return ctypes.CDLL(str(path))


def missing_symbols(lib, required) -> list[str]:
    return [name for name in required if not hasattr(lib, name)]


def load_library(path: Path, required):
    lib = open_library(path)
    missing = missing_symbols(lib, required)
    if missing:
        raise RuntimeError(f"{path}: missing required symbols: " + ", ".join(missing))
    return lib


def backend_status(backend: str, label: str, required) -> dict[str, object]:
    path = find_library_path(backend)
    status = dict(backend=label, file_found=path is not None, loadable=False,
                  usable=False, path=str(path.resolve()) if path is not None else None,
                  error=None, missing_symbols=[], required_symbols=list(required),
                  expected_filename=library_names(_STEMS[backend][0])[0],
                  candidates=[str(p) for p in candidate_library_paths(backend)],
                  dll_directories=[])
    if path is None:
        status["error"] = "library file not found"
        return status
    try:
        status["dll_directories"] = [str(p) for p in dll_search_directories(path)]
        lib = open_library(path)
        status["loadable"] = True
        missing = missing_symbols(lib, required)
        status["missing_symbols"] = missing
        status["usable"] = not missing
        if missing:
            status["error"] = "missing required symbols: " + ", ".join(missing)
    except Exception as exc:
        status["error"] = str(exc)
    return status
