"""Discover externally supplied rate-fit data without selecting metadata-only directories."""
from pathlib import Path
import os

ENV = "CHIANTI_TOOLS_ATOMIC_ROOT"
_MARKERS = ("col/cfit.dat", "cfit.dat", "col/cfit.txt", "cfit.txt")

def locate_atomic_root(path=None):
    """Explicit path > environment > existing source/local/legacy install data.

    Explicit locations may be partial: the specific provider validates its
    required files. No download, substitutions or numerical decisions occur.
    """
    if path is not None or ENV in os.environ:
        value = path if path is not None else os.environ[ENV]
        if not str(value).strip():
            raise FileNotFoundError(f"{ENV} is empty; supply an atomic data directory")
        root = Path(value).expanduser()
        if not root.is_dir():
            raise FileNotFoundError(f"External atomic data directory does not exist: {root}")
        return root
    here = Path(__file__).resolve()
    for root in (here.parents[2]/"atomic", here.parents[1]/"atomic",
                 Path.cwd()/"atomic", here.parent/"atomic"):
        if root.is_dir() and any((root/name).is_file() for name in _MARKERS):
            return root
    raise FileNotFoundError(
        "External atomic rate-fit files not found. Set CHIANTI_TOOLS_ATOMIC_ROOT "
        "or pass atomic_path/atomic_data_root. See atomic/README.md for provenance."
    )
