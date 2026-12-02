"""Simulation readers; no optional dependency is imported until needed."""
from pathlib import Path
from ._common import CodeUnits, HydroCells
from .athena import read_athenapp, read_athenapk
from .athenak import read_athenak

def read_snapshot(filename, *, format=None, **kwargs):
    """Dispatch by extension or explicit format: athenapp, athenak, athenapk.

    Optional scalars maps user aliases to native scalar field names. Values
    retain native units; missing fields raise rather than fabricate data.
    """
    key=format.lower() if format else {".athdf":"athenapp",".vtk":"athenak",".phdf":"athenapk"}.get(Path(filename).suffix.lower())
    funcs={"athenapp":read_athenapp,"athenak":read_athenak,"athenapk":read_athenapk}
    if key not in funcs:
        raise ValueError(f"Unsupported simulation format: {key}")
    return funcs[key](filename,**kwargs)
