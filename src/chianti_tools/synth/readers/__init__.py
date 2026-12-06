"""Simulation readers; no optional dependency is imported until needed."""
from pathlib import Path
from ._common import CodeUnits, HydroCells, MeshInfo
from .athena import read_athenapp, read_athenapk
from .athenak import read_athenak
from .blackholeweather import (BlackHoleWeatherCells, read_blackholeweather,
                              iter_blackholeweather, blackholeweather_metadata)

def read_snapshot(filename, *, format=None, **kwargs):
    """Dispatch by extension or explicit format: athenapp, athenak, athenapk, blackholeweather.

    .rhdf defaults to the exported members schema; native primitive-bearing
    Parthenon snapshots with full yt headers dispatch to AthenaPK.

    Optional scalars maps user aliases to native scalar field names. Values
    retain native units; missing fields raise rather than fabricate data.
    """
    key=_snapshot_format(filename,format)
    funcs={"athenapp":read_athenapp,"athenak":read_athenak,"athenapk":read_athenapk,"blackholeweather":read_blackholeweather}
    if key not in funcs:
        raise ValueError(f"Unsupported simulation format: {key}")
    return funcs[key](filename,**kwargs)


def _snapshot_format(filename,format):
    key=format.lower() if format else {".athdf":"athenapp",".vtk":"athenak",".bin":"athenak",".phdf":"athenapk",".rhdf":"blackholeweather"}.get(Path(filename).suffix.lower())
    if format is None and Path(filename).suffix.lower()==".rhdf":
        from .blackholeweather import _h5py
        with _h5py().File(filename,"r") as f:
            if "members" not in f and all(k in f for k in ("Info","Params","Locations","Levels")):
                key="athenapk"
    return key
