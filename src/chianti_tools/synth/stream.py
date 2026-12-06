"""Bounded-row native readers and reusable intrinsic emissivity streams."""
from dataclasses import replace
from pathlib import Path
import operator
import numpy as np
from .readers import HydroCells, BlackHoleWeatherCells, read_snapshot, iter_blackholeweather
from .readers import _snapshot_format
from .readers.athena import iter_athena_hdf5
from .multiresolution import _emissivity


def _size(n):
    if isinstance(n,(bool,np.bool_)):
        raise ValueError("chunk_size must be a positive integer")
    n=operator.index(n)
    if n<=0: raise ValueError("chunk_size must be positive")
    return n


def iter_cell_chunks(cells, *, chunk_size=65536):
    """Split aligned resident cells into row batches; retain mesh and BHW members."""
    n=_size(chunk_size)
    if not isinstance(cells,HydroCells):
        raise TypeError("Expected HydroCells")
    for start in range(0,len(cells.cell_volume),n):
        s=slice(start,start+n)
        m=cells.mesh
        if m is not None:
            m=replace(m,**{k:None if getattr(m,k) is None else getattr(m,k)[s]
                           for k in ("level","grid_id","local_cell_id")})
        kw=dict(position_cm=tuple(a[s] for a in cells.position_cm),
            width_cm=tuple(a[s] for a in cells.width_cm),
            velocity_cm_s=tuple(a[s] for a in cells.velocity_cm_s),
            mass_density=cells.mass_density[s],pressure=cells.pressure[s],
            temperature=cells.temperature[s],cell_volume=cells.cell_volume[s],
            time_myr=cells.time_myr,source=cells.source,mu=cells.mu,mesh=m,
            passive_scalars={k:a[s] for k,a in cells.passive_scalars.items()})
        if isinstance(cells,BlackHoleWeatherCells):
            yield BlackHoleWeatherCells(**kw,members=cells.members[s],metadata=cells.metadata)
        else:
            yield HydroCells(**kw)


def iter_snapshot(filename, *, format=None, chunk_size=65536, allow_eager=False, **kwargs):
    """Yield at most chunk_size native leaves, without a dense covering grid.

    BHW: HDF5 row streaming. ATHDF/PHDF: one native yt I/O meshblock at a
    time (underlying reader needs at least one block plus mesh metadata).
    AthenaK binary: one native block at a time. Legacy VTK requires
    explicit allow_eager=True; its existing parser loads the whole file.
    """
    size=_size(chunk_size)
    key=_snapshot_format(filename,format)
    if key=="blackholeweather":
        yield from iter_blackholeweather(filename,chunk_size=size,**kwargs)
    elif key in ("athenapp","athenapk"):
        for c in iter_athena_hdf5(filename,kind=key,**kwargs):
            yield from iter_cell_chunks(c,chunk_size=size)
    elif key=="athenak" and Path(filename).suffix.lower()==".bin":
        from .readers._athenak_bin import iter_athenak_binary
        for c in iter_athenak_binary(filename,**kwargs):
            yield from iter_cell_chunks(c,chunk_size=size)
    elif key=="athenak" and allow_eager:
        yield from iter_cell_chunks(read_snapshot(filename,format=key,**kwargs),chunk_size=size)
    elif key=="athenak":
        raise ValueError("AthenaK currently requires allow_eager=True (legacy reader loads the whole file)")
    else:
        raise ValueError(f"Unsupported simulation format: {key}")


def iter_emissivity(cells, evaluator, *, chunk_size=65536):
    """Evaluate one aligned intrinsic emissivity vector per input batch.

    evaluator receives HydroCells and returns a vector or matching intrinsic
    LineEmission. It runs exactly once per yielded chunk. No implicit CIE
    extrapolation, selection or multi-line caching.
    """
    size=_size(chunk_size)
    if not callable(evaluator): raise TypeError("Expected callable evaluator")
    chunks=iter_cell_chunks(cells,chunk_size=size) if isinstance(cells,HydroCells) else cells
    for c in chunks:
        if not isinstance(c,HydroCells): raise TypeError("Expected HydroCells chunks")
        for batch in (iter_cell_chunks(c,chunk_size=size) if len(c.cell_volume)>size else (c,)):
            if len(batch.cell_volume):
                yield batch,_emissivity(batch,evaluator(batch))
