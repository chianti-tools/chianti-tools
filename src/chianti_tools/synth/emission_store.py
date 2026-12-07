"""Self-contained, chunked HDF5 replay of intrinsic single-line emissivity."""
from dataclasses import fields
import json
import os
from pathlib import Path
import tempfile
import numpy as np
from .readers import HydroCells, MeshInfo, BlackHoleWeatherCells
from .readers.blackholeweather import _h5py, _as_cells, _validate, MEMBER_DTYPE, _plain
from .stream import _size, iter_cell_chunks
from .phases import SelectedEmission, STATUS
from .multiresolution import _emissivity

_VEC=("position_cm","width_cm","velocity_cm_s")
_SCALAR=("mass_density","pressure","temperature","cell_volume")
_IDS=("level","grid_id","local_cell_id")

def _metadata(c):
    meta=dict(source=str(c.source),time_myr=c.time_myr,mu=float(c.mu),
              scalars=list(c.passive_scalars),kind="native")
    if c.mesh is not None:
        meta["mesh"]={f.name:_plain(getattr(c.mesh,f.name)) for f in fields(MeshInfo) if f.name not in _IDS}
        meta["ids"]=[k for k in _IDS if getattr(c.mesh,k) is not None]
    if isinstance(c,BlackHoleWeatherCells):
        meta.update(kind="blackholeweather",bhw=c.metadata)
    return meta

def _pack(c,meta):
    if meta["kind"]=="blackholeweather":
        a=np.asarray(c.members,dtype=MEMBER_DTYPE)
        _validate(a,meta["bhw"])
        original=_as_cells(a,meta["bhw"],meta["source"])
        if any(not np.array_equal(x,y) for k in _VEC for x,y in zip(getattr(c,k),getattr(original,k))) or any(
            not np.array_equal(getattr(c,k),getattr(original,k)) for k in _SCALAR):
            raise ValueError("BHW native rows no longer match physical cell fields")
        if c.mesh is None or any(not np.array_equal(getattr(c.mesh,k),getattr(original.mesh,k)) for k in _IDS):
            raise ValueError("BHW native rows no longer match mesh IDs")
        return a
    dtype=[(k,"f8",(3,)) for k in _VEC]+[(k,"f8") for k in _SCALAR]
    dtype += [(k,getattr(c.mesh,k).dtype) for k in meta.get("ids",[])]
    a=np.empty(len(c.cell_volume),dtype=dtype)
    for k in _VEC: a[k]=np.column_stack(getattr(c,k))
    for k in _SCALAR: a[k]=getattr(c,k)
    for k in meta.get("ids",[]): a[k]=getattr(c.mesh,k)
    return a

def _restore(a,meta,scalars):
    if meta["kind"]=="blackholeweather":
        _validate(a,meta["bhw"])
        c=_as_cells(a,meta["bhw"],meta["source"])
        # Standard BHW source chunks contain no extra passive scalar aliases.
        if scalars:
            c.passive_scalars=scalars
            c.__post_init__()
        return c
    mesh=None
    if "mesh" in meta:
        mesh=MeshInfo(**meta["mesh"],**{k:a[k] if k in meta["ids"] else None for k in _IDS})
    return HydroCells(*(tuple(a[k][:,i] for i in range(3)) for k in _VEC),
                      *(a[k] for k in _SCALAR),meta["time_myr"],meta["source"],meta["mu"],
                      scalars,mesh=mesh)

def _check(c,e):
    n=len(e)
    if n==0 or e.ndim!=1: raise ValueError("Empty or non-vector emissivity chunk")
    vals=[a for k in _VEC for a in getattr(c,k)]+[getattr(c,k) for k in _SCALAR]
    if any(np.shape(a)!=(n,) or not np.isfinite(a).all() for a in vals):
        raise ValueError("Nonfinite or misaligned hydro fields")
    if any(np.any(a<=0) for a in (*c.width_cm,c.cell_volume,c.mass_density)) or np.any(c.pressure<0) or np.any(c.temperature<0):
        raise ValueError("Invalid hydro fields")
    if not np.allclose(c.cell_volume,c.width_cm[0]*c.width_cm[1]*c.width_cm[2],rtol=1e-10,atol=0):
        raise ValueError("Inconsistent cell volumes")

def _evaluated_pairs(cells,evaluator,size):
    if not callable(evaluator): raise TypeError("Expected callable evaluator")
    chunks=iter_cell_chunks(cells,chunk_size=size) if isinstance(cells,HydroCells) else cells
    for c in chunks:
        if not isinstance(c,HydroCells): raise TypeError("Expected HydroCells chunks")
        for b in (iter_cell_chunks(c,chunk_size=size) if len(c.cell_volume)>size else (c,)):
            if len(b.cell_volume): yield b,evaluator(b)


def write_emission_store(filename, cells, evaluator=None, *, label, chunk_size=65536,
                         compression="gzip", provenance=None):
    """Write paired leaves/emissivity to a new HDF5 store, without retaining all rows.

    Supply cells plus evaluator, or iterable pairs (evaluator omitted).
    Units: cgs, intrinsic erg cm^-3 s^-1. Label and JSON provenance are
    explicit caller assertions. Atomic no-overwrite publication; incomplete
    streams are never published. Original BHW compound rows are retained.
    SelectedEmission results use a separate v2 schema, storing calculated
    contribution, status and model temperature. Older readers reject v2.
    A store is not a new geometry qualification or a multi-line atomic cache.
    """
    size=_size(chunk_size)
    if not isinstance(label,str) or not label.strip(): raise ValueError("Supply a nonempty field label")
    if compression not in (None,"gzip","lzf"): raise ValueError("Unsupported compression")
    path=Path(filename)
    if path.exists(): raise FileExistsError(path)
    h5py=_h5py()
    fd,tmp=tempfile.mkstemp(prefix="."+path.name+".",suffix=".tmp",dir=path.parent)
    os.close(fd)
    count=0; mass=volume=lum=0.
    selected_mode=None; selected_totals={}; selected_provenance=None
    try:
        with h5py.File(tmp,"w") as f:
            f.attrs.update(schema="chianti-tools-emission-store-v1",complete=False,label=label,
                           unit="erg cm^-3 s^-1",provenance=json.dumps(provenance or {},allow_nan=False))
            # Preserve the typed selection result instead of coercing it to an array.
            if evaluator is not None:
                pairs=_evaluated_pairs(cells,evaluator,size)
            else:
                pairs=cells
            for c,e in pairs:
                result=e if isinstance(e,SelectedEmission) else None
                mode=result is not None
                if selected_mode is not None and selected_mode!=mode:
                    raise ValueError("Cannot mix selected and intrinsic emission chunks")
                selected_mode=mode
                if mode:
                    if result.cells is not c: raise ValueError("Selected emission parent mismatch")
                    encoded_policy=json.dumps(result.provenance,sort_keys=True,allow_nan=False)
                    if selected_provenance is not None and encoded_policy!=selected_provenance:
                        raise ValueError("Inconsistent selection provenance across chunks")
                    selected_provenance=encoded_policy
                    for k,val in result.summary().items():
                        if isinstance(val,dict):
                            dest=selected_totals.setdefault(k,{q:0 for q in val})
                            for key,x in val.items(): dest[key]+=x
                        else: selected_totals[k]=selected_totals.get(k,0)+val
                    e=result.contribution
                e=_emissivity(c,e)
                _check(c,e)
                # Pair input is already materialized by the caller; enforce the stated bound.
                if len(e)>size: raise ValueError("Paired chunk exceeds chunk_size")
                meta=_metadata(c)
                encoded=json.dumps(meta,sort_keys=True,allow_nan=False)
                a=_pack(c,meta)
                if not count:
                    f.attrs["cell_metadata"]=encoded
                    opt=dict(maxshape=(None,),chunks=(min(size,len(e)),),compression=compression,fletcher32=True)
                    d=f.create_dataset("cells",shape=(0,),dtype=a.dtype,**opt)
                    q=f.create_dataset("emissivity",shape=(0,),dtype="f8",**opt)
                    if mode:
                        status=f.create_dataset("selection_status",shape=(0,),dtype="u1",**opt)
                        mt=f.create_dataset("model_temperature_K",shape=(0,),dtype="f8",**opt)
                    scal=f.create_group("scalars")
                    for i,k in enumerate(meta["scalars"]):
                        scal.create_dataset(str(i),shape=(0,),dtype="f8",**opt)
                elif encoded!=f.attrs["cell_metadata"] or a.dtype!=d.dtype:
                    raise ValueError("Inconsistent source metadata or schema across chunks")
                end=count+len(e)
                for ds,data in [(d,a),(q,e)]+[(scal[str(i)],c.passive_scalars[k]) for i,k in enumerate(meta["scalars"])]:
                    ds.resize(end,axis=0); ds[count:end]=data
                if mode:
                    for ds,data in [(status,result.status),(mt,result.model_temperature)]:
                        ds.resize(end,axis=0); ds[count:end]=data
                count=end
                mass+=float(np.sum(c.mass_density*c.cell_volume))
                volume+=float(np.sum(c.cell_volume))
                lum+=float(np.sum(e*c.cell_volume))
            if not count or not np.isfinite([mass,volume,lum]).all():
                raise ValueError("Empty store or nonfinite totals")
            if selected_mode:
                f.attrs.update(schema="chianti-tools-selected-emission-store-v2",selection_provenance=selected_provenance,selection_summary=json.dumps(selected_totals,allow_nan=False),
                               selection_status_codes=json.dumps(STATUS),power_semantics="selected calculated contribution only; excluded/unsupported power unknown")
            f.attrs.update(complete=True,cells=count,mass_g=mass,volume_cm3=volume,luminosity_erg_s=lum)
            f.flush()
        # Hard-link publication is atomic and never overwrites an existing file.
        os.link(tmp,path)
    finally:
        os.unlink(tmp)
    return emission_store_metadata(path)

def _header(f):
    if f.attrs.get("schema") not in ("chianti-tools-emission-store-v1","chianti-tools-selected-emission-store-v2") or not f.attrs.get("complete",False):
        raise ValueError("Invalid or incomplete emission store")
    count=int(f.attrs["cells"])
    if count<=0 or f["cells"].shape!=(count,) or f["emissivity"].shape!=(count,):
        raise ValueError("Inconsistent emission store length")
    meta=json.loads(f.attrs["cell_metadata"])
    if any(f["scalars"][str(i)].shape!=(count,) for i in range(len(meta["scalars"]))):
        raise ValueError("Inconsistent scalar length")
    selected=f.attrs["schema"]=="chianti-tools-selected-emission-store-v2"
    if selected != ("selection_provenance" in f.attrs): raise ValueError("Inconsistent selected-store schema")
    if selected and any(k not in f or f[k].shape!=(count,) for k in ("selection_status","model_temperature_K")):
        raise ValueError("Inconsistent selected emission arrays")
    return meta

def emission_store_metadata(filename):
    """Read summary/provenance only, without materializing cells."""
    with _h5py().File(filename,"r") as f:
        meta=_header(f)
        result={**{k:_plain(f.attrs[k]) for k in ("label","unit","cells","mass_g","volume_cm3","luminosity_erg_s")},
                "source":meta["source"],"kind":meta["kind"],"provenance":json.loads(f.attrs["provenance"])}
        if "selection_provenance" in f.attrs:
            result.update(selection_provenance=json.loads(f.attrs["selection_provenance"]),selection_summary=json.loads(f.attrs["selection_summary"]),power_semantics=f.attrs["power_semantics"])
        return result

def iter_emission_store(filename, *, chunk_size=65536, allow_selected=False):
    """Replay aligned (HydroCells, emissivity) pairs in independently sized batches.

    No access to the original simulation or atomic database is required.
    Selected v2 stores require explicit allow_selected=True. The vector
    then represents calculated contribution only, not total physical power.
    """
    size=_size(chunk_size)
    if allow_selected:
        with _h5py().File(filename,"r") as f:
            _header(f); is_selected="selection_provenance" in f.attrs
        if is_selected:
            for result in iter_selected_emission_store(filename,chunk_size=size):
                yield result.cells,result.contribution
            return
    with _h5py().File(filename,"r") as f:
        meta=_header(f)
        if "selection_provenance" in f.attrs:
            raise ValueError("Selected store: explicitly use allow_selected=True for calculated contribution or iter_selected_emission_store for status")
        for start in range(0,int(f.attrs["cells"]),size):
            s=slice(start,start+size)
            c=_restore(f["cells"][s],meta,{k:f["scalars"][str(i)][s] for i,k in enumerate(meta["scalars"])})
            e=_emissivity(c,f["emissivity"][s])
            _check(c,e)
            yield c,e


def iter_selected_emission_store(filename, *, chunk_size=65536):
    """Replay SelectedEmission objects, restoring unknown emissivity as NaN."""
    size=_size(chunk_size)
    with _h5py().File(filename,"r") as f:
        meta=_header(f)
        if "selection_provenance" not in f.attrs: raise ValueError("Expected selected emission store")
        provenance=json.loads(f.attrs["selection_provenance"])
        for start in range(0,int(f.attrs["cells"]),size):
            sl=slice(start,start+size)
            c=_restore(f["cells"][sl],meta,{k:f["scalars"][str(i)][sl] for i,k in enumerate(meta["scalars"])})
            e=_emissivity(c,f["emissivity"][sl]); _check(c,e)
            status=f["selection_status"][sl]; mt=f["model_temperature_K"][sl]
            if not np.isin(status,list(STATUS)).all(): raise ValueError("Invalid selection status")
            active=np.isin(status,[1,4,5])
            if np.any(e[~active]!=0) or not np.isfinite(mt[active]).all() or not np.isnan(mt[~active]).all():
                raise ValueError("Invalid selected emission data")
            yield SelectedEmission(c,np.where(active,e,np.nan),status,mt,provenance)
