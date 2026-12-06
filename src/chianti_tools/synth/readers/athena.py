"""Athena++ ATHDF and AthenaPK PHDF readers adapted from the supplied yt scripts."""
import numpy as np
from ._common import CodeUnits, MeshInfo, physical_cells

def _load(filename, units):
    try:
        import yt
    except ImportError as exc:
        raise ImportError("Athena++/AthenaPK readers require optional dependency yt") from exc
    return yt.load(str(filename), units_override={
        "length_unit": (units.length_cm, "cm"),
        "time_unit": (units.time_s, "s"),
        "mass_unit": (units.mass_g, "g"),
    })

def _mesh_info(ds, ad, pos, units, kind, index_arrays=None):
    # yt geometric fields use exactly the same leaf selection as primitive fields.
    def integer_field(name):
        a=np.asarray(ad["index",name])
        if not np.all(np.isfinite(a)) or np.any(a < 0) or np.any(a != np.floor(a)):
            raise ValueError(f"Invalid yt {name}")
        return a.astype(np.int64)
    level=integer_field("grid_level")
    gid=integer_field("grid_indices")
    dims,left,right,native_levels=_index_arrays(ds) if index_arrays is None else index_arrays
    if np.any(gid >= len(dims)) or np.any(level != native_levels[gid]):
        raise ValueError("yt leaf IDs/levels do not match meshblock index")
    local=np.zeros(gid.size,dtype=np.int64)
    stride=np.ones(gid.size,dtype=np.int64)
    # Stretched Athena++ grid: locate the actual native faces, not mean widths.
    if getattr(ds,"_nonuniform",False):
        order=np.argsort(gid,kind="stable")
        boundaries=np.r_[0,np.flatnonzero(np.diff(gid[order]))+1,len(gid)]
        for start,stop in zip(boundaries[:-1],boundaries[1:]):
            rows=order[start:stop]
            block=gid[rows[0]]
            offset=1
            for axis in range(3):
                faces=np.asarray(ds._handle[f"x{axis+1}f"][block],dtype=float)
                idx=np.searchsorted(faces,pos[axis][rows],side="right")-1
                if np.any(idx<0) or np.any(idx>=dims[block,axis]):
                    raise ValueError("Cell center outside native meshblock")
                local[rows]+=offset*idx
                offset*=dims[block,axis]
    else:
        for a in range(3):
            n=dims[gid,a]
            q=(pos[a]-left[gid,a])/(right[gid,a]-left[gid,a])*n-0.5
            idx=np.rint(q).astype(np.int64)
            if np.any(idx<0) or np.any(idx>=n) or np.any(np.abs(q-idx)>1e-5):
                raise ValueError("Cell centers do not align with yt meshblock")
            local+=stride*idx
            stride*=n
    return MeshInfo(level,gid,local,f"{kind}: yt meshblock index; local x-fastest",
                    "yt all_data leaf selection",
                    ds.domain_left_edge.to_value("code_length")*units.length_cm,
                    ds.domain_right_edge.to_value("code_length")*units.length_cm,
                    ds.domain_dimensions)

def _index_arrays(ds):
    index=ds.index
    return (np.asarray(index.grid_dimensions,dtype=np.int64),
            np.asarray(index.grid_left_edge.to_value("code_length")),
            np.asarray(index.grid_right_edge.to_value("code_length")),
            np.asarray([g.Level for g in index.grids]))

def _validated_dataset(filename, units, kind):
    ds=_load(filename,units)
    geometry=getattr(ds.geometry,"value",ds.geometry)
    if str(geometry).lower() != "cartesian":
        raise ValueError(f"Only Cartesian geometry is supported, got {geometry}")
    if getattr(ds,"dimensionality",3) != 3:
        raise ValueError("Expected a three-dimensional Cartesian snapshot")
    if kind=="athenapk" and hasattr(ds,"_handle") and ds._handle["Info"].attrs.get("IncludesGhost",0):
        raise ValueError("Ghost-inclusive Parthenon snapshots are not supported; save active cells only")
    return ds

def _read_selection(ds, ad, filename, *, units, mu, kind, scalars, index_arrays=None):
    native=list(ds.field_list)
    # The supplied scripts use native fields (not yt-derived gas aliases).
    def field(names):
        for name in names:
            matches=[f for f in native if f[-1].lower()==name.lower()]
            if len(matches)==1:
                return np.asarray(ad[matches[0]],dtype=float)
            if len(matches)>1:
                raise ValueError(f"Ambiguous native field {name}: {matches}")
        raise KeyError(f"Required native field {names}; available: {native}")
    pos=tuple(np.asarray(ad[("index",a)].to_value("code_length"),dtype=float) for a in "xyz")
    widths=tuple(np.asarray(ad[("index","d"+a)].to_value("code_length"),dtype=float) for a in "xyz")
    if kind=="athenapp":
        rho=field(["rho"])
        p=field(["press"])
        vel=tuple(field([f"vel{i}"]) for i in (1,2,3))
    else:
        rho=field(["prim_density","prim.density"])
        p=field(["prim_pressure","prim.pressure"])
        vel=tuple(field([f"prim_velocity_{i}",f"prim.velocity_{i}",f"prim.velocity_{a}"]) for i,a in enumerate("xyz",1))
    # Primitive fields in these supplied outputs are in native code units.
    return physical_cells(pos,widths,vel,rho,p,units=units,mu=mu,
                          time=float(ds.current_time.to_value("Myr")),source=str(filename),
                          mesh=_mesh_info(ds,ad,pos,units,kind,index_arrays),
                          passive_scalars={name:field([native_name]) for name,native_name in (scalars or {}).items()})

def _read(filename, *, units, mu, kind, scalars):
    ds=_validated_dataset(filename,units,kind)
    return _read_selection(ds,ds.all_data(),filename,units=units,mu=mu,kind=kind,scalars=scalars)

def iter_athena_hdf5(filename, *, kind, units=CodeUnits(), mu=0.61, scalars=None):
    """Read one yt I/O meshblock at a time with the same active-cell selector."""
    ds=_validated_dataset(filename,units,kind)
    ad=ds.all_data()
    arrays=_index_arrays(ds)
    for sub in ad.chunks([], "io", chunk_sizing="just_one"):
        if np.asarray(sub["index","x"]).size:
            yield _read_selection(ds,sub,filename,units=units,mu=mu,
                                  kind=kind,scalars=scalars,index_arrays=arrays)

def read_athenapp(filename, *, units=CodeUnits(), mu=0.61, scalars=None):
    """Read Cartesian ATHDF primitive output through yt's AMR-aware cell selection."""
    return _read(filename,units=units,mu=mu,kind="athenapp",scalars=scalars)

def read_athenapk(filename, *, units=CodeUnits(), mu=0.61, scalars=None):
    """Read Cartesian PHDF primitive output through yt's AMR-aware cell selection."""
    return _read(filename,units=units,mu=mu,kind="athenapk",scalars=scalars)
