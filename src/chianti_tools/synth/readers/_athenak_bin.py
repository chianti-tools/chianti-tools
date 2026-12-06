"""AthenaK binary mesh dump v1.1, full Cartesian Newtonian primitive blocks.

Layout verified against AthenaK vis/python/bin_convert.py and the binary
writer. No uniform-grid conversion or interpolation is performed.
"""
from pathlib import Path
import numpy as np
from ._common import CodeUnits, MeshInfo, physical_cells, MYR
from ._vtk import flatten_xyz


def read_athenak_binary(filename, *, units=CodeUnits(), gamma=5/3, mu=0.61, scalars=None):
    """Read a single full-domain AthenaK .bin snapshot (native byte order).

    Slices, coarsened output, ghost-inclusive output and rank fragments
    are not supported as full snapshots. Fields must be Newtonian
    primitive density, velocity and pressure or internal energy density.
    """
    def exact(f, n):
        data=f.read(n)
        if len(data)!=n:
            raise ValueError("Truncated AthenaK binary file")
        return data
    def parameter(f, key):
        line=f.readline().decode("ascii").strip()
        k, sep, val=line.partition("=")
        if not sep or k.strip()!=key:
            raise ValueError(f"Expected AthenaK binary header {key}")
        return val.strip()
    def read_array(f, dtype, n):
        return np.frombuffer(exact(f,np.dtype(dtype).itemsize*n),dtype=dtype)
    filename=Path(filename)
    parts=[[] for _ in range(11)]
    levels=[]; gids=[]; lids=[]; extras={k:[] for k in (scalars or {})}
    with filename.open("rb") as f:
        if f.readline().strip()!=b"Athena binary output version=1.1":
            raise ValueError("Only AthenaK binary output version 1.1 is supported")
        count=int(parameter(f,"size of preheader"))
        if not 2<=count<=100:
            raise ValueError("Invalid AthenaK binary preheader")
        hdr={}
        for _ in range(count-1):
            k,sep,v=f.readline().decode("ascii").partition("=")
            if not sep: raise ValueError("Invalid AthenaK binary preheader")
            hdr[k.strip()]=v.strip()
        locsize=int(hdr["size of location"]); varsize=int(hdr["size of variable"])
        if locsize not in (4,8) or varsize not in (4,8):
            raise ValueError("Unsupported AthenaK binary floating-point size")
        nvars=int(parameter(f,"number of variables"))
        k,sep,v=f.readline().decode("ascii").partition(":")
        names=v.split()
        if k.strip()!="variables" or not sep or len(names)!=nvars or len(set(names))!=nvars:
            raise ValueError("Invalid AthenaK binary variable list")
        size=int(parameter(f,"header offset"))
        if size<0 or size>filename.stat().st_size-f.tell():
            raise ValueError("Invalid AthenaK binary header length")
        sections={}; section=None
        for raw in exact(f,size).decode("ascii").splitlines():
            line=raw.split("#",1)[0].strip()
            if line.startswith("<") and line.endswith(">"):
                section=line[1:-1]; sections.setdefault(section,{})
            elif line and section and "=" in line:
                k,v=line.split("=",1); sections[section][k.strip()]=v.strip()
        mesh=sections["mesh"]; block=sections["meshblock"]
        root=np.array([int(mesh[f"nx{i}"]) for i in (1,2,3)])
        dims=np.array([int(block[f"nx{i}"]) for i in (1,2,3)])
        lo=np.array([float(mesh[f"x{i}min"]) for i in (1,2,3)])
        hi=np.array([float(mesh[f"x{i}max"]) for i in (1,2,3)])
        ghost=int(mesh["nghost"])
        if (np.any(root<2) or np.any(dims<1) or np.any(root%dims) or ghost<0
                or np.any(~np.isfinite([lo,hi])) or np.any(hi<=lo)):
            raise ValueError("Invalid or non-3D AthenaK Cartesian grid")
        # Do not interpret relativistic primitive variables as ordinary velocities.
        coord=sections.get("coord",{})
        if any(coord.get(k,"false").lower() in ("true","1") for k in ("general_rel","special_rel")):
            raise ValueError("Relativistic AthenaK geometry is not supported")
        def variable(*choices):
            for x in choices:
                if x in names: return names.index(x)
            raise KeyError(f"Required AthenaK variable missing: {choices}")
        index=[variable("dens","rho","density"),
               variable("velx","vel1","vx"),variable("vely","vel2","vy"),variable("velz","vel3","vz")]
        pressure="press" in names or "pressure" in names
        index.append(variable("press","pressure") if pressure else variable("eint"))
        if not np.isfinite(gamma) or gamma<=1:
            raise ValueError("gamma must exceed 1")
        scalar_index={k:variable(v) for k,v in (scalars or {}).items()}
        file_size=filename.stat().st_size
        block_id=0
        while f.tell()<file_size:
            bounds=read_array(f,"=i4",6).astype(np.int64).reshape(3,2)-ghost
            logical=read_array(f,"=i4",4).astype(np.int64)
            geom=read_array(f,f"=f{locsize}",6).astype(float).reshape(3,2)
            lev=int(logical[3])
            if np.any(bounds[:,0]!=0) or np.any(bounds[:,1]!=dims-1):
                raise ValueError("Expected full active meshblocks (no slices, coarsening or ghosts)")
            if lev<0 or lev>50 or np.any(logical[:3]<0):
                raise ValueError("Invalid AthenaK meshblock logical location")
            scale=2.**lev
            expected_width=(hi-lo)/(root/dims)/scale
            expected_lo=lo+logical[:3]*expected_width
            expected_hi=expected_lo+expected_width
            tol=32*np.finfo(f"f{locsize}").eps*np.maximum(np.abs(lo),np.abs(hi))
            if (np.any(~np.isfinite(geom)) or np.any(geom[:,1]<=geom[:,0])
                or np.any(np.abs(geom[:,0]-expected_lo)>tol)
                or np.any(np.abs(geom[:,1]-expected_hi)>tol)
                or np.any(logical[:3]>=(root/dims)*scale)):
                raise ValueError("Meshblock bounds inconsistent with root/level/logical location")
            n=int(np.prod(dims))
            if n*nvars*varsize>file_size-f.tell():
                raise ValueError("Truncated AthenaK binary field payload")
            vals=read_array(f,f"=f{varsize}",n*nvars).reshape(nvars,n)
            width=(geom[:,1]-geom[:,0])/dims
            xyz=flatten_xyz(*(geom[a,0]+(np.arange(dims[a])+.5)*width[a] for a in range(3)))
            for a in range(3):
                parts[a].append(xyz[a]); parts[a+3].append(np.full(n,width[a]))
            for a,i in enumerate(index):
                parts[6+a].append(vals[i] if a!=4 or pressure else (gamma-1)*vals[i].astype(float))
            for k,i in scalar_index.items(): extras[k].append(vals[i])
            levels.append(np.full(n,lev,dtype=np.int32))
            gids.append(np.full(n,block_id,dtype=np.int64))
            lids.append(np.arange(n,dtype=np.int64))
            block_id+=1
    if not block_id: raise ValueError("No AthenaK meshblocks")
    a=[np.concatenate(p) for p in parts]
    volume=np.sum(a[3]*a[4]*a[5])
    # Reject a sliced/rank-fragment file rather than silently call it full.
    if not np.isclose(volume,np.prod(hi-lo),rtol=1e-5,atol=0):
        raise ValueError("AthenaK binary file does not cover full domain volume; rank fragments unsupported")
    meta=MeshInfo(np.concatenate(levels),np.concatenate(gids),np.concatenate(lids),
                  "AthenaK v1.1 binary block ordinal; native level","full active output blocks",
                  lo*units.length_cm,hi*units.length_cm,root)
    return physical_cells(a[:3],a[3:6],a[7:10],a[6],a[10],units=units,mu=mu,
                          time=float(hdr["time"])*units.time_s/MYR,source=str(filename),mesh=meta,
                          passive_scalars={k:np.concatenate(v) for k,v in extras.items()})
