"""Cartesian AthenaK legacy VTK reader using the recovered parser."""
import re
from pathlib import Path
import numpy as np
from ._vtk import parse_vtk_legacy, cell_centers_1d, flatten_xyz
from ._common import CodeUnits, MeshInfo, physical_cells, MYR

def read_athenak(filename, *, units=CodeUnits(), gamma=5/3, mu=0.61, scalars=None):
    """Read native cell data; return aligned flat cells (x fastest in VTK)."""
    if Path(filename).suffix.lower()==".bin":
        from ._athenak_bin import read_athenak_binary
        return read_athenak_binary(filename,units=units,gamma=gamma,mu=mu,scalars=scalars)
    vtk = parse_vtk_legacy(filename)
    if vtk["dataset"] not in ("STRUCTURED_POINTS", "RECTILINEAR_GRID"):
        raise ValueError("Only Cartesian structured VTK grids are supported")
    if vtk["cell_data_n"] is None or min(vtk["dims"]) < 2:
        raise ValueError("Expected three-dimensional CELL_DATA")
    axes = cell_centers_1d(vtk)
    pos = flatten_xyz(*axes)
    if vtk["cell_data_n"] != pos[0].size:
        raise ValueError("VTK geometry and CELL_DATA count mismatch")
    if vtk["dataset"] == "STRUCTURED_POINTS":
        widths = tuple(np.full(pos[0].size, s) for s in vtk["spacing"])
    else:
        widths = flatten_xyz(*(np.diff(vtk[k]) for k in ("xcoords","ycoords","zcoords")))
    f=vtk["fields"]
    def field(*names):
        for name in names:
            if name in f:
                return f[name]
        raise KeyError(f"Required native field missing: {names}")
    rho=field("dens","density","rho")
    vel=tuple(field(*names) for names in (("velx","vx","vel1"),("vely","vy","vel2"),("velz","vz","vel3")))
    if not np.isfinite(gamma) or gamma <= 1:
        raise ValueError("gamma must exceed 1")
    if "press" in f:
        p=f["press"]
    else:
        p=(gamma-1)*field("eint")
    time=vtk["time"]
    if time is None:
        with open(filename,"rb") as stream:
            stream.readline()
            match=re.search(rb"\btime\s*=\s*([+\-0-9.eE]+)",stream.readline())
        time=float(match.group(1)) if match else None
    n=pos[0].size
    mesh=MeshInfo(np.zeros(n,dtype=np.int32), np.zeros(n,dtype=np.int64),
                  np.arange(n,dtype=np.int64), "VTK exported grid (original refinement unknown)",
                  "exported CELL_DATA", tuple(np.min(x-d/2)*units.length_cm for x,d in zip(pos,widths)),
                  tuple(np.max(x+d/2)*units.length_cm for x,d in zip(pos,widths)),
                  tuple(int(x)-1 for x in vtk["dims"]))
    return physical_cells(pos,widths,vel,rho,p,units=units,mu=mu,mesh=mesh,
                          time=None if time is None else time*units.time_s/MYR,source=str(Path(filename)),
                          passive_scalars={name:field(native_name) for name,native_name in (scalars or {}).items()})
