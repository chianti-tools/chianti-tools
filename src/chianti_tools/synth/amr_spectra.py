"""Native-leaf multiresolution velocity synthesis, with optional persistent NPY cube."""
from __future__ import annotations
from dataclasses import dataclass
import json
import operator
import os
from pathlib import Path
import shutil
import tempfile
import numpy as np
from .. import cie
from .model import _WEIGHTS
from .readers._common import KB
from .emission import LineEmission
from .spectra import PPVCube, _AMU
from .multiresolution import _edges, _footprints, _input_pairs

@dataclass
class AMRPPVCube(PPVCube):
    """PPV with separate spatial/depth and velocity-window losses.

    Pixel area may be a 2D array for nonuniform sky grids. Cube values
    are integrated luminosities, not channel densities. Disk cubes are
    read-only NumPy memmaps; reductions need only sky-plane memory.
    """
    sky_luminosity: float
    spatial_lost_luminosity: float
    spectral_lost_luminosity: float
    cells: int
    depth_cm: tuple | None
    storage_path: str | None = None
    deposition: dict | None = None

    @property
    def lost_luminosity(self):
        return self.spatial_lost_luminosity+self.spectral_lost_luminosity


def _positive_int(x,name):
    if isinstance(x,(bool,np.bool_)): raise ValueError(f"{name} must be a positive integer")
    n=operator.index(x)
    if n<1: raise ValueError(f"{name} must be positive")
    return n


def _metadata(q):
    return dict(schema="chianti-tools-amr-ppv-v1",unit="erg s-1",
        ion=q.ion,wavelength=q.wavelength,los_axis=q.los_axis,los_sign=q.los_sign,
        horizontal_edges_cm=q.horizontal_edges_cm.tolist(),vertical_edges_cm=q.vertical_edges_cm.tolist(),
        velocity_edges_kms=q.velocity_edges_kms.tolist(),thermal=q.thermal,
        instrumental_fwhm_kms=q.instrumental_fwhm_kms,depth_cm=q.depth_cm,
        cells=q.cells,input_luminosity=q.input_luminosity,sky_luminosity=q.sky_luminosity,
        spatial_lost_luminosity=q.spatial_lost_luminosity,
        spectral_lost_luminosity=q.spectral_lost_luminosity,deposition=q.deposition)


def load_amr_ppv(directory):
    """Open a completed disk-backed PPV product without reading the entire cube."""
    path=Path(directory)
    m=json.loads((path/"metadata.json").read_text())
    if m.get("schema")!="chianti-tools-amr-ppv-v1" or m.get("unit")!="erg s-1":
        raise ValueError("Invalid AMR PPV schema")
    he,ve,edges=(_edges(m[k]) for k in ("horizontal_edges_cm","vertical_edges_cm","velocity_edges_kms"))
    axis=m["los_axis"]
    if axis not in ("x","y","z"): raise ValueError("Invalid LOS axis")
    h,v=[a for a in "xyz" if a!=axis]
    cube=np.load(path/"luminosity.npy",mmap_mode="r",allow_pickle=False)
    if cube.dtype!=np.dtype("float64") or cube.shape!=(len(edges)-1,len(ve)-1,len(he)-1):
        raise ValueError("Invalid disk PPV shape or dtype")
    return AMRPPVCube(m["ion"],m["wavelength"],axis,h,v,he,ve,edges,
        np.outer(np.diff(ve),np.diff(he)),cube,m["input_luminosity"],m["los_sign"],m["thermal"],
        m["instrumental_fwhm_kms"],m["sky_luminosity"],m["spatial_lost_luminosity"],
        m["spectral_lost_luminosity"],m["cells"],None if m["depth_cm"] is None else tuple(m["depth_cm"]),str(path),m.get("deposition"))


def ppv_amr(cells, velocity_edges_kms, emissivity=None, *, ion=None,wavelength=None,
            axis="z",horizontal_edges_cm,vertical_edges_cm,depth_cm=None,los_sign=1,
            thermal=False,instrumental_fwhm_kms=0.,chunk_size=65536,pair_budget=262144,
            max_cube_bytes=512*1024**2,output_dir=None,backend="python",threads=1):
    """Conservative axis-aligned native-leaf PPV (velocity, vertical, horizontal).

    Accept a LineEmission, HydroCells with emissivity, callable stream, or
    (HydroCells, emissivity) stream (e.g. iter_emission_store). For arrays
    or streams supply ion and rest wavelength in Angstrom explicitly.
    Exact rectangular spatial overlap and optional LOS depth; Gaussian
    CDF channel fractions (thermal + instrumental), without renormalizing
    clipped tails. All input velocities are Cartesian cm/s, positive
    recession for los_sign=+1. No relativistic Doppler, oblique view, PSF,
    fractional region masks or absorption. Audit leaf geometry beforehand.

    With output_dir, publish a new directory containing float64 NPY data
    and JSON metadata; no in-memory 3-D output allocation. max_cube_bytes
    limits only resident output, not disk size. OS page cache is not a
    strict RSS cap. The returned object is compatible with PV, moments,
    channel maps and existing FITS export (uniform sky grid for FITS).
    backend="cpp" optionally accelerates exact footprint pairs, delta
    deposition and Gaussian CDF deposition. threads>1 uses OpenMP for
    independent pair ranges and Gaussian channel rows. Python is the default;
    the C++ backend must be compiled explicitly. Loss accounting is unchanged.
    """
    from .native import _Depositor
    dep=_Depositor(backend,threads)
    if isinstance(cells,LineEmission):
        if emissivity is not None: raise ValueError("LineEmission already supplies emissivity")
        line=cells
        if ion is not None and ion!=line.ion: raise ValueError("Conflicting ion")
        if wavelength is not None and wavelength!=line.matched_wavelength: raise ValueError("Conflicting wavelength")
        ion,wavelength=line.ion,line.matched_wavelength
        cells,emissivity=line.plasma.cells,line
    elif isinstance(emissivity,LineEmission):
        line=emissivity
        if ion is not None and ion!=line.ion: raise ValueError("Conflicting ion")
        if wavelength is not None and wavelength!=line.matched_wavelength: raise ValueError("Conflicting wavelength")
        ion,wavelength=line.ion,line.matched_wavelength
    if not isinstance(ion,str) or not ion.strip() or wavelength is None:
        raise ValueError("Supply ion and rest wavelength for an emissivity stream")
    wavelength=float(wavelength)
    if not np.isfinite(wavelength) or wavelength<=0: raise ValueError("Invalid rest wavelength")
    if axis not in ("x","y","z") or los_sign not in (-1,1): raise ValueError("Invalid axis or LOS sign")
    chunk_size=_positive_int(chunk_size,"chunk_size"); pair_budget=_positive_int(pair_budget,"pair_budget")
    max_cube_bytes=_positive_int(max_cube_bytes,"max_cube_bytes")
    he,ve,edges=map(_edges,(horizontal_edges_cm,vertical_edges_cm,velocity_edges_kms))
    if depth_cm is not None:
        depth_cm=tuple(_edges(depth_cm))
        if len(depth_cm)!=2: raise ValueError("depth_cm needs two edges")
    fwhm=float(instrumental_fwhm_kms)
    if not np.isfinite(fwhm) or fwhm<0: raise ValueError("Invalid instrumental FWHM")
    mass=None
    if thermal:
        z,_,_=cie.ion_to_z_stage(ion)
        if not 0<z<len(_WEIGHTS): raise ValueError("Unsupported ion mass")
        mass=_WEIGHTS[z]*_AMU
    if thermal or fwhm>0:
        try: from scipy.special import ndtr
        except ImportError as exc: raise ImportError("Gaussian broadening requires scipy") from exc
    d="xyz".index(axis); h,v=[i for i in range(3) if i!=d]
    nb,nv,nh=len(edges)-1,len(ve)-1,len(he)-1
    shape=(nb,nv,nh)
    directory=None if output_dir is None else Path(output_dir)
    tmp=None
    if directory is None:
        if nb*nv*nh*8>max_cube_bytes: raise ValueError("PPV cube exceeds max_cube_bytes; supply output_dir")
        cube=np.zeros(shape)
    else:
        if directory.exists(): raise FileExistsError(directory)
        if shutil.disk_usage(directory.parent).free<nb*nv*nh*8+4096:
            raise OSError("Insufficient disk space for PPV cube")
        tmp=Path(tempfile.mkdtemp(prefix="."+directory.name+".",dir=directory.parent))
        try: cube=np.lib.format.open_memmap(tmp/"luminosity.npy",mode="w+",dtype="float64",shape=shape)
        except BaseException:
            shutil.rmtree(tmp); raise
    try:
        flat=cube.reshape(nb,-1)
        lin=sky=spatial_loss=spectral_loss=0.
        count=0
        for c,e in _input_pairs(cells,emissivity):
            n=e.size
            if e.ndim!=1 or len(c.position_cm)!=3 or len(c.width_cm)!=3 or len(c.velocity_cm_s)!=3:
                raise ValueError("Expected aligned Cartesian fields")
            if any(np.shape(a)!=(n,) for a in (*c.position_cm,*c.width_cm,*c.velocity_cm_s)):
                raise ValueError("Expected aligned Cartesian fields")
            if thermal and np.shape(c.temperature)!=(n,): raise ValueError("Invalid temperature shape")
            count+=n
            for start in range(0,n,chunk_size):
                s=slice(start,start+chunk_size)
                vol,frac,miss,pairs=_footprints(c,s,he,ve,h,v,d,depth_cm,pair_budget,dep)
                power=e[s]*vol
                lin+=float(power.sum()); sky+=float(np.sum(power*frac))
                spatial_loss+=float(np.sum(power*miss))
                speed=los_sign*np.asarray(c.velocity_cm_s[d][s],dtype=float)/1e5
                if not np.isfinite(speed).all(): raise ValueError("Nonfinite LOS velocity")
                sig=np.full(speed.shape,fwhm/np.sqrt(8*np.log(2)))
                if thermal:
                    t=np.asarray(c.temperature[s],dtype=float)
                    if not np.isfinite(t).all() or np.any(t<0): raise ValueError("Invalid temperature")
                    sig=np.hypot(sig,np.sqrt(KB*t/mass)/1e5)
                if not np.isfinite(sig).all(): raise ValueError("Nonfinite Gaussian dispersion")
                channel=np.searchsorted(edges,speed,side="right")-1
                channel[speed==edges[-1]]=nb-1
                delta=sig==0
                outside=(channel<0)|(channel>=nb)
                spectral_loss+=float(np.sum((power*frac)[delta&outside]))
                g=(~delta)&(power>0)&(frac>0)
                if g.any():
                    tail=ndtr((edges[0]-speed[g])/sig[g])+ndtr((speed[g]-edges[-1])/sig[g])
                    spectral_loss+=float(np.sum(power[g]*frac[g]*tail))
                for ids,pixel,dv in pairs:
                    p=dv*e[s][ids]
                    keep=(p>0)&delta[ids]&~outside[ids]
                    if keep.any(): dep.delta(flat,channel[ids[keep]],pixel[keep],p[keep])
                    broad=(p>0)&~delta[ids]
                    if broad.any():
                        vel=speed[ids[broad]]; sigma=sig[ids[broad]]
                        pix=pixel[broad]; pp=p[broad]
                        dep.gaussian(flat,edges,vel,sigma,pix,pp)
        if not count or not np.isfinite([lin,sky,spatial_loss,spectral_loss]).all():
            raise ValueError("Empty input or nonfinite luminosity budget")
        # Plane-wise checks and reductions avoid a full cube-sized boolean temporary.
        total=0.
        for plane in cube:
            if not np.isfinite(plane).all() or np.any(plane<0): raise ValueError("Invalid PPV luminosity")
            total+=float(plane.sum())
        if not np.isfinite(total): raise ValueError("Nonfinite total luminosity")
        q=AMRPPVCube(ion,wavelength,axis,"xyz"[h],"xyz"[v],he,ve,edges,
            np.outer(np.diff(ve),np.diff(he)),cube,lin,int(los_sign),bool(thermal),fwhm,
            sky,spatial_loss,spectral_loss,count,depth_cm,deposition=dep.provenance())
        if tmp is None: return q
        (tmp/"metadata.json").write_text(json.dumps(_metadata(q),indent=2,allow_nan=False)+"\n")
        cube.flush()
        del q,flat,plane
        cube._mmap.close()
        if directory.exists(): raise FileExistsError(directory)
        os.rename(tmp,directory)
        tmp=None
        return load_amr_ppv(directory)
    finally:
        if tmp is not None:
            if isinstance(cube,np.memmap) and not cube._mmap.closed: cube._mmap.close()
            shutil.rmtree(tmp)
