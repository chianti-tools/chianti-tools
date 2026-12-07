"""Positive, conservative footprint deposition of Cartesian leaf-cell emission."""
from __future__ import annotations
from dataclasses import dataclass
import operator
import numpy as np
from .readers import HydroCells
from .readers._common import PC
from .emission import LineEmission

@dataclass
class MultiresolutionMap:
    """Map arrays ordered (vertical, horizontal); physical edges in cm."""
    los_axis: str
    horizontal_axis: str
    vertical_axis: str
    horizontal_edges_cm: np.ndarray
    vertical_edges_cm: np.ndarray
    luminosity_map: np.ndarray
    volume_map_cm3: np.ndarray
    input_luminosity: float
    expected_window_luminosity: float
    input_volume_cm3: float
    expected_window_volume_cm3: float
    depth_cm: tuple | None
    cells: int
    lost_luminosity: float
    deposition: dict | None = None

    @property
    def pixel_area_cm2(self):
        return np.outer(np.diff(self.vertical_edges_cm), np.diff(self.horizontal_edges_cm))

    @property
    def total_luminosity(self):
        return float(self.luminosity_map.sum())

    @property
    def column_emissivity(self):
        return self.luminosity_map/self.pixel_area_cm2

    @property
    def surface_brightness(self):
        return self.column_emissivity/(4*np.pi)

    @property
    def surface_brightness_arcsec2(self):
        return self.surface_brightness/(180*3600/np.pi)**2

    @property
    def path_length_cm(self):
        return self.volume_map_cm3/self.pixel_area_cm2

    @property
    def horizontal_edges_pc(self):
        return self.horizontal_edges_cm/PC

    @property
    def vertical_edges_pc(self):
        return self.vertical_edges_cm/PC


def _edges(values):
    a=np.array(values,dtype=float,copy=True)
    if a.ndim!=1 or a.size<2 or not np.isfinite(a).all() or not np.all(np.diff(a)>0):
        raise ValueError("Pixel edges must be finite strictly increasing vectors")
    return a


def _emissivity(cells, value):
    if isinstance(value,LineEmission):
        if value.plasma.cells is not cells:
            raise ValueError("LineEmission must match the input cells")
        if value.plasma.selection is not None:
            raise ValueError("Project intrinsic emission; fractional region masks have no exact footprint. Use depth_cm and pixel edges for exact box clipping.")
        value=value.emissivity
    a=np.asarray(value,dtype=float)
    if a.shape!=cells.cell_volume.shape or not np.isfinite(a).all() or np.any(a<0):
        raise ValueError("Expected aligned finite nonnegative emissivity")
    return a


def _input_pairs(cells,emissivity):
    if isinstance(cells,HydroCells):
        if emissivity is None: raise TypeError("Expected aligned emissivity")
        chunks=((cells,emissivity(cells) if callable(emissivity) else emissivity),)
    elif emissivity is None:
        chunks=iter(cells)
    elif callable(emissivity):
        chunks=((c,emissivity(c)) for c in cells)
    else:
        raise TypeError("Streaming projection requires a callable or paired chunks")
    for c,value in chunks:
        if not isinstance(c,HydroCells):
            raise TypeError("Expected HydroCells chunks")
        e=_emissivity(c,value)
        yield c,e


def _footprints(c,s,he,ve,h,v,d,depth_cm,pair_budget,depositor=None):
    """Return volume, per-cell window/miss fractions and bounded (cell,pixel,dV) batches."""
    nh,nv=len(he)-1,len(ve)-1
    p=[np.asarray(a[s],dtype=float) for a in c.position_cm]
    w=[np.asarray(a[s],dtype=float) for a in c.width_cm]
    vol=np.asarray(c.cell_volume[s],dtype=float)
    if (not all(np.isfinite(a).all() for a in p+w+[vol]) or
        any(np.any(a<=0) for a in w+[vol]) or
        not np.allclose(vol,w[0]*w[1]*w[2],rtol=1e-10,atol=0)):
        raise ValueError("Invalid cell geometry or inconsistent volume")
    lo=[p[i]-w[i]/2 for i in range(3)]
    hi=[p[i]+w[i]/2 for i in range(3)]
    if any(np.any(b<=a) for a,b in zip(lo,hi)):
        raise ValueError("Unrepresentable cell boundaries")
    def fractions(k, bounds):
        low,high=bounds
        l,r=lo[k],hi[k]
        miss=np.clip((np.maximum(0,low-l)+np.maximum(0,r-high))/w[k],0,1)
        keep=np.clip((np.minimum(r,high)-np.maximum(l,low))/w[k],0,1)
        keep=np.where(miss==0,1.,keep)
        return keep,miss
    hd,hm=fractions(h,(he[0],he[-1]))
    vd,vm=fractions(v,(ve[0],ve[-1]))
    dd,dm=(np.ones_like(vol),np.zeros_like(vol)) if depth_cm is None else fractions(d,depth_cm)
    frac=hd*vd*dd
    miss=hm+hd*vm+hd*vd*dm
    def deposit():
        active=np.flatnonzero(frac>0)
        if not active.size: return
        a,b=lo[h][active],hi[h][active]
        f,g=lo[v][active],hi[v][active]
        wx,wy=w[h][active],w[v][active]
        q=vol[active]*dd[active]
        i0=np.clip(np.searchsorted(he,a,side="right")-1,0,nh-1)
        i1=np.clip(np.searchsorted(he,b,side="left")-1,0,nh-1)
        j0=np.clip(np.searchsorted(ve,f,side="right")-1,0,nv-1)
        j1=np.clip(np.searchsorted(ve,g,side="left")-1,0,nv-1)
        nx=i1-i0+1
        pairs=nx*(j1-j0+1)
        single=pairs==1
        if single.any():
            idx=active[single]
            yield idx,i0[single]+nh*j0[single],vol[idx]*frac[idx]
        multi=~single
        if not multi.any(): return
        a,b,f,g,wx,wy,q,i0,j0,nx,pairs,active=[z[multi] for z in
            (a,b,f,g,wx,wy,q,i0,j0,nx,pairs,active)]
        ends=np.cumsum(pairs,dtype=np.int64)
        starts=ends-pairs
        for k in range(0,int(ends[-1]),pair_budget):
            if depositor is not None and depositor.lib is not None:
                yield depositor.pairs(a,b,f,g,wx,wy,q,i0,j0,nx,ends,active,he,ve,k,min(pair_budget,int(ends[-1])-k))
                continue
            flat=np.arange(k,min(k+pair_budget,ends[-1]),dtype=np.int64)
            cidx=np.searchsorted(ends,flat,side="right")
            offset=flat-starts[cidx]
            i=i0[cidx]+offset%nx[cidx]
            j=j0[cidx]+offset//nx[cidx]
            dx=np.maximum(0,np.minimum(b[cidx],he[i+1])-np.maximum(a[cidx],he[i]))
            dy=np.maximum(0,np.minimum(g[cidx],ve[j+1])-np.maximum(f[cidx],ve[j]))
            dv=q[cidx]*(dx/wx[cidx])*(dy/wy[cidx])
            yield active[cidx],i+nh*j,dv
    return vol,frac,miss,deposit()


def project_amr(cells, emissivity=None, *, axis="z", horizontal_edges_cm,
                vertical_edges_cm, depth_cm=None, chunk_size=65536,
                pair_budget=262144, backend="python", threads=1):
    """Conservatively project nonoverlapping Cartesian leaf cells.

    Supply HydroCells and an aligned emissivity array or LineEmission, or an
    iterable of HydroCells and a callable returning either per chunk, or
    an iterable of (HydroCells, emissivity) pairs with emissivity omitted.
    Emissivity is integrated over solid angle, erg cm^-3 s^-1.
    Explicit increasing pixel edges may be nonuniform. Optional depth_cm
    clips the LOS interval. Uniform emissivity within each native cell is
    assumed. Run validate_leaf_geometry on full snapshots before projection;
    this routine does not deduplicate or audit global overlaps.
    Memory O(N_pixels + chunk_size + pair_budget), excluding caller fields.
    No dense finest grid, no center assignment, no signed cancellation.
    backend="cpp" opts into the separately compiled synthesis library;
    threads>1 requires its OpenMP build. Geometry checks and budget equations
    are unchanged. Python remains the default reference.
    """
    from .native import _Depositor
    dep=_Depositor(backend,threads)
    if axis not in ("x","y","z"):
        raise ValueError("axis must be x, y or z")
    chunk_size,pair_budget=operator.index(chunk_size),operator.index(pair_budget)
    if min(chunk_size,pair_budget)<1:
        raise ValueError("chunk_size and pair_budget must be positive")
    he,ve=_edges(horizontal_edges_cm),_edges(vertical_edges_cm)
    h,v=[i for i in range(3) if "xyz"[i]!=axis]
    d="xyz".index(axis)
    if depth_cm is not None:
        depth_cm=tuple(_edges(depth_cm))
        if len(depth_cm)!=2:
            raise ValueError("depth_cm must have two bounds")
    nh,nv=len(he)-1,len(ve)-1
    power=np.zeros(nh*nv)
    volume=np.zeros_like(power)
    lin=lwin=vin=vwin=lost=0.
    count=0
    for c,e in _input_pairs(cells,emissivity):
        n=e.size
        if e.ndim!=1 or len(c.position_cm)!=3 or len(c.width_cm)!=3:
            raise ValueError("Expected aligned Cartesian cell arrays")
        if any(np.shape(a)!=(n,) for a in (*c.position_cm,*c.width_cm)):
            raise ValueError("Expected aligned Cartesian cell arrays")
        count+=n
        for start in range(0,n,chunk_size):
            s=slice(start,start+chunk_size)
            vol,frac,miss,pairs=_footprints(c,s,he,ve,h,v,d,depth_cm,pair_budget,dep)
            L=e[s]*vol
            lin+=float(L.sum())
            vin+=float(vol.sum())
            lost+=float(np.sum(L*miss))
            lwin+=float(np.sum(L*frac))
            vwin+=float(np.sum(vol*frac))
            for ids,pixel,dv in pairs:
                dep.maps(power[None,:],volume,e[s][None,:],ids,pixel,dv)
    if not count:
        raise ValueError("No input cells")
    if not np.isfinite([lin,lwin,vin,vwin,lost]).all() or not np.isfinite(power).all() or not np.isfinite(volume).all():
        raise ValueError("Nonfinite projected totals")
    return MultiresolutionMap(axis,"xyz"[h],"xyz"[v],he,ve,power.reshape(nv,nh),
        volume.reshape(nv,nh),lin,lwin,vin,vwin,depth_cm,count,lost,dep.provenance())
