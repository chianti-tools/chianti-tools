"""M12.6f: common diagnostics, nested radial aggregation and grid policy.

A grid is qualified only against a supplied convergence receipt and stated
profile/spectrum domain. Conservation alone cannot certify discretization.
"""
from dataclasses import dataclass
import numpy as np
from .energy import EnergyGrid
from .radial_transport import SphericalShellGrid

ENERGY_TARGET = 0.005
RADIAL_TARGET = 0.001
SIGNIFICANCE = 1e-8
BAND_EDGES_EV = (1., 13.6, 24.6, 54.4, 100., 300., 1000., 10000., 100000.)
NOMINAL_LADDER = (30,60,120,240,480,960,1920,3840,7680,15360)
RADIAL_LADDER = (16,32,64,128,256,512,1024)

def diagnostic_grid(nominal_groups):
    """Base logarithmic grid with common diagnostic band edges; add atomic
    and (if needed) FS10 electron thresholds via PreparedRadialEnergy."""
    return EnergyGrid.logarithmic(BAND_EDGES_EV[0],BAND_EDGES_EV[-1],nominal_groups,
                                  thresholds_eV=BAND_EDGES_EV)

def group_bands(values, edges, bands=BAND_EDGES_EV):
    """Aggregate integrated group quantities onto exactly aligned bands."""
    a=np.asarray(values,float);e=np.asarray(edges,float);b=np.asarray(bands,float)
    if e.ndim!=1 or b.ndim!=1 or len(e)<2 or len(b)<2 or a.ndim<1 or a.shape[-1]!=len(e)-1 or not np.isfinite(a).all() or not np.isfinite(e).all() or not np.isfinite(b).all() or np.any(np.diff(e)<=0) or np.any(np.diff(b)<=0):
        raise ValueError("invalid band inputs")
    idx=np.searchsorted(e,b)
    if np.any(idx>=len(e)) or not np.array_equal(e[idx],b) or idx[0]!=0 or idx[-1]!=len(e)-1:
        raise ValueError("bands must coincide with group edges and cover the full domain")
    return np.stack([a[...,i:j].sum(axis=-1) for i,j in zip(idx[:-1],idx[1:])],axis=-1)

def aggregate_shells(values, fine_faces, coarse_faces, *, volume_average=False):
    """Aggregate extensive quantities by sum, intensive by exact volume.
    Diagnostic faces must be identical members of the finer grid."""
    fine=SphericalShellGrid(fine_faces);coarse=SphericalShellGrid(coarse_faces)
    a=np.asarray(values,float)
    if a.ndim<1 or len(a)!=fine.nshells or not np.isfinite(a).all():
        raise ValueError("invalid shell values")
    idx=np.searchsorted(fine.faces_cm,coarse.faces_cm)
    if np.any(idx>=len(fine.faces_cm)) or not np.array_equal(fine.faces_cm[idx],coarse.faces_cm) or idx[0]!=0 or idx[-1]!=fine.nshells:
        raise ValueError("diagnostic faces must be nested and span the same domain")
    if volume_average:
        shape=(len(a),)+(1,)*(a.ndim-1)
        a=a*fine.volumes_cm3.reshape(shape)
    out=np.stack([a[i:j].sum(axis=0) for i,j in zip(idx[:-1],idx[1:])])
    if volume_average:out=out/coarse.volumes_cm3.reshape((coarse.nshells,)+(1,)*(out.ndim-1))
    if not np.isfinite(out).all():raise ValueError("nonrepresentable diagnostic")
    return out

def scaled_error(candidate, reference, *, significance=SIGNIFICANCE, scale=None):
    """Max absolute error normalized by per-channel maximum magnitude.
    A floor of significance times global maximum prevents negligible
    channels dominating. Exact all-zero references must stay zero.
    For group-face spectra pass incident band luminosities as scale.
    """
    a=np.asarray(candidate,float);b=np.asarray(reference,float)
    if a.shape!=b.shape or not a.size or not np.isfinite(a).all() or not np.isfinite(b).all() or not np.isfinite(significance) or not 0<significance<=1:
        raise ValueError("invalid convergence comparison")
    if scale is None:
        den=np.max(np.abs(b),axis=0) if b.ndim>0 else abs(b)
        floor=significance*np.max(abs(b))
    else:
        den=np.asarray(scale,float)
        if not np.isfinite(den).all() or np.any(den<0):raise ValueError("invalid normalization")
        floor=significance*np.max(den)
    den=np.maximum(den,floor)
    try:den=np.broadcast_to(den,a.shape)
    except ValueError as exc:raise ValueError("scale shape mismatch") from exc
    if np.any((den==0)&(a!=b)):return float("inf")
    return float(np.max(np.divide(abs(a-b),den,out=np.zeros_like(a),where=den>0)))

@dataclass(frozen=True)
class GridSelection:
    nominal_groups: int
    actual_groups: int
    maximum_error: float

def select_grid(rows, *, target=ENERGY_TARGET):
    """First cost-ordered passing candidate with next-two refinement passes.
    Each row must use the same cases/reference and explicit error metric.
    Does not assume monotonicity. A terminal lone pass is not qualified.
    """
    if not np.isfinite(target) or target<=0:raise ValueError("invalid target")
    rows=list(rows)
    prev=0;last_actual=0
    for row in rows:
        n=row["nominal_groups"];m=row["actual_groups"];e=row["maximum_error"]
        if (isinstance(n,(bool,np.bool_)) or not isinstance(n,(int,np.integer)) or
            isinstance(m,(bool,np.bool_)) or not isinstance(m,(int,np.integer)) or
            n<=prev or m<n or m<last_actual or not np.isfinite(e) or e<0):
            raise ValueError("invalid or unordered convergence rows")
        prev=n;last_actual=m
    for i,row in enumerate(rows[:-2]):
        if all(x["maximum_error"]<=target for x in rows[i:i+3]):
            return GridSelection(row["nominal_groups"],row["actual_groups"],row["maximum_error"])
    raise ValueError("no candidate with two confirming refinements")
