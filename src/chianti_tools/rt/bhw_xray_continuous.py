"""Sample-qualified continuous fixed-ion coefficients; no population changes.

Interpolation is log-linear in temperature and coefficient, component-specific,
and restricted to accepted subintervals. This is an empirical sampled error
gate, not a rigorous global bound or an external atomic-physics validation.
"""
import numpy as np
from .bhw_xray_lines import NE_MAX, DENSITY_TOL, temperature_bounds

TOL = 0.005
MAX_DEPTH = 5
PROBES = (0.25, 0.5, 0.75)

def relative(a,b):
    scale=np.maximum(np.abs(a),np.abs(b))
    with np.errstate(divide="ignore",invalid="ignore"):
        return np.where(scale==0,0.,np.abs(a-b)/scale)

def values(point,n):
    if point['status'] != 'computed_finite_bound_model':
        return np.full(n,np.nan),np.zeros(n,bool)
    a=np.asarray(point['coefficient_erg_cm3_s'],float)
    m=np.asarray(point['density_enabled'],bool)
    if a.shape!=(n,) or m.shape!=(n,) or not np.isfinite(a).all() or np.any(a<0):
        raise ValueError('invalid coefficient point')
    return a,m&(a>0)

def log_interp(a,b,f):
    with np.errstate(divide='ignore',invalid='ignore',under='ignore'):
        return np.exp((1-f)*np.log(a)+f*np.log(b))

def refine(nodes,midpoints,evaluate,n,max_depth=MAX_DEPTH,tol=TOL):
    """Reuse frozen direct nodes and midpoint diagnostics; add only new samples."""
    if len(nodes)<2 or len(midpoints)!=len(nodes)-1 or not 0<=max_depth<=MAX_DEPTH or not 0<tol<=TOL:
        raise ValueError('bad grid or policy')
    cache={float(p['T_K']):p for p in nodes+midpoints}
    frozen=len(cache)
    leaves=[]
    def get(t):
        if t not in cache:
            p=evaluate(t)
            if p['T_K']!=t:raise ValueError('direct point temperature drift')
            cache[t]=p
        return cache[t]
    def split(lo,hi,depth,mid=None):
        a,ma=values(get(lo),n);b,mb=values(get(hi),n)
        if not np.any(ma&mb):
            leaves.append(dict(lo_K=lo,hi_K=hi,enabled=[False]*n,max_sample_relative=[None]*n,probe_K=[],depth=depth))
            return
        ts=[float(np.exp(np.log(lo)+f*(np.log(hi)-np.log(lo)))) for f in PROBES]
        if mid is not None:ts[1]=mid
        ms=ma&mb; errors=np.zeros(n)
        for t in ts:
            v,m=values(get(t),n);ms &= m
            f=np.log(t/lo)/np.log(hi/lo)
            e=relative(log_interp(a,b,f),v)
            errors=np.maximum(errors,np.where(np.isfinite(e),e,np.inf))
        enabled=ms&(errors<=tol)
        # Refine only components with supported samples and excess curvature.
        # Masked endpoints/probes remain missing unless a sibling independently qualifies.
        if depth<max_depth and np.any(ms&~enabled):
            split(lo,ts[1],depth+1,ts[0]);split(ts[1],hi,depth+1,ts[2]);return
        leaves.append(dict(lo_K=lo,hi_K=hi,enabled=enabled.tolist(),
                           max_sample_relative=[float(e) if m and np.isfinite(e) else None for e,m in zip(errors,ms)],
                           probe_K=ts,depth=depth))
    for a,b,c in zip(nodes[:-1],nodes[1:],midpoints):
        lo,hi,mid=map(float,(a['T_K'],b['T_K'],c['T_K']))
        if not lo<mid<hi:raise ValueError('unordered frozen nodes')
        split(lo,hi,0,mid)
    return dict(points=[cache[t] for t in sorted(cache)],intervals=leaves,
                new_direct_points=len(cache)-frozen,relative_tolerance=tol,max_depth=max_depth)

def evaluate(table,label,temperature_K,electron_density_cm3):
    """Return coefficients and status: 0 unavailable, 1 direct node, 2 interpolation.

    Candidate arrays are for diagnostic use pending workstation acceptance.
    """
    t,ne=np.broadcast_arrays(np.asarray(temperature_K,float),np.asarray(electron_density_cm3,float))
    if not np.all(np.isfinite(t)&(t>0)&np.isfinite(ne)&(ne>=0)):
        raise ValueError('invalid state')
    n=len(table['components']);out=np.full(t.shape+(n,),np.nan);status=np.zeros(out.shape,np.uint8)
    bounds=temperature_bounds(label)
    if bounds is None:return out,status
    ps={p['T_K']:p for p in table['points']}
    eligible=(t>=bounds[0])&(t<=bounds[1])&(ne<=NE_MAX)
    # Direct points include frozen, new probes and refinement nodes.
    for k,p in ps.items():
        m=eligible&(t==k);v,ok=values(p,n)
        out[m]=np.where(ok,v,np.nan);status[m]=ok.astype(np.uint8)
    for interval in table['intervals']:
        lo,hi=interval['lo_K'],interval['hi_K'];ok=np.asarray(interval['enabled'],bool)
        if not ok.any():continue
        a,ma=values(ps[lo],n);b,mb=values(ps[hi],n)
        if np.any(ok&~(ma&mb)):raise ValueError('invalid enabled endpoints')
        m=eligible&(t>lo)&(t<hi)
        f=np.log(t[m]/lo)/np.log(hi/lo)
        pred=log_interp(a,b,f[:,None])
        take=(status[m]==0)&ok&np.isfinite(pred)&(pred>0)
        out[m]=np.where(take,pred,out[m]);status[m]=np.where(take,2,status[m])
    return out,status
