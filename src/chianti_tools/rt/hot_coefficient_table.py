"""Read-only, component-resolved D5c coefficient cache for D5e5c.

The numeric support is inherited, not extended.  This is a finite classical
electron-impact plus spontaneous cascade power coefficient only; it does not
contain RR, DR, or relativistic excitation. Diagnostic references must never
be inserted into these tables. No extrapolation or missing-to-zero conversion.
"""
import numpy as np
from .bhw_xray_lines import temperature_bounds, NE_MAX
from .bhw_xray_continuous import values, TOL

UNITS = 'erg cm3 s-1 per n_e*n_Zq, 4pi'

def compile_ion(ion):
    """Pack frozen samples and enabled component-specific intervals."""
    label=ion['label']; bounds=temperature_bounds(label)
    components=ion['components']; n=len(components)
    if not n or len({c['label'] for c in components})!=n:
        raise ValueError('duplicate or missing components')
    points=ion['points']; ts=np.asarray([p['T_K'] for p in points],float)
    if (not np.all(np.isfinite(ts)) or np.any(ts<=0) or np.any(np.diff(ts)<=0)
        or (len(ts) and (bounds is None or ts[0]<bounds[0] or ts[-1]>bounds[1]))):
        raise ValueError('invalid frozen nodes')
    pos={t:i for i,t in enumerate(ts)}
    a=[]; mask=[]
    for p in points:
        v,m=values(p,n)
        a.append([float(x) if k else None for x,k in zip(v,m)])
        mask.append(m.tolist())
    intervals=[]; last=None
    for row in ion['intervals']:
        lo,hi=row['lo_K'],row['hi_K']
        enabled=row['enabled']; errors=row['max_sample_relative']
        if (lo not in pos or hi not in pos or hi<=lo or (last is not None and lo<last)
            or len(enabled)!=n or len(errors)!=n or any(type(k) is not bool for k in enabled)):
            raise ValueError('invalid interval')
        for j,k in enumerate(enabled):
            if k and (not mask[pos[lo]][j] or not mask[pos[hi]][j] or errors[j] is None
                      or not np.isfinite(errors[j]) or not 0<=errors[j]<=TOL):
                raise ValueError('unqualified interval')
        intervals.append(dict(lo_index=pos[lo],hi_index=pos[hi],enabled=enabled))
        last=hi
    return dict(label=label,components=components,temperature_K=ts.tolist(),
                coefficient=a,intervals=intervals,source_status=ion['status'])

def evaluate(table, temperature_K, electron_density_cm3):
    """Return finite coefficients with 0 unavailable, 1 node, 2 interval.

    Vectorized lookup. Exact missing samples override interval interpolation.
    Call on tables produced from the digest-verified qualifier, not arbitrary
    untrusted coefficient input. Output shape is broadcast shape + component.
    """
    temp,ne=np.broadcast_arrays(np.asarray(temperature_K,float),np.asarray(electron_density_cm3,float))
    if not np.all(np.isfinite(temp)&(temp>0)&np.isfinite(ne)&(ne>=0)):
        raise ValueError('invalid state')
    n=len(table['components']); shape=temp.shape+(n,)
    y=np.full((temp.size,n),np.nan); s=np.zeros(y.shape,np.uint8)
    t=temp.ravel(); den=ne.ravel()
    ts=np.asarray(table['temperature_K'],float); bounds=temperature_bounds(table['label'])
    if len(ts)==0 or bounds is None:return y.reshape(shape),s.reshape(shape)
    a=np.asarray(table['coefficient'],float)
    eligible=(t>=bounds[0])&(t<=bounds[1])&(den<=NE_MAX)
    idx=np.searchsorted(ts,t); safe=np.minimum(idx,len(ts)-1)
    exact=(idx<len(ts))&(ts[safe]==t)
    take=np.flatnonzero(eligible&exact)
    y[take]=a[idx[take]];s[take]=np.isfinite(y[take]).astype(np.uint8)
    iv=table['intervals']
    if iv:
        lo=np.asarray([p['lo_index'] for p in iv]);hi=np.asarray([p['hi_index'] for p in iv])
        enabled=np.asarray([p['enabled'] for p in iv],bool)
        k=np.searchsorted(ts[lo],t,side='right')-1
        z=np.clip(k,0,len(iv)-1)
        take=np.flatnonzero(eligible&~exact&(k>=0)&(t>ts[lo[z]])&(t<ts[hi[z]]))
        zz=z[take]; l=lo[zz];h=hi[zz]
        f=np.log(t[take]/ts[l])/np.log(ts[h]/ts[l])
        with np.errstate(invalid='ignore',divide='ignore',under='ignore'):
            p=np.exp((1-f[:,None])*np.log(a[l])+f[:,None]*np.log(a[h]))
        ok=enabled[zz]&np.isfinite(p)&(p>0)
        y[take]=np.where(ok,p,np.nan);s[take]=np.where(ok,2,0)
    return y.reshape(shape),s.reshape(shape)
