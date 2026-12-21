"""Exact grid-aligned intrinsic volume selections and projected windows.

No fractional-cell interpolation, population solving, inclination, or inferred
line support. All bounds are half-open edge indices; array axes are Cartesian.
"""
import numpy as np
from .bhw_prepare import require
from .bhw_ppv import moments, channel_moments

def geometry(edges):
    e=np.asarray(edges,float)
    require(e.ndim==2 and e.shape[0]==3 and e.shape[1]>=2 and np.isfinite(e).all()
            and np.all(np.diff(e,axis=1)>0),'Cartesian edges')
    return e

def bounds(box,n,d=3):
    b=np.asarray(box)
    require(b.shape==(d,2) and b.dtype.kind in 'iu' and np.all(b[:,0]>=0)
            and np.all(b[:,1]<=n) and np.all(b[:,1]>b[:,0]),'nonempty grid-aligned bounds')
    return tuple(slice(int(lo),int(hi)) for lo,hi in b)

def physical_bounds(edges,limits_cm):
    """Convert exact stored physical edges to indices; reject partial cells."""
    e=geometry(edges);q=np.asarray(limits_cm,float)
    require(q.shape==(3,2) and np.isfinite(q).all(),'physical bounds')
    out=[]
    for a in range(3):
        row=[]
        for x in q[a]:
            j=np.where(e[a]==x)[0]
            require(len(j)==1,'bound not an exact stored edge')
            row.append(int(j[0]))
        out.append(row)
    bounds(out,e.shape[1]-1)
    return np.asarray(out)

def prism(window,n,axis):
    require(axis in (0,1,2),'LOS axis');bounds(window,n,2)
    b=np.tile([0,n],(3,1));b[[k for k in range(3) if k!=axis]]=window
    return b

def intersect(box,window,n,axis):
    bounds(box,n);p=prism(window,n,axis)
    b=np.stack([np.maximum(np.asarray(box)[:,0],p[:,0]),np.minimum(np.asarray(box)[:,1],p[:,1])],axis=1)
    bounds(b,n)
    return b

def select_project(values,edges,box,axis):
    """Select additive values with leading xyz axes, then sum LOS; retain trailing attributes."""
    e=geometry(edges);n=e.shape[1]-1;s=bounds(box,n)
    v=np.asarray(values,float)
    require(v.shape[:3]==(n,n,n) and np.isfinite(v).all() and np.all(v>=0) and axis in (0,1,2),'additive field')
    a,b=[i for i in range(3) if i!=axis]
    selected=v[s]
    widths=[np.diff(e[k])[s[k]] for k in range(3)]
    area=widths[a][:,None]*widths[b][None,:]
    geom=area*widths[axis].sum()
    return dict(projected=selected.sum(axis=axis),total=selected.sum(axis=(0,1,2)),pixel_area_cm2=area,
                geometric_volume_cm3=geom,sky_edges_cm=(e[a][box[a][0]:box[a][1]+1],e[b][box[b][0]:box[b][1]+1]))

def window_moments(z,window):
    """Crop full-depth K5 sufficient statistics, not a 3D-restricted spectrum."""
    raw=np.asarray(z['raw_moments'],float)
    require(raw.ndim==4 and raw.shape[:2]==(3,4) and raw.shape[2]==raw.shape[3],'moment shape')
    s=bounds(window,raw.shape[-1],2)
    r=raw[(slice(None),slice(None))+s]
    sums=r.sum(axis=(2,3))
    out=dict(raw=sums,analytic_moments=np.stack([moments(x) for x in sums]),
             raw_map=r,analytic_map=np.stack([moments(x) for x in r]))
    for k in ('known_volume_cm3','kinematic_known_volume_cm3','phase_volume_cm3','kinematic_unprofiled_power_erg_s','frozen_line_power_erg_s','geometric_volume_cm3','pixel_area_cm2'):
        ar=np.asarray(z[k]);out[k]=ar[(...,)+s].sum(axis=(-2,-1))
    out['window_power_erg_s']=z['window_power_erg_s'][(...,)+s].sum(axis=(-2,-1))
    out['window_tails_erg_s']=z['window_tails_erg_s'][(slice(None),slice(None))+s+(slice(None),)].sum(axis=(2,3))
    return out

def window_cube(cube,edges,window):
    """Sum the exact rectangular set of whole pixels; no velocity rebin."""
    c=np.asarray(cube,float);e=np.asarray(edges,float)
    require(c.ndim==3 and c.shape[0]==c.shape[1] and e.shape==(c.shape[-1]+1,)
            and np.isfinite(c).all() and np.all(c>=0) and np.isfinite(e).all() and np.all(np.diff(e)>0),'PPV window inputs')
    s=bounds(window,c.shape[0],2)
    spectrum=c[s].sum(axis=(0,1))
    return spectrum,channel_moments(spectrum,e)
