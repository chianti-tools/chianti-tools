"""Bounded M12.9.7 BHW emission leaves and conservative observer remap.

Uniform64 or a deterministic 32->64 octree subset; native cells are streamed,
never ray-traced individually. Phase moments are conserved independently.
"""
import numpy as np
from .bhw_coarsen import coords, flatten

def phase_moments(chunks, domain, n=64):
    sums=np.zeros((n**3,3,6)); total=np.zeros((3,6)); count=0
    for c in chunks:
        pos=np.column_stack(c.position_cm); width=np.column_stack(c.width_cm)
        ids=domain.row_ids(pos,width,n)
        t=np.asarray(c.temperature); v=np.asarray(c.cell_volume); m=v*c.mass_density
        x=np.column_stack((v,m,m*t,m[:,None]*np.column_stack(c.velocity_cm_s)))
        if not np.isfinite(x).all() or np.any(x[:,:3]<=0) or not np.allclose(v,np.prod(width,axis=1),rtol=2e-8,atol=0):
            raise ValueError("invalid native hydro moments")
        ph=np.where(t<1e4,0,np.where(t<=1e8,1,2))
        np.add.at(sums,(ids,ph),x)
        np.add.at(total,ph,x); count+=len(t)
    if not count or not np.allclose(sums[:,:,0].sum(1),np.prod(domain.width(n)),rtol=2e-8,atol=0):
        raise ValueError("native partition volume closure")
    check_moments(sums.sum(0),total)
    return sums,total,count

def check_moments(a,b):
    # Signed momentum may cancel; compare using a physical mass-velocity scale.
    if not np.allclose(a[:,:3],b[:,:3],rtol=2e-8,atol=0):
        raise ValueError("phase volume/mass/temperature closure")
    scale=np.maximum(np.abs(b[:,3:]),b[:,1,None]*1e9)
    if np.any(np.abs(a[:,3:]-b[:,3:])>2e-8*scale):
        raise ValueError("phase momentum closure")

def restrict(a,n):
    m=n//2
    return a.reshape(m,2,m,2,m,2,*a.shape[1:]).sum(axis=(1,3,5)).reshape(m**3,*a.shape[1:])

def select_leaves(sums,domain,geometry,max_leaves=131072,n=64):
    """Prioritize mixed-phase cells, then mass contrast; stable index tie-break."""
    if n<4 or n%2 or sums.shape!=(n**3,3,6): raise ValueError("grid shape")
    if geometry=="uniform":
        return np.full(n**3,n),np.arange(n**3),sums
    if geometry!="adaptive" or not (n//2)**3<=max_leaves<=n**3:
        raise ValueError("adaptive leaf budget outside base/fine range")
    m=n//2; coarse=restrict(sums,n)
    # octant mass contrasts and phase mixture are inexpensive deterministic scores
    masses=sums[:,:,1].sum(1).reshape(m,2,m,2,m,2).transpose(0,2,4,1,3,5).reshape(m**3,8)
    score=np.ptp(masses,axis=1)/np.maximum(masses.mean(1),1e-300)+(coarse[:,:,0]>0).sum(1)-1
    central=domain.intersection(np.arange(m**3),m)
    budget=(max_leaves-m**3)//7
    if central.sum()>budget: raise ValueError("budget cannot refine source-intersecting cells")
    selected=np.argsort(-np.where(central,np.inf,score),kind="stable")[:budget]
    split=np.zeros(m**3,bool);split[selected]=True
    fine=np.flatnonzero(split[flatten(coords(np.arange(n**3),n)//2,m)])
    ids=np.flatnonzero(~split)
    q=np.r_[coarse[ids],sums[fine]]
    check_moments(q.sum(0),sums.sum(0))
    return np.r_[np.full(len(ids),m),np.full(len(fine),n)],np.r_[ids,fine],q

def observer_mapping(side,ids,n=64):
    """For each leaf return its observer-voxel rows and extensive weights."""
    side=np.asarray(side);ids=np.asarray(ids)
    if side.shape!=ids.shape or np.any(~np.isin(side,[n,n//2])): raise ValueError("unsupported leaf scale")
    fine=np.flatnonzero(side==n); coarse=np.flatnonzero(side==n//2)
    vox=[ids[fine]]; owners=[fine]; weights=[np.ones(len(fine))]
    x=2*coords(ids[coarse],n//2)
    for off in np.ndindex(2,2,2):
        vox.append(flatten(x+off,n));owners.append(coarse);weights.append(np.full(len(coarse),.125))
    voxel,owner,w=map(np.concatenate,(vox,owners,weights))
    if len(voxel)!=n**3 or len(np.unique(voxel))!=n**3:
        raise ValueError("observer partition overlap/gap")
    return voxel,owner,w

def sky_mapping(side,ids,axis,n=64):
    """Area-weighted conservative leaf to sky mapping; no duplicate LOS rows."""
    h,k=[i for i in range(3) if i!=axis]
    fine=np.flatnonzero(side==n);coarse=np.flatnonzero(side==n//2)
    x=coords(ids[fine],n); y=2*coords(ids[coarse],n//2)
    pix=[x[:,h]*n+x[:,k]]; owners=[fine]; weights=[np.ones(len(fine))]
    for a,b in np.ndindex(2,2):
        pix.append((y[:,h]+a)*n+y[:,k]+b);owners.append(coarse);weights.append(np.full(len(coarse),.25))
    return tuple(map(np.concatenate,(pix,owners,weights)))

def leaf_attenuation(kappa,center,width,left,right,axis):
    """Uniform coarse opacity; +axis observer; analytic mixed-emitter slab."""
    kappa=np.asarray(kappa,float); n=kappa.shape[0]
    if kappa.shape!=(n,n,n) or not np.isfinite(kappa).all() or np.any(kappa<0):
        raise ValueError("opacity grid")
    step=(right-left)/n
    ij=np.floor((center-left)/step).astype(int)
    if np.any(ij<0) or np.any(ij>=n): raise ValueError("emitter outside opacity grid")
    near=left+ij*step
    if np.any(center-width/2<near-1e-8*step) or np.any(center+width/2>near+step+1e-8*step):
        raise ValueError("emitter crosses shielding cell")
    kval=kappa[tuple(ij.T)]
    integ=np.flip(np.cumsum(np.flip(kappa,axis=axis),axis=axis),axis=axis)*step[axis]
    fore=integ[tuple(ij.T)]-kval*step[axis]+kval*np.maximum(near[:,axis]+step[axis]-center[:,axis]-width[:,axis]/2,0)
    depth=kval*width[:,axis]
    mix=np.divide(-np.expm1(-depth),depth,out=np.ones_like(depth),where=depth>0)
    return np.exp(-np.maximum(fore,0))*mix
