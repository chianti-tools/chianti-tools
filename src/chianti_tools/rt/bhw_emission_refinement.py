"""M12.10.1: phase-conservative dyadic emission refinement, fixed observer/shield.
No new atomic or radiation solver. Dense finest moments are bounded (128^3
* 3 * 6 float64 = 288 MiB); native cells must be contained, never split.
"""
import hashlib
import numpy as np
from .bhw_coarsen import coords, flatten
from .bhw_amr_workstation import restrict, check_moments

def _dyadic(n):
    return isinstance(n,(int,np.integer)) and n>0 and n&(n-1)==0

def _hierarchy(n,base):
    if not _dyadic(n) or not _dyadic(base) or base>n:
        raise ValueError("positive dyadic grid hierarchy required")
    return [base*2**i for i in range((n//base).bit_length())]

def stream_moments(chunks,domain,finest,shield_reference=64):
    """Accumulate the historical shielding-reference moments independently,
    in the same native order as M12.9.7, regardless of emission refinement.
    """
    _hierarchy(finest,min(finest,shield_reference))
    _hierarchy(shield_reference,min(finest,shield_reference))
    n=max(finest,shield_reference)
    if n>128:raise ValueError("dense moment limit 128")
    grids={g:np.zeros((g**3,3,6)) for g in {n,shield_reference}}
    total=np.zeros((3,6));count=0
    for c in chunks:
        pos=np.column_stack(c.position_cm);width=np.column_stack(c.width_cm)
        t=np.asarray(c.temperature);v=np.asarray(c.cell_volume);m=v*c.mass_density
        x=np.column_stack((v,m,m*t,m[:,None]*np.column_stack(c.velocity_cm_s)))
        if not np.isfinite(x).all() or np.any(x[:,:3]<=0) or not np.allclose(v,np.prod(width,axis=1),rtol=2e-8,atol=0):
            raise ValueError("invalid native hydro moments")
        ph=np.where(t<1e4,0,np.where(t<=1e8,1,2))
        for g,a in grids.items():
            ids=domain.row_ids(pos,width,g);np.add.at(a,(ids,ph),x)
        np.add.at(total,ph,x);count+=len(t)
    if not count:raise ValueError("empty native partition")
    for g,a in grids.items():
        if not np.allclose(a[:,:,0].sum(1),np.prod(domain.width(g)),rtol=2e-8,atol=0):
            raise ValueError("native partition volume closure")
        check_moments(a.sum(0),total)
    a=grids[n]
    while n>finest:a=restrict(a,n);n//=2
    return a,grids[shield_reference],total,count

def _octants(a,n):
    m=n//2
    return a.reshape(m,2,m,2,m,2,*a.shape[1:]).transpose(0,2,4,1,3,5,*range(6,a.ndim+5)).reshape(m**3,8,*a.shape[1:])

def _log_spread(x,mask):
    x=np.where(mask,x,1.)
    logs=np.log(np.maximum(x,1e-300))
    hi=np.max(np.where(mask,logs,-np.inf),axis=1)
    lo=np.min(np.where(mask,logs,np.inf),axis=1)
    # empty phase: no gradient; mask changes handled by phase fractions
    return np.subtract(hi,lo,out=np.zeros_like(hi),where=np.isfinite(hi)&np.isfinite(lo))

def scores(fine,n,weights,emissivity=None,parent_ids=None):
    """Dimensionless child contrasts, phase-resolved density/T and fractions.
    Emissivity is an optional independent *actual* reference-map gradient
    on the parent grid, not a proxy derived from the new solution.
    """
    if fine.shape!=(n**3,3,6) or n<2:raise ValueError("fine moments shape")
    w=np.asarray(weights,float)
    if w.shape!=(4,) or np.any(~np.isfinite(w)) or np.any(w<0) or not np.any(w):raise ValueError("invalid score weights")
    if parent_ids is None:octs=_octants(fine,n)
    else:
        parent_ids=np.asarray(parent_ids)
        if np.any(parent_ids<0) or np.any(parent_ids>=(n//2)**3):raise ValueError("parent ids")
        ij=coords(parent_ids,n//2)
        off=np.asarray(list(np.ndindex(2,2,2)))
        child=flatten((2*ij[:,None,:]+off).reshape(-1,3),n)
        octs=fine[child].reshape(len(parent_ids),8,3,6)
        if emissivity is not None:emissivity=np.asarray(emissivity)[parent_ids]
    v,m,mt=(octs[:,:,:,i] for i in range(3))
    present=v>0
    rho=np.divide(m,v,out=np.ones_like(m),where=present)
    temp=np.divide(mt,m,out=np.ones_like(m),where=present)
    density=_log_spread(rho,present).max(1)
    temperature=_log_spread(temp,present).max(1)
    f=v/v.sum(2,keepdims=True)
    phase=np.ptp(f,axis=1).sum(1)
    if emissivity is None:
        if w[3]:raise ValueError("nonzero emissivity weight requires reference gradients")
        emissivity=np.zeros(len(density))
    e=np.asarray(emissivity,float)
    if e.shape!=density.shape or np.any(~np.isfinite(e)) or np.any(e<0):raise ValueError("invalid emissivity gradients")
    return w[0]*density+w[1]*temperature+w[2]*phase+w[3]*e

def emissivity_gradients(power,reference_side,scales):
    """Actual reference voxel power (equal-volume grid), maximum normalized
    neighbor contrast over supplied lines. Zero/zero -> zero; no log floor.
    Parent levels aggregate by max, finer parent levels inherit parent score.
    """
    if not _dyadic(reference_side):raise ValueError("reference side")
    p=np.asarray(power,float)
    if p.ndim!=2 or p.shape[1]!=reference_side**3 or not len(p) or np.any(~np.isfinite(p)) or np.any(p<0):raise ValueError("reference emissivity")
    n=reference_side;a=p.reshape(-1,n,n,n);g=np.zeros((n,n,n))
    for axis in range(3):
        i=[slice(None)]*4;j=i.copy();i[axis+1]=slice(1,None);j[axis+1]=slice(None,-1)
        x,y=a[tuple(i)],a[tuple(j)]
        den=np.maximum(x,y);d=np.divide(np.abs(x-y),den,out=np.zeros_like(x),where=den>0).max(0)
        g[tuple(i[1:])]=np.maximum(g[tuple(i[1:])],d)
        g[tuple(j[1:])]=np.maximum(g[tuple(j[1:])],d)
    result={}
    for s in scales:
        _hierarchy(max(s,n),min(s,n))
        b=g
        if s<n:
            r=n//s;b=b.reshape(s,r,s,r,s,r).max(axis=(1,3,5))
        elif s>n:
            r=s//n;b=b.repeat(r,0).repeat(r,1).repeat(r,2)
        result[s]=b.ravel()
    return result

def _pick(ids,score,mandatory,num):
    if len(mandatory)!=len(ids) or num<int(mandatory.sum()) or num>len(ids):raise ValueError("insufficient refinement budget")
    # sorted ids and stable ties ensure deterministic order
    order=np.lexsort((ids,-score,-mandatory.astype(int)))
    return np.sort(ids[order[:num]])

def select_multilevel(sums,domain,geometry,finest,base=32,max_leaves=None,weights=(1,1,1,0),gradients=None,source_mask_side=32):
    levels=_hierarchy(finest,base if geometry=="adaptive" else finest)
    if sums.shape!=(finest**3,3,6):raise ValueError("grid shape")
    if not _dyadic(source_mask_side) or source_mask_side>finest:raise ValueError("source mask scale exceeds finest")
    if geometry=="uniform":
        return np.full(finest**3,finest,dtype=np.int32),np.arange(finest**3),sums
    if geometry!="adaptive":raise ValueError("geometry")
    limit=finest**3 if max_leaves is None else max_leaves
    if not base**3<=limit<=finest**3:raise ValueError("leaf budget outside grid")
    grids={finest:sums}
    for n in reversed(levels[1:]):grids[n//2]=restrict(grids[n],n)
    active=np.arange(base**3);left=(limit-base**3)//7
    out_s=[];out_i=[];out_q=[]
    for idx,n in enumerate(levels[:-1]):
        remaining=len(levels)-idx-1
        score=scores(grids[2*n],2*n,weights,None if gradients is None else gradients[n],parent_ids=active)
        mandatory=domain.intersection(active,n)&(n<source_mask_side)
        # Reserve enough split slots for deeper levels but enough parents to
        # admit all remaining slots. Equal split-budget share by default.
        capacity=sum(8**k for k in range(remaining))
        count=min(len(active),max((left+capacity-1)//capacity,left//remaining,int(mandatory.sum())))
        count=min(count,left)
        picked=_pick(active,score,mandatory,count)
        kept=active[~np.isin(active,picked,assume_unique=True)]
        out_s.append(np.full(len(kept),n,dtype=np.int32));out_i.append(kept);out_q.append(grids[n][kept])
        ij=coords(picked,n)
        off=np.asarray(list(np.ndindex(2,2,2)))
        active=np.sort(flatten((ij[:,None,:]*2+off).reshape(-1,3),2*n))
        left-=count
    out_s.append(np.full(len(active),finest,dtype=np.int32));out_i.append(active);out_q.append(grids[finest][active])
    side,ids,q=map(np.concatenate,(out_s,out_i,out_q))
    if len(ids)>limit:raise ValueError("leaf cap violated")
    validate_partition(side,ids);check_moments(q.sum(0),sums.sum(0))
    return side,ids,q

def validate_partition(side,ids):
    """Unique leaves, no ancestor overlap and exact integer volume coverage."""
    side=np.asarray(side);ids=np.asarray(ids)
    if side.ndim!=1 or side.shape!=ids.shape or not len(side) or not np.issubdtype(ids.dtype,np.integer) or not np.issubdtype(side.dtype,np.integer):raise ValueError("leaf keys")
    levels=np.unique(side);top=int(levels[-1]);parts={}
    for s in levels:
        s=int(s);_hierarchy(top,s)
        a=ids[side==s]
        if np.any(a<0) or np.any(a>=s**3) or len(np.unique(a))!=len(a):raise ValueError("duplicate or invalid leaf")
        for q,b in parts.items():
            if np.isin(flatten(coords(a,s)//(s//q),q),b).any():raise ValueError("overlapping leaves")
        parts[s]=a
    if sum(len(a)*(top//s)**3 for s,a in parts.items())!=top**3:raise ValueError("leaf partition gap")

def source_mask(side,ids,domain,mask_side):
    """Exclude exactly the union of reference source-intersecting cells.
    Coarser cells intersecting that union must be refined first."""
    out=np.zeros(len(side),bool)
    for n in np.unique(side):
        n=int(n);use=np.flatnonzero(side==n);a=ids[use]
        if n<mask_side:
            if domain.intersection(a,n).any():raise ValueError("source-intersecting coarse leaves must be refined to mask side")
        else:
            _hierarchy(n,mask_side)
            out[use]=domain.intersection(flatten(coords(a,n)//(n//mask_side),mask_side),mask_side)
    return out

def _mapping(side,ids,n,axis):
    if not _dyadic(n):raise ValueError("dyadic observer required")
    dim=3 if axis is None else 2
    if axis is not None and axis not in (0,1,2):raise ValueError("axis")
    axes=list(range(3)) if axis is None else [i for i in range(3) if i!=axis]
    pix=[];owners=[];weights=[]
    for s in np.unique(side):
        s=int(s);_hierarchy(max(s,n),min(s,n))
        own=np.flatnonzero(side==s);x=coords(ids[own],s)[:,axes]
        r=max(n//s,1)
        if s>n:x=x//(s//n)
        else:x=x*r
        offsets=np.asarray(list(np.ndindex(*(r,)*dim)))
        y=(x[:,None,:]+offsets).reshape(-1,dim)
        k=np.ravel_multi_index(y.T,(n,)*dim)
        pix.append(k);owners.append(np.repeat(own,len(offsets)));weights.append(np.full(len(k),1/r**dim))
    return tuple(map(np.concatenate,(pix,owners,weights)))

def observer_mapping(side,ids,n=64):
    return _mapping(side,ids,n,None)
def sky_mapping(side,ids,axis,n=64):
    return _mapping(side,ids,n,axis)

def shielding_digest(*arrays):
    h=hashlib.sha256()
    for a in arrays:
        a=np.ascontiguousarray(a,dtype="<f8");h.update(str(a.shape).encode()+b"\0");h.update(a.tobytes())
    return h.hexdigest()

def gather_line(comm,local_power,local_known,nleaves,owner):
    """Gather one line from cyclic MPI owners directly to its renderer."""
    x,y=np.asarray(local_power),np.asarray(local_known)
    expected=len(range(comm.rank,nleaves,comm.size))
    if x.shape!=(expected,3) or y.shape!=x.shape or not 0<=owner<comm.size:
        raise ValueError("line gather ownership")
    chunks=comm.gather((np.ascontiguousarray(x),np.ascontiguousarray(y)),root=owner)
    if comm.rank!=owner:return None
    power=np.empty((nleaves,3));known=np.empty((nleaves,3),bool)
    for r,(a,b) in enumerate(chunks):
        power[r::comm.size]=a;known[r::comm.size]=b
    return power,known
