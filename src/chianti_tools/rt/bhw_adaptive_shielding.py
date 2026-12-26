"""M12.10.2: bounded independently adaptive shielding and exact aligned rays.

A dense finest-level *row locator* (at most 64^3 integers) is not a
radiation mesh. It maps dyadic subcells to the owning physical leaf.
Direct center rays split at lattice faces, with no position nudging.
Existing H/He/O population and opacity solvers are unchanged.
"""
import numpy as np
from .bhw_coarsen import coords, flatten
from .bhw_amr_workstation import restrict, check_moments
from .bhw_emission_refinement import validate_partition, observer_mapping, shielding_digest
from .amr_geometry import LeafMesh


def dyadic_mesh(dom, side, ids, base=8):
    side=np.asarray(side); ids=np.asarray(ids)
    validate_partition(side,ids)
    if np.any(side<base) or np.any(side%base): raise ValueError("shielding hierarchy")
    levels=np.array([(int(s)//base).bit_length()-1 for s in side],np.int64)
    ij=np.empty((len(ids),3),np.int64)
    for s in np.unique(side):
        ii=side==s; ij[ii]=coords(ids[ii],int(s))
    return LeafMesh(dom.left,dom.right,np.full(3,base),levels,ij,
                    provenance="independent adaptive shielding")


def row_locator(side,ids,n):
    side=np.asarray(side); ids=np.asarray(ids)
    validate_partition(side,ids)
    if n>64 or n<side.max() or n&(n-1): raise ValueError("locator bounds")
    pixel,owner,w=observer_mapping(side,ids,n)
    if len(pixel)!=n**3 or len(np.unique(pixel))!=n**3: raise ValueError("locator partition")
    out=np.empty(n**3,np.int32);out[pixel]=owner
    return out.reshape((n,)*3)


def moment_hierarchy(fine,n,base=8):
    if n<base or n>64 or n&(n-1) or fine.shape!=(n**3,3,6):
        raise ValueError("shield moments hierarchy")
    if not np.isfinite(fine).all() or np.any(fine[:,:,:3]<0): raise ValueError("hydro moments")
    grids={n:fine}
    while n>base:
        grids[n//2]=restrict(grids[n],n);n//=2
    return grids


def frontier_scores(side,ids,mesh,loc,fractions,kappa,source_weights,
                    tau_threshold=.02,front_threshold=.05,density_factor=None):
    """Local optical-depth indicator and face-neighbor ionic fraction contrast.

    Optical score is the photon-weighted one-cell absorbed fraction, with
    actual non-grey opacities. Optional peak child density predicts an
    unresolved opaque clump from the parent ionization, not a child solution.
    Ionic score is the largest packed stage fraction jump across a face.
    """
    if not 0<tau_threshold<=1 or not 0<front_threshold<=1:
        raise ValueError("refinement thresholds")
    f=np.asarray(fractions,float); k=np.asarray(kappa,float); w=np.asarray(source_weights,float)
    if k.ndim!=2 or k.shape[0]!=len(ids) or f.shape[0]!=len(ids) or w.shape!=(k.shape[1],):
        raise ValueError("refinement field shapes")
    if not (np.isfinite(f).all() and np.isfinite(k).all() and np.isfinite(w).all() and np.all(k>=0) and np.all(w>=0) and w.sum()>0 and np.all((f>=0)&(f<=1))):
        raise ValueError("refinement fields")
    factor=np.ones(len(ids)) if density_factor is None else np.asarray(density_factor,float)
    if factor.shape!=(len(ids),) or not np.isfinite(factor).all() or np.any(factor<1):raise ValueError("density factor")
    tau=k*mesh.widths_cm.max(1)[:,None]*factor[:,None]
    opaque=(-np.expm1(-tau))@(w/w.sum())
    front=np.zeros(len(ids))
    # Work on face-owner pairs only, avoiding a dense fraction cube.
    for a in range(3):
        l=np.take(loc,np.arange(loc.shape[a]-1),axis=a).ravel()
        r=np.take(loc,np.arange(1,loc.shape[a]),axis=a).ravel()
        mask=l!=r
        pairs=np.unique(np.stack((l[mask],r[mask]),axis=1),axis=0)
        if len(pairs):
            change=np.abs(f[pairs[:,0]]-f[pairs[:,1]]).max(1)
            np.maximum.at(front,pairs[:,0],change);np.maximum.at(front,pairs[:,1],change)
    return np.maximum(opaque/tau_threshold,front/front_threshold),opaque,front


def refine_stage(side,ids,grids,score,level,cap,remaining_levels=1):
    """Split only eligible leaves, allocating a share of the remaining budget.
    Stable row ID tie break. Unused budget is available at the next stage.
    """
    side=np.asarray(side);ids=np.asarray(ids);score=np.asarray(score,float)
    if score.shape!=ids.shape or not np.isfinite(score).all() or np.any(score<0):
        raise ValueError("score")
    if len(ids)>cap or remaining_levels<1 or level*2 not in grids:raise ValueError("split budget")
    available=(cap-len(ids))//7
    budget=available//remaining_levels if remaining_levels>1 else available
    eligible=np.flatnonzero((side==level)&(score>=1))
    order=np.lexsort((ids[eligible],-score[eligible]))
    chosen=eligible[order[:budget]]
    keep=np.ones(len(ids),bool);keep[chosen]=False
    xy=coords(ids[chosen],level)
    offsets=np.array(list(np.ndindex(2,2,2)))
    children=flatten((2*xy[:,None,:]+offsets).reshape(-1,3),2*level)
    ns=np.r_[side[keep],np.full(len(children),2*level,np.int32)]
    ni=np.r_[ids[keep],children]
    order=np.lexsort((ni,ns));ns,ni=ns[order],ni[order]
    q=np.empty((len(ni),3,6))
    for s in np.unique(ns):
        m=ns==s;q[m]=grids[int(s)][ni[m]]
    validate_partition(ns,ni);check_moments(q.sum(0),grids[max(grids)].sum(0))
    return ns,ni,q,dict(eligible=len(eligible),split=len(chosen),budget=budget)


def child_density_factor(side,ids,grids,level):
    f=np.ones(len(ids));active=np.flatnonzero(side==level)
    ij=coords(ids[active],level);off=np.array(list(np.ndindex(2,2,2)))
    child=flatten((2*ij[:,None,:]+off).reshape(-1,3),2*level)
    q=grids[2*level][child].sum(1).reshape(len(active),8,6)
    p=grids[level][ids[active]].sum(1)
    f[active]=np.maximum(1,(q[:,:,1]/q[:,:,0]).max(1)/(p[:,1]/p[:,0]))
    return f


def ray_columns(locator,left,right,origin,targets,density,*,batch=256):
    """Exact aligned lattice ray segments, integrated to target positions.

    All points are within/on a closed domain; parallel rays on interior faces
    use the high-side owner. Global upper-face tangencies are rejected.
    Returns columns and maximum relative segment-length closure error.
    Vectorized plane crossings at t in [0,1]; zero-length coincident crossings
    discarded. Repeated ownership is permitted only for subdivision of a
    physical leaf, not overlap; every positive interval contributes once.
    """
    loc=np.asarray(locator);n=loc.shape[0];lo=np.asarray(left,float);hi=np.asarray(right,float)
    o=np.asarray(origin,float);points=np.asarray(targets,float);d=np.asarray(density,float)
    if loc.shape!=(n,)*3 or loc.dtype.kind not in "iu" or d.ndim!=2 or loc.min()<0 or loc.max()>=len(d):
        raise ValueError("ray locator/density")
    if points.ndim!=2 or points.shape[1]!=3 or lo.shape!=(3,) or hi.shape!=(3,) or o.shape!=(3,) or batch<1:
        raise ValueError("ray geometry")
    if not all(np.isfinite(x).all() for x in (lo,hi,o,points,d)) or np.any(d<0) or np.any(hi<=lo) or np.any(o<lo) or np.any(o>hi) or np.any(points<lo) or np.any(points>hi):
        raise ValueError("invalid ray domain")
    # Normalize coordinates, but distances remain physical cm.
    o0=(o-lo)/(hi-lo);p0=(points-lo)/(hi-lo);planes=np.arange(1,n)/n
    output=np.empty((len(points),d.shape[1]));err=0.
    for start in range(0,len(points),batch):
        end=min(start+batch,len(points));v=p0[start:end]-o0
        length=np.linalg.norm(points[start:end]-o,axis=1)
        if np.any(length<=0) or np.any((v==0)&(o0==1)):raise ValueError("degenerate/exterior-face ray")
        with np.errstate(divide="ignore",invalid="ignore"):
            x=(planes[None,None,:]-o0[None,:,None])/v[:,:,None]
        x=np.where((x>0)&(x<1),x,1.)
        t=np.sort(np.c_[np.zeros(len(v)),x.reshape(len(v),-1),np.ones(len(v))],axis=1)
        dt=np.diff(t,axis=1);mid=t[:,:-1]+dt/2
        pos=o0[None,None,:]+v[:,None,:]*mid[:,:,None]
        ij=np.minimum(n-1,np.maximum(0,np.floor(pos*n).astype(int)))
        owner=loc[ij[:,:,0],ij[:,:,1],ij[:,:,2]]
        ds=dt*length[:,None]
        err=max(err,float(np.max(np.abs(ds.sum(1)/length-1),initial=0)))
        output[start:end]=np.einsum("ij,ijk->ik",ds,d[owner])
    if err>2e-12 or not np.isfinite(output).all(): raise ValueError("ray column closure")
    return output,err


def ion_density(state):
    return state.hydrogen_density_cm3[:,None]*state.fractions*np.repeat(state.abundance_per_H,np.diff(state.layout.offsets))


def ray_tau(locator,mesh,origin,targets,state,opacity,*,batch=256):
    if len(state.fractions)!=mesh.nleaf:raise ValueError("unaligned state")
    column,err=ray_columns(locator,mesh.domain_left_cm,mesh.domain_right_cm,origin,targets,ion_density(state),batch=batch)
    tau=column@opacity.sigma_cm2
    if not np.isfinite(tau).all() or np.any(tau<0):raise ValueError("invalid optical depth")
    return tau,err


def observer_attenuation(k,center,width,left,right,axis,pixel,owner,observer_side=64):
    """Exact +axis absorption averaged through each emitter/sky intersection.

    Shielding cells subdivided to aligned locator grid. Pixel coordinates fix
    transverse columns independently; coarse emission leaves may cross many
    shielding cells. Integrate exp(-tau_fore) over each longitudinal overlap.
    """
    k=np.asarray(k,float);n=k.shape[0];c=np.asarray(center);w=np.asarray(width)
    if k.shape!=(n,)*3 or not np.isfinite(k).all() or np.any(k<0) or observer_side<n or observer_side%n:
        raise ValueError("observer shielding grid")
    h,j=[i for i in range(3) if i!=axis]
    step=(right-left)/n
    # Sky pixels aligned at greater or equal resolution; position within
    # the sky pixel irrelevant because shielding transverse opacity constant.
    py,px=np.unravel_index(pixel,(observer_side,observer_side))
    u=py//(observer_side//n);v=px//(observer_side//n)
    g=np.moveaxis(k,axis,0);fore=np.flip(np.cumsum(np.flip(g,axis=0),axis=0),axis=0)*step[axis]-g*step[axis]
    a=(c[owner,axis]-w[owner,axis]/2-left[axis])/step[axis]
    b=(c[owner,axis]+w[owner,axis]/2-left[axis])/step[axis]
    a=np.clip(a,0,n);b=np.clip(b,0,n)
    # Emitter spans at most n shielding cells. Process by actual overlapping
    # offsets rather than allocate all sky rows x n.
    first=np.minimum(n-1,np.floor(a+1e-12).astype(int))
    last=np.minimum(n-1,np.ceil(b-1e-12).astype(int)-1)
    accum=np.zeros(len(owner));length=np.zeros(len(owner))
    for shift in range(int(np.max(last-first,initial=0))+1):
        take=np.flatnonzero(first+shift<=last);i=first[take]+shift
        lo=np.maximum(a[take],i);hi=np.minimum(b[take],i+1);d=np.maximum(hi-lo,0)*step[axis]
        val=g[i,u[take],v[take]];depth=val*d
        mix=np.divide(-np.expm1(-depth),depth,out=np.ones_like(depth),where=depth>0)
        attenuation=np.exp(-np.maximum(fore[i,u[take],v[take]]+val*(i+1-hi)*step[axis],0))*mix
        accum[take]+=d*attenuation;length[take]+=d
    if not np.allclose(length,w[owner,axis],rtol=2e-10,atol=0):raise ValueError("observer path length closure")
    return accum/length


def probe_positions(left,right,n=16):
    ij=coords(np.arange(n**3),n)
    return left+(ij+.5)*(right-left)/n


def angular_targets(left,right,origin,count=48):
    """Deterministic equal-weight Fibonacci directions and exact box exits."""
    i=np.arange(count);z=1-2*(i+.5)/count;phi=np.pi*(3-np.sqrt(5))*i
    d=np.column_stack((np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z))
    with np.errstate(divide="ignore"):
        t=np.min(np.where(d>0,(right-origin)/d,np.where(d<0,(left-origin)/d,np.inf)),axis=1)
    return np.clip(origin+d*t[:,None],left,right)
