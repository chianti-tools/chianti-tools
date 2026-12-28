"""M12.12.6 bounded direct axial observer batch integration.

Existing mesh/source objects remain caller-owned. Native mechanism-resolved
ordered marches share opacity across source channels. No foreground, diffuse
re-injection, population update or arbitrary-angle quadrature in this path.
"""
import operator
import numpy as np
from .amr_geometry import LeafIndex,projected_volume
from .amr_rays import Ray
from .amr_fused import NativeLeafIndex,_lib,_bind,_threads,N,D,I,U,T,_check
from .observer_transfer import ObserverSources,ObserverExtinction,FOURPI,RTOL,_edges
from .observer_spectrum import SpectralSources,SpectralExtinction


def _integer(x):
    if isinstance(x,(bool,np.bool_)) or operator.index(x)<1:raise ValueError("positive stream control")
    return operator.index(x)


def stream_observer_map(index,sources,extinction,h_edges,v_edges,*,axis=2,sign=1,
                        incident=None,library=None,threads=1,ray_batch=128,
                        max_bytes=128*1024**2,max_subrays=1000000,retain_maps=True):
    """Exact axial footprint integration with a bounded native ray workspace.

    Spectral sources share per-energy-group opacity without tiling it over
    line components. Generic sources use one component of arbitrary channels.
    Outputs have axes [v,h,2,ncomponent,ngroup] (2 = boundary/local); removal
    adds a mechanism axis before component. With retain_maps=False returns
    field-only ledgers, no spatial cube. All powers are directional (per sr).
    Budget estimates owned native index/buffers and output, not RSS or
    caller input. Unknown coefficients suppress known flux through that
    segment as in observer_ray; strict removal is NaN where incomplete.
    """
    if not isinstance(index,LeafIndex) or axis not in (0,1,2) or sign not in (-1,1):
        raise ValueError("stream axial geometry")
    m=index.mesh;h,v=_edges(h_edges),_edges(v_edges);shape=(len(v)-1,len(h)-1)
    sky=[k for k in range(3) if k!=axis];a,b=sky
    if isinstance(sources,SpectralSources):
        s=sources;require=isinstance(extinction,SpectralExtinction) and np.array_equal(s.groups.edges_eV,extinction.groups.edges_eV) and np.array_equal(s.direction,extinction.direction) and np.array_equal(s.direction,np.eye(3)[axis]*sign)
        if not require:raise ValueError("stream spectral grid/direction identity")
        x=extinction.extinction;src=s.sources;nc=len(s.components);ng=len(s.groups.edges_eV)-1
        components=s.components
        iv=np.zeros((nc,ng))
        if incident is not None:
            if np.asarray(incident).shape!=(ng,):raise ValueError("incident shape")
            iv[-1]=incident
    else:
        if not isinstance(sources,ObserverSources) or not isinstance(extinction,ObserverExtinction):raise TypeError("stream source/extinction")
        src=sources;x=extinction;nc=1;ng=len(src.names);components=("channels",)
        if incident is not None and np.asarray(incident).shape!=(ng,):raise ValueError("incident shape")
        iv=np.zeros((nc,ng)) if incident is None else np.asarray(incident,float)[None,:]
    if src.mesh is not m or iv.shape!=(nc,ng) or not np.isfinite(iv).all() or np.any(iv<0) or any(f.mesh is not m or f.values.shape!=(m.nleaf,ng) for f in x.fields):
        raise ValueError("stream source/opacity identity")
    if m.nleaf<1:raise ValueError("empty geometry")
    batch,cap,limit=map(_integer,(ray_batch,max_bytes,max_subrays))
    n=nc*ng;npix=shape[0]*shape[1]
    # Conservative owned-array estimates; native BVH and temporary paths
    # explicitly bounded. Caller-owned source, fields, and Python BVH excluded.
    resident=256*m.nleaf+ m.nleaf*(n+3*ng)
    output= (npix if retain_maps else 1)*n*320+npix*8
    scratch=batch*n*128+batch*1024
    left=cap-resident-output-scratch
    if left<4096:raise ValueError("stream workspace budget exceeded")
    segcap=left//160
    if segcap<1:raise ValueError("stream segment budget")
    lib=_lib(library)
    if _bind(lib,"ct_rt_observer_batch_version",[])()!=1:raise RuntimeError("observer batch ABI")
    fun=_bind(lib,"ct_rt_observer_batch",[N,N,N,N,I,I,D,D,U,D,D,D,U,U,U,D,D,U,T])
    masks=[np.ascontiguousarray(f.supported,dtype=np.uint8) for f in x.fields]
    sm=np.ascontiguousarray(src.complete,dtype=np.uint8)
    iv=np.ascontiguousarray(iv.ravel())
    native=NativeLeafIndex(index,library=library,threads=threads)
    accum=np.zeros((*shape,n,10) if retain_maps else (n,10))
    support=np.ones((*shape,n,3) if retain_maps else (n,3),bool)
    volume=np.zeros(shape);count=segments=batches=peak=0
    rays=[];areas=[];pixels=[]
    def flush():
        nonlocal segments,batches,peak
        if not rays:return
        paths=native.trace_many(rays,max_segments=segcap,max_bytes=left)
        lengths=np.array([len(p.rows) for p in paths],np.int64)
        off=np.r_[0,np.cumsum(lengths)].astype(np.int64)
        rows=np.concatenate([p.rows for p in paths]);ds=np.concatenate([p.length_cm for p in paths])
        z=np.empty((len(rays),n,10));ok=np.empty((len(rays),n,3),np.uint8)
        _check(fun(len(rays),m.nleaf,nc,ng,off,rows,ds,src.known,sm,
                   *(f.values for f in x.fields),*masks,iv,z,ok,_threads(threads)),"stream observer batch")
        for k,(iy,ix) in enumerate(pixels):
            dest=accum[iy,ix] if retain_maps else accum
            flag=support[iy,ix] if retain_maps else support
            dest+=z[k]*areas[k];flag&=ok[k].astype(bool)
            volume[iy,ix]+=paths[k].material_length_cm*areas[k]
        segments+=len(rows);batches+=1;peak=max(peak,len(rows))
        rays.clear();areas.clear();pixels.clear()
    for iy,ix in np.ndindex(shape):
        lo=m.domain_left_cm.copy();hi=m.domain_right_cm.copy()
        lo[a],hi[a]=h[ix:ix+2];lo[b],hi[b]=v[iy:iy+2]
        rr=index.box_rows(lo,hi)
        x0,y0=[np.unique(np.r_[lo[k],hi[k],np.clip(m.left_cm[rr,k],lo[k],hi[k]),np.clip(m.right_cm[rr,k],lo[k],hi[k])]) for k in sky]
        count+=(len(x0)-1)*(len(y0)-1)
        if count>limit:raise ValueError("stream subray limit")
        for xl,xr in zip(x0[:-1],x0[1:]):
            for yl,yr in zip(y0[:-1],y0[1:]):
                area=(xr-xl)*(yr-yl);o=lo.copy();o[axis]=lo[axis] if sign==1 else hi[axis]
                o[a]=xl+(xr-xl)/2;o[b]=yl+(yr-yl)/2
                if not(np.isfinite(area) and area>0 and xl<o[a]<xr and yl<o[b]<yr):raise ValueError("unrepresentable footprint")
                rays.append(Ray(o,np.eye(3)[axis]*sign,hi[axis]-lo[axis]));areas.append(area);pixels.append((iy,ix))
                if len(rays)==batch:flush()
    flush()
    overlap=projected_volume(m,axis,[h[0],v[0]],[h[-1],v[-1]])
    np.testing.assert_allclose(volume.sum(),overlap.sum(),rtol=RTOL,atol=0)
    p=accum.shape[:-2]
    def reshape(z):return z.reshape(*p,nc,ng)
    intrinsic=np.stack((reshape(accum[...,0]),reshape(accum[...,1])),axis=-3)
    emergent=np.stack((reshape(accum[...,2]),reshape(accum[...,3])),axis=-3)
    rem=np.moveaxis(accum[...,4:].reshape(*p,nc,ng,2,3),(-2,-1),(-4,-3))
    complete=np.stack((reshape(support[...,0]),reshape(support[...,1])),axis=-3)
    iok=np.stack((np.ones_like(reshape(support[...,2])),reshape(support[...,2])),axis=-3)
    expect=(overlap@src.known/FOURPI).reshape(nc,ng)
    got=intrinsic[...,1,:,:].sum(axis=(0,1)) if retain_maps else intrinsic[1]
    np.testing.assert_allclose(got,expect,rtol=RTOL,atol=0)
    residual=intrinsic-emergent-rem.sum(-3)
    if not np.isfinite(accum).all() or np.any(abs(residual[complete])>RTOL*intrinsic[complete]):raise ValueError("stream energy ledger")
    result=dict(intrinsic_known=intrinsic,intrinsic_complete=iok,known_emergent=emergent,
             complete=complete,emergent=np.where(complete,emergent,np.nan),
             internal_removed=np.where(np.expand_dims(complete,-3),rem,np.nan),
             closure=np.where(complete,residual,np.nan),material_volume_cm3=volume,
             components=components,ray_count=count,segment_count=segments,batches=batches,
             peak_batch_segments=peak,estimated_storage_bytes=resident+output+scratch+peak*160,
             field_only=not retain_maps,h_edges_cm=h,v_edges_cm=v,axis=axis,sign=sign,
             channel_names=src.names)
    if isinstance(sources,SpectralSources):
        result["energy_edges_eV"]=sources.groups.edges_eV
    return result
