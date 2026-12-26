"""M12.11.2 bounded distributed direct absorption on immutable AMR catalogs.

Rank-local geometry caches contain no populations or opacity. A bounded batch
of ray segments is assembled in deterministic physical order at the coordinator;
spectra are evaluated in group tiles. This is a fixed-state direct-beam
operator, not an equilibrium solver or volume-deposition prescription.
"""
from __future__ import annotations

import hashlib
import json
import math
import operator
from pathlib import Path
import time

import numpy as np

from .amr_geometry import LeafMesh, LeafIndex
from .amr_rays import Ray, trace_ray, _slab
from .amr_ownership import (open_catalog, iter_owned_chunks, _lattice, _ray_key,
                            _digest, _atomic_json, memory_model)

SCHEMA = "m12112-ordered-rays-v1"
TOL = 2e-12


def _positive(x, name):
    if isinstance(x,(bool,np.bool_)):
        raise ValueError(name)
    x=operator.index(x)
    if x<=0:
        raise ValueError(name)
    return x


def _mesh(ids,rows,meta):
    lo,hi,root=map(np.asarray,(meta["left_cm"],meta["right_cm"],meta["root_shape"]))
    lv,ix,_=_lattice(rows,lo,hi,root,meta["max_level"])
    return LeafMesh(lo,hi,root,lv,ix,ids,rows["grid_id"],rows["local_cell_id"],allow_holes=True)


def _cache_key(meta,chunk,rays):
    return _digest([SCHEMA,meta["database_sha256"],chunk,_ray_key(rays)])


def cached_segments(cache,meta,chunk,ids,rows,rays,*,max_cache_bytes=8*1024**2):
    """One immutable geometry-only receipt per catalog/chunk/ray batch.

    Results use original source-row IDs, not MPI rank or local array index.
    An existing corrupt receipt is rejected rather than silently rebuilt.
    """
    max_cache_bytes=_positive(max_cache_bytes,"cache budget")
    key=_cache_key(meta,chunk,rays)
    path=Path(cache)/f"{key}.json"
    if path.exists():
        if path.stat().st_size>max_cache_bytes:
            raise MemoryError("cache file budget")
        obj=json.loads(path.read_text())
        data=obj["data"]
        if obj["sha256"]!=_digest(data) or data["key"]!=key:
            raise ValueError("geometry cache identity")
        segments=data["segments"]
        reused=True
    else:
        # Each convex leaf contributes at most one segment per ray.
        if len(rows)*len(rays)*112+1024>max_cache_bytes:
            raise MemoryError("worst-case chunk ray cache exceeds budget")
        mesh=_mesh(ids,rows,meta)
        index=LeafIndex(mesh)
        segments=[]
        for j,ray in enumerate(rays):
            p=trace_ray(index,ray)
            segments.append([[int(gid),float(a),float(b)] for gid,a,b in
                             zip(p.ids,p.enter_cm,p.exit_cm)])
        data=dict(key=key,segments=segments)
        obj=dict(data=data,sha256=_digest(data))
        if len(json.dumps(obj,allow_nan=False).encode())>max_cache_bytes:
            raise MemoryError("geometry cache byte budget")
        _atomic_json(path,obj)
        reused=False
    if len(segments)!=len(rays):
        raise ValueError("cache ray count")
    owned=set(map(int,ids))
    for ray,entries in zip(rays,segments):
        seen=set()
        end=ray.start_cm
        for gid,a,b in entries:
            if (gid not in owned or gid in seen or not
                    math.isfinite(a) or not math.isfinite(b) or not end<=a<b<=ray.stop_cm):
                raise ValueError("invalid cached segment")
            seen.add(gid);end=b
    return segments,reused


def _ordered(entries,ray,meta):
    """Sort by exact physical entry coordinate, reject overlaps, ledger gaps."""
    entries=sorted(entries,key=lambda x:(x[1],x[2],x[0]))
    domain=_slab(np.asarray(meta["left_cm"]),np.asarray(meta["right_cm"]),ray)
    lo,hi=domain if domain is not None else (ray.start_cm,ray.start_cm)
    end=lo
    seen=set()
    gaps=[]
    for gid,a,b,_ in entries:
        if gid in seen or not lo<=a<b<=hi or a<end:
            raise ValueError("duplicate/overlapping/out-of-domain distributed segments")
        if a>end:gaps.append(a-end)
        end=b;seen.add(gid)
    if hi>end:gaps.append(hi-end)
    length=math.fsum(b-a for _,a,b,_ in entries)
    missing=math.fsum(gaps)
    if not math.isclose(length+missing,hi-lo,rel_tol=TOL,abs_tol=0):
        raise ValueError("global path closure")
    complete=missing<=TOL*(hi-lo)
    # For explicitly incomplete catalogs, do not hide even a small positive
    # gap as vacuum. The tolerance only applies to proven complete catalogs.
    if meta["covered_finest_cells"]!=meta["domain_finest_cells"] and missing>0:
        complete=False
    if meta["covered_finest_cells"]==meta["domain_finest_cells"] and not complete:
        raise ValueError("gap in complete catalog")
    return entries,length,missing,bool(complete)


def spectral_tiles(entries,ray,meta,sigma,photons,energy,*,group_tile=64):
    """Ordered attenuation, independent photon and energy budgets.

    entries hold (global ID, entry cm, exit cm, density components cm^-3).
    Cross sections cm^2. Incident group photon / energy moments supplied
    independently; no redistribution. Unknown geometry yields only known
    column and tau, NaN total/outgoing. No deposition outside ray.
    """
    sigma=np.asarray(sigma,float); photons=np.asarray(photons,float); energy=np.asarray(energy,float)
    group_tile=_positive(group_tile,"group tile")
    if (sigma.ndim!=2 or min(sigma.shape)<=0 or photons.shape!=(sigma.shape[1],)
            or energy.shape!=photons.shape or any(not np.isfinite(x).all() or np.any(x<0)
            for x in (sigma,photons,energy))):
        raise ValueError("spectral inputs")
    entries,length,missing,complete=_ordered(entries,ray,meta)
    ds=np.asarray([b-a for _,a,b,_ in entries])
    dens=np.asarray([x[3] for x in entries],float).reshape(len(entries),sigma.shape[0])
    if not np.isfinite(dens).all() or np.any(dens<0):
        raise ValueError("unsupported/invalid component density")
    column=np.asarray([math.fsum(ds*dens[:,j]) for j in range(sigma.shape[0])])
    if not np.isfinite(column).all():
        raise ValueError("column overflow")
    for a in range(0,len(photons),group_tile):
        b=min(a+group_tile,len(photons))
        q=photons[a:b].copy();e=energy[a:b].copy()
        aq=np.zeros_like(q);ae=np.zeros_like(e)
        tau=np.zeros_like(q)
        # Only component vector and spectral tile resident for each segment.
        for dl,n in zip(ds,dens):
            t=(n@sigma[:,a:b])*dl
            if not np.isfinite(t).all() or np.any(t<0):
                raise ValueError("nonrepresentable optical depth")
            tau+=t
            if complete:
                loss=-np.expm1(-t)
                aq+=q*loss;ae+=e*loss
                for current in (q,e):
                    positive=current>0
                    thick=(t>700)&positive
                    current[~thick]*=np.exp(-t[~thick])
                    current[thick]=np.exp(np.log(current[thick])-t[thick])
        if not np.isfinite(tau).all():
            raise ValueError("tau overflow")
        np.testing.assert_allclose(tau,column@sigma[:,a:b],rtol=TOL,atol=0)
        if complete:
            if (np.any(abs(q+aq-photons[a:b])>TOL*photons[a:b])
                    or np.any(abs(e+ae-energy[a:b])>TOL*energy[a:b])):
                raise ValueError("photon/energy closure")
        else:
            q[:]=e[:]=aq[:]=ae[:]=np.nan
        yield dict(start=a,stop=b,known_column=column,known_tau=tau,
                   photon_out=q,energy_out=e,photon_absorbed=aq,energy_absorbed=ae,
                   complete=complete,material_length_cm=length,unknown_length_cm=missing,
                   segment_ids=[int(gid) for gid,_,_,_ in entries])


def distributed_shielding(comm,catalog,cache,rays,provider,sigma,photons,energy,sink,
                          *,ray_batch=4,group_tile=64,max_segments=65536,
                          max_cache_bytes=8*1024**2,max_work_bytes=128*1024**2):
    """MPI collective; coordinator streams tile results into sink(ray_index,tile).

    provider(ids,rows) -> finite nonnegative component densities for owned
    chunk only. Identical provider/sigma/rays required on all ranks. Geometry
    cache independent of provider and groups; one job per cache directory.
    Segment cap is collective and checked BEFORE gather. Logical JSON payload
    sizes, not MPI wire traffic, are measured. No global hydro/state arrays.
    """
    ray_batch=_positive(ray_batch,"ray_batch");group_tile=_positive(group_tile,"group tile")
    max_segments=_positive(max_segments,"segment cap")
    rays=tuple(rays)
    if not rays or not all(isinstance(r,Ray) for r in rays):
        raise ValueError("rays")
    sigma=np.asarray(sigma,float);photons=np.asarray(photons,float);energy=np.asarray(energy,float)
    if (sigma.ndim!=2 or min(sigma.shape)<=0 or photons.shape!=(sigma.shape[1],)
            or energy.shape!=photons.shape or any(not np.isfinite(x).all() or np.any(x<0)
            for x in (sigma,photons,energy))):
        raise ValueError("spectral inputs")
    rank,size=comm.rank,comm.size
    signature=_digest([_ray_key(rays),sigma.shape,hashlib.sha256(sigma.tobytes()).hexdigest(),
                       hashlib.sha256(photons.tobytes()).hexdigest(),hashlib.sha256(energy.tobytes()).hexdigest(),
                       ray_batch,group_tile,max_segments,max_cache_bytes,max_work_bytes])
    if len(set(comm.allgather(signature)))!=1:
        raise ValueError("inconsistent MPI spectral/ray configuration")
    message=None
    if rank==0:
        try:
            meta=open_catalog(catalog)
            Path(cache).mkdir(parents=True,exist_ok=True)
            message=dict(meta=meta)
        except Exception as exc:message=dict(error=repr(exc))
    message=comm.bcast(message,root=0)
    if "error" in message:raise ValueError(message["error"])
    meta=message["meta"]
    ncomp=sigma.shape[0]
    # Conservative Python object/serialized copies allowance, plus geometry
    # working set, spectral inputs and one cache file. Not an RSS hard limit.
    estimate=(memory_model(meta["batch_rows"],ray_batch)["estimated_working_bytes"]
              +max_segments*(512+64*ncomp)+max_cache_bytes*3
              +meta["batch_rows"]*ncomp*32
              +sigma.nbytes+photons.nbytes+energy.nbytes+max(1,group_tile)*128)
    if estimate>max_work_bytes:raise MemoryError("distributed work budget")
    start=time.perf_counter()
    stats=dict(rank=rank,cache_built=0,cache_reused=0,rows_read=0,
               segments_sent=0,logical_segment_bytes=0,estimated_work_bytes=estimate)
    for first in range(0,len(rays),ray_batch):
        batch=rays[first:first+ray_batch]
        local=[[] for _ in batch]
        error=None
        try:
            count=0
            for chunk,ids,rows in iter_owned_chunks(catalog,meta,rank,size,max_work_bytes=max_work_bytes):
                seg,reused=cached_segments(cache,meta,chunk,ids,rows,batch,max_cache_bytes=max_cache_bytes)
                stats["cache_reused" if reused else "cache_built"]+=1
                stats["rows_read"]+=len(ids)
                values=np.asarray(provider(ids,rows),float)
                if values.shape!=(len(ids),ncomp) or not np.isfinite(values).all() or np.any(values<0):
                    raise ValueError("invalid rank-local provider")
                mapping={int(gid):i for i,gid in enumerate(ids)}
                for j,entries in enumerate(seg):
                    count+=len(entries)
                    if count>max_segments:raise MemoryError("local segment cap")
                    local[j].extend((gid,a,b,values[mapping[gid]].tolist()) for gid,a,b in entries)
        except Exception as exc:error=repr(exc)
        counts=comm.allgather((error,sum(map(len,local))))
        if any(e for e,n in counts):raise RuntimeError(str(counts))
        if sum(n for e,n in counts)>max_segments:raise MemoryError("collective segment cap before gather")
        stats["segments_sent"]+=sum(map(len,local))
        stats["logical_segment_bytes"]+=len(json.dumps(local,separators=(",",":")).encode())
        gathered=comm.gather(local,root=0)
        error=None
        if rank==0:
            try:
                for j,ray in enumerate(batch):
                    ordered=[s for parts in gathered for s in parts[j]]
                    for tile in spectral_tiles(ordered,ray,meta,sigma,photons,energy,group_tile=group_tile):
                        tile["intersected_ranks"]=sum(bool(parts[j]) for parts in gathered)
                        sink(first+j,tile)
            except Exception as exc:error=repr(exc)
        error=comm.bcast(error,root=0)
        if error:raise RuntimeError(error)
        del local,gathered
    stats["elapsed_s"]=time.perf_counter()-start
    return comm.gather(stats,root=0)


def refine_resolved_parents(parents,children,score,*,split_budget):
    """Small bounded adaptive pilot: use eight *supplied resolved* children.

    Parent and child arrays use the existing native member dtype. No invented
    subcell hydro fields, no change to accepted atomic data. Choose by descending
    score >=1 with deterministic parent native ID tie-break. New catalog must
    be staged and authenticated; old catalog/cache remains immutable.
    """
    parents=np.asarray(parents); children=np.asarray(children)
    score=np.asarray(score,float)
    if (parents.ndim!=1 or children.shape!=(len(parents),8)
            or children.dtype!=parents.dtype or score.shape!=(len(parents),)
            or not np.isfinite(score).all() or np.any(score<0)):
        raise ValueError("resolved refinement inputs")
    if isinstance(split_budget,bool) or operator.index(split_budget)<0:
        raise ValueError("split budget")
    eligible=np.flatnonzero(score>=1)
    order=np.lexsort((parents["local_cell_id"][eligible],parents["grid_id"][eligible],-score[eligible]))
    selected=set(eligible[order[:split_budget]].tolist())
    def extensive(r):
        v=r["source_volume_cm3"];m=v*r["density_g_cm3"]
        return np.c_[v,m,m[:,None]*r["velocity_km_s"]]
    out=[]
    for j,p in enumerate(parents):
        if j not in selected:
            out.append(parents[j:j+1]);continue
        c=children[j]
        pw=p["source_width_cm"];pc=p["source_center_cm"]
        dist=(c["source_center_cm"]-pc)/pw
        if (np.any(c["level"]!=p["level"]+1) or not np.allclose(c["source_width_cm"],pw/2,rtol=TOL,atol=0)
                or not np.allclose(abs(dist),.25,rtol=TOL,atol=0)
                or len(np.unique(dist>0,axis=0))!=8):
            raise ValueError("invalid resolved octet")
        pe=extensive(parents[j:j+1])[0]
        ce=extensive(c)
        if np.any(abs(ce.sum(0)-pe)>TOL*np.maximum(abs(pe),abs(ce).sum(0))):
            raise ValueError("nonconservative resolved octet")
        out.append(c)
    result=np.concatenate(out) if out else parents.copy()
    return result,dict(eligible=len(eligible),split=len(selected),leaf_count=len(result))


def prepared_state_density(ids, supplied, layout):
    """Validate identity/layout and derive packed ionic density without solving."""
    from .state import PlasmaState
    row_ids,state=supplied
    if (not isinstance(state,PlasmaState) or state.layout!=layout
            or not np.array_equal(np.asarray(row_ids),ids)
            or state.fractions.shape[0]!=len(ids)):
        raise ValueError("owned plasma identity/layout")
    return (state.hydrogen_density_cm3[:,None]*state.fractions
            *np.repeat(state.abundance_per_H,np.diff(layout.offsets)))


def distributed_prepared_shielding(comm,catalog,cache,rays,state_provider,prepared,source,sink,**limits):
    """Adapter for the unchanged accepted Verner/grouped-SED types.

    Caller must supply the owned PlasmaState and matching global IDs from
    an independently qualified physical state. No state estimation/fallback.
    """
    from .radial_opacity import PreparedIonicOpacity
    from .energy import GroupedSED
    if not isinstance(prepared,PreparedIonicOpacity) or not isinstance(source,GroupedSED):
        raise TypeError("accepted PreparedIonicOpacity and GroupedSED required")
    if not np.array_equal(prepared.grid.edges_eV,source.grid.edges_eV):
        raise ValueError("prepared/source grid identity")
    def provider(ids,rows):
        return prepared_state_density(ids,state_provider(ids,rows),prepared.layout)
    return distributed_shielding(comm,catalog,cache,rays,provider,prepared.sigma_cm2,
                                 source.photon_rate_s,source.luminosity_erg_s,sink,**limits)
