"""M12.11.7 bounded native-leaf direct point-source PIE pilot.

The complete selected box is validated once at staging. Each rank opens only
its own fixed-size input shards, builds its native BVH, and streams target
batches. Geometry is cached on disk for the current run; state is never
gathered. The physical model is identical to M12.11.4b.
"""
from __future__ import annotations
import json, math, os, resource, time, platform
from pathlib import Path
import numpy as np
from .amr_geometry import LeafMesh, LeafIndex
from .amr_rays import Ray
from .amr_fused import NativeLeafIndex
from .amr_native import _lib, _check
from .amr_pie import _collect, _hash_arrays
from .amr_ownership import _atomic_json, _digest, sha256_file
from .amr_batched_equilibrium import _write_npz
from .amr_opacity_feedback import spectral_contract
from .coupled import reaction_residual
from .state import PlasmaState

SCHEMA = 'm12117-native-box-v1'
STAGE = 'm12117-stage-v1'

def _manifest(path, schema):
    m=json.loads(Path(path).read_text())
    if m.get('schema')!=schema or m.get('sha256')!=_digest({k:v for k,v in m.items() if k!='sha256'}):
        raise ValueError('manifest integrity')
    pos=0
    for i, sh in enumerate(m['shards']):
        a,b=sh['range']
        if a!=pos or b<=a or sh['file']!=f'chunk-{i:08d}.npz':
            raise ValueError('shard partition')
        pos=b
    if pos!=m['rows'] or not pos:raise ValueError('shard coverage')
    return m

def _commit(path, m):
    m['sha256']=_digest(m);_atomic_json(path,m)

def stage_box(out, mesh, T, nh, origin, *, identity, chunk_rows=128, native=None):
    """Immutable fixed chunks; staging memory is bounded by caller's box cap."""
    start=time.perf_counter()
    n=mesh.nleaf
    T,nh,origin=np.asarray(T,float),np.asarray(nh,float),np.asarray(origin,float)
    if (not n or mesh.covered_finest_cells!=mesh.finest_cells or chunk_rows<1 or
        T.shape!=(n,) or nh.shape!=(n,) or not np.all(np.isfinite(T)&(T>0)&np.isfinite(nh)&(nh>0))
        or origin.shape!=(3,) or not np.isfinite(origin).all()
        or np.any(origin<mesh.domain_left_cm) or np.any(origin>mesh.domain_right_cm)):
        raise ValueError('complete supported stage box')
    if native is not None and len(native)!=n:raise ValueError('native row identity')
    out=Path(out);out.mkdir(parents=True,exist_ok=False);shards=[]
    for i,a in enumerate(range(0,n,chunk_rows)):
        b=min(a+chunk_rows,n);sl=slice(a,b);p=out/f'chunk-{i:08d}.npz'
        data=dict(ids=mesh.ids[sl],levels=mesh.levels[sl],indices=mesh.indices[sl],T=T[sl],nh=nh[sl])
        if native is not None:data['native']=native[sl]
        _write_npz(p,data)
        shards.append(dict(range=[a,b],file=p.name,sha256=sha256_file(p),bytes=p.stat().st_size))
    m=dict(schema=STAGE,rows=n,chunk_rows=chunk_rows,shards=shards,identity=identity,
           left=mesh.domain_left_cm.tolist(),right=mesh.domain_right_cm.tolist(),root=mesh.root_shape.tolist(),
           origin=origin.tolist(),levels=np.unique(mesh.levels).tolist(),geometry_sha256=mesh.geometry_sha256,
           volume_cm3=float(mesh.volume_cm3.sum()))
    _commit(out/'STAGE.json',m)
    _atomic_json(out/'REPORT.json',dict(status='PASS_STAGE',rows=n,seconds=time.perf_counter()-start,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,bytes=sum(x['bytes'] for x in shards),identity=identity))
    return m

def _load_shard(root,sh):
    p=Path(root)/sh['file']
    if p.stat().st_size!=sh['bytes'] or sha256_file(p)!=sh['sha256']:raise ValueError('shard integrity')
    with np.load(p,allow_pickle=False) as z:return {k:z[k] for k in z.files}

def _rss():
    try:
        with open('/proc/self/status') as f:
            return int(next(l for l in f if l.startswith('VmRSS:')).split()[1])
    except (OSError,StopIteration):return None

def solve_native_box(comm, stage, solver, sigma, adj, jump_sigma, photons, energy, reference_radius, out, *,
                     identity, target_batch=128, group_tile=64, max_segments=262144,
                     max_work_bytes=512*1024**2,max_cache_bytes=4*1024**3,
                     damping=.7,tolerance=1e-8,max_iterations=256,stop_after=None,resume=None,
                     checkpoint_every=0):
    start=time.perf_counter();cpu=time.process_time()
    rank,size=comm.rank,comm.size;stage,out=Path(stage),Path(out)
    m=_collect(comm,lambda:_manifest(stage/'STAGE.json',STAGE))
    n=m['rows'];ns=solver.ns;nj=len(solver.jumps)
    if (not 1<=size<=len(m['shards']) or not 1<=target_batch<=4096 or not 1<=group_tile<=16384
        or not 1<=max_segments<=2**31-1 or max_work_bytes<=0 or max_cache_bytes<=0
        or not 0<reference_radius<math.inf or not 0<damping<=1 or not 0<tolerance<=1e-6
        or not 1<=max_iterations<=10000 or checkpoint_every<0
        or (stop_after is not None and not 1<=stop_after<=max_iterations)):
        raise ValueError('native pilot controls')
    s,g,j,q,e=spectral_contract(solver,sigma,adj,jump_sigma,photons,energy)
    sig=_hash_arrays(SCHEMA,m['sha256'],s,g,j,q,e,reference_radius,solver.identity,identity,damping,tolerance)
    controls=(target_batch,group_tile,max_segments,max_work_bytes,max_cache_bytes,max_iterations,stop_after,checkpoint_every,str(resume))
    if len(set(comm.allgather((sig,controls))))!=1:raise ValueError('rank configuration mismatch')
    nc=len(m['shards']);bounds=np.arange(size+1)*nc//size
    first,last=map(int,bounds[rank:rank+2]);own=m['shards'][first:last]
    lo,hi=own[0]['range'][0],own[-1]['range'][1];nl=hi-lo
    estimate=(solver.estimated_bytes+4*(s.nbytes+g.nbytes+j.nbytes)+nl*(4096+ns*96+nj*24)
              +max_segments*256+target_batch*(ns*40+group_tile*96))
    if max(comm.allgather(estimate))>max_work_bytes:raise MemoryError('rank-local planning budget')
    timers={k:0. for k in ('input','index','geometry','cache_read','cache_write','columns','collectives','spectral','equilibrium','checkpoint','restart')}
    counters={k:0 for k in ('input_bytes','cache_bytes_written','cache_bytes_read','checkpoint_bytes','restart_bytes','column_payload_bytes','target_payload_bytes','segments')}
    samples={}
    def sample(name):
        vals=comm.allgather(_rss());samples[name]=dict(rank_rss_kib=vals,sum_rss_kib=sum(vals) if all(v is not None for v in vals) else None)
    def load():
        x={k:[] for k in ('ids','levels','indices','T','nh')}
        for sh in own:
            d=_load_shard(stage,sh);counters['input_bytes']+=sh['bytes']
            for k in x:x[k].append(d[k])
        a={k:np.concatenate(v) for k,v in x.items()}
        if len(a['ids'])!=nl:raise ValueError('owned row count')
        return a
    t=time.perf_counter();x=_collect(comm,load);timers['input']+=time.perf_counter()-t
    local_ids,tt,hh=x['ids'],x['T'],x['nh'];origin=np.asarray(m['origin'])
    def index():
        if (not np.isfinite(tt).all() or not np.isfinite(hh).all() or np.any(hh<=0)
            or np.any(tt<solver.table.temperature_K[0]) or np.any(tt>solver.table.temperature_K[-1])):
            raise ValueError('unsupported hydro state, no silent extrapolation')
        mesh=LeafMesh(m['left'],m['right'],m['root'],x['levels'],x['indices'],local_ids,allow_holes=True)
        return mesh,NativeLeafIndex(LeafIndex(mesh),threads=solver.threads,library=solver.library)
    t=time.perf_counter();mesh,index=_collect(comm,index);timers['index']+=time.perf_counter()-t
    sample('owned_index')
    def mkdir():
        if rank==0:out.mkdir(parents=True,exist_ok=False)
    _collect(comm,mkdir);cache=out/f'cache-{rank:06d}';_collect(comm,lambda:cache.mkdir())
    # Target batch boundaries depend solely on immutable input chunks, not MPI size.
    def batches():
        for ci,sh in enumerate(m['shards']):
            owner=int(np.searchsorted(bounds,ci,side='right')-1)
            for a in range(sh['range'][0],sh['range'][1],target_batch):
                yield owner,a,min(a+target_batch,sh['range'][1])
    rr=np.linalg.norm(mesh.centers_cm-origin,axis=1)
    def validate_radius():
        if np.any(rr<=0) or not np.isfinite(rr).all():raise ValueError('source coincides with center')
    _collect(comm,validate_radius)
    dilution=(reference_radius/rr)**2
    path_error=0.
    def reduce_array(a):
        t=time.perf_counter();b=np.empty_like(a);comm.Allreduce(a,b);timers['collectives']+=time.perf_counter()-t
        return b
    for owner,a,b in batches():
        t=time.perf_counter();points=np.ascontiguousarray(mesh.centers_cm[a-lo:b-lo]) if rank==owner else np.empty((b-a,3))
        comm.Bcast(points,root=owner);timers['collectives']+=time.perf_counter()-t;counters['target_payload_bytes']+=points.nbytes
        delta=points-origin;dist=np.linalg.norm(delta,axis=1)
        def trace():
            rays=[Ray(origin,d,float(r)) for d,r in zip(delta,dist)]
            paths=index.trace_many(rays,max_segments=max_segments,max_bytes=max_work_bytes)
            lengths=np.array([math.fsum(p.length_cm) for p in paths])
            active=np.array([i for i,p in enumerate(paths) if len(p.rows)],np.int64)
            off=np.r_[np.int64(0),np.cumsum([len(paths[i].rows) for i in active],dtype=np.int64)]
            rows=np.concatenate([paths[i].rows for i in active]).astype(np.int32) if len(active) else np.empty(0,np.int32)
            ds=np.concatenate([paths[i].length_cm for i in active]) if len(active) else np.empty(0)
            return lengths,active,off,rows,ds
        t=time.perf_counter();lengths,active,off,rows,ds=_collect(comm,trace);timers['geometry']+=time.perf_counter()-t
        full=reduce_array(lengths);path_error=max(path_error,float(np.max(abs(full-dist)/dist)))
        if path_error>2e-12:raise ValueError('incomplete path')
        def store():
            p=cache/f'{a:012d}.npz'
            # Upper bound including NPZ headers, before writing.
            if counters['cache_bytes_written']+active.nbytes+off.nbytes+rows.nbytes+ds.nbytes+4096>max_cache_bytes:
                raise MemoryError('rank cache disk budget')
            _write_npz(p,dict(active=active,off=off,rows=rows,ds=ds))
            counters['cache_bytes_written']+=p.stat().st_size;counters['segments']+=len(rows)
        t=time.perf_counter();_collect(comm,store);timers['cache_write']+=time.perf_counter()-t
    del index
    sample('geometry_cached')
    ab=np.repeat(solver.ab,np.diff(solver.table.layout.offsets))
    charge=ab*np.concatenate([np.arange(z+1) for z in solver.table.layout.atomic_numbers])
    def solve(photo,jump):
        f=np.empty((nl,ns))
        for a in range(0,nl,solver.batch_rows):
            b=slice(a,a+solver.batch_rows);z=solver.solve(local_ids[b],tt[b],hh[b],photo[b],jump[b],np.ones(len(tt[b]),bool))
            if np.any(z['reason']):raise ValueError('unsupported material')
            f[b]=z['fractions']
        return f
    def residual(f,photo,jump):
        ne=hh*(f@charge);err=0.
        for a in range(0,nl,solver.batch_rows):
            b=slice(a,a+solver.batch_rows);c,rc=solver.table.evaluate_balance(tt[b])
            st=PlasmaState(solver.table.layout,tt[b],hh[b],solver.ab,f[b])
            err=max(err,float(np.max(reaction_residual(st,ne[b],c,rc,photo[b],solver.jumps,jump[b],(),np.empty((len(tt[b]),0))))))
        return ne,err
    def restore():
        p=Path(resume);cm=_manifest(p/'CHECKPOINT.json',SCHEMA)
        if cm['signature']!=sig or cm['stage_sha256']!=m['sha256'] or cm['iteration']!=len(cm['history']):raise ValueError('checkpoint identity')
        if [z['range'] for z in cm['shards']]!=[z['range'] for z in m['shards']]:raise ValueError('checkpoint partition')
        f=np.empty((nl,ns))
        for sh in cm['shards'][first:last]:
            z=_load_shard(p,sh);a,b=sh['range'];ix=slice(a-lo,b-lo)
            np.testing.assert_array_equal(z['ids'],local_ids[ix]);f[ix]=z['fractions'];counters['restart_bytes']+=sh['bytes']
        return f,cm['history'],cm['iteration']
    t=time.perf_counter()
    if resume:
        f,history,it=_collect(comm,restore);timers['restart']+=time.perf_counter()-t
        if len(set(comm.allgather(_digest(history))))!=1:raise ValueError('restart history mismatch')
    else:
        f=_collect(comm,lambda:solve(dilution[:,None]*(g@q),dilution[:,None]*(j@q)));history=[];it=0
        timers['equilibrium']+=time.perf_counter()-t
    if it>=max_iterations:raise ValueError('iteration cap')
    native_columns=_lib(solver.library).ct_rt_amr_columns
    def checkpoint(dest):
        t=time.perf_counter()
        def mk():
            if rank==0 and dest!=out:dest.mkdir()
        _collect(comm,mk)
        def write():
            records=[]
            for ci,sh in enumerate(own,first):
                a,b=sh['range'];ix=slice(a-lo,b-lo);p=dest/sh['file']
                _write_npz(p,dict(ids=local_ids[ix],temperature_K=tt[ix],hydrogen_density_cm3=hh[ix],
                    fractions=f[ix],electron_density_cm3=ne[ix],ionic_columns_cm2=col_saved[ix],
                    ray_absorbed_photon_reference_flux=aq[ix],ray_absorbed_energy_reference_flux=ae[ix]))
                records.append(dict(range=[a,b],file=p.name,sha256=sha256_file(p),bytes=p.stat().st_size))
                counters['checkpoint_bytes']+=p.stat().st_size
            return records
        records=comm.gather(_collect(comm,write),root=0)
        def commit():
            if rank==0:_commit(dest/'CHECKPOINT.json',dict(schema=SCHEMA,signature=sig,stage_sha256=m['sha256'],
                rows=n,iteration=it,history=history,shards=[s for v in records for s in v]))
        _collect(comm,commit);timers['checkpoint']+=time.perf_counter()-t
    replay=bool(resume);status='NONCONVERGED';performed=0
    while it<max_iterations:
        performed+=1;dens=np.ascontiguousarray(hh[:,None]*f*ab)
        photo=np.zeros((nl,ns));jr=np.zeros((nl,nj));aq=np.zeros(nl);ae=aq.copy();col_saved=np.zeros((nl,ns))
        max_tau=errq=erre=0.
        for owner,a,b in batches():
            def read_columns():
                p=cache/f'{a:012d}.npz';t=time.perf_counter()
                with np.load(p,allow_pickle=False) as z:active,off,rows,ds=(z[k] for k in ('active','off','rows','ds'))
                counters['cache_bytes_read']+=p.stat().st_size;timers['cache_read']+=time.perf_counter()-t
                t=time.perf_counter();part=np.zeros((b-a,ns));tmp=np.empty((len(active),ns))
                if len(active):_check(native_columns(len(active),nl,ns,len(rows),off,rows,ds,dens,tmp,solver.threads),'local columns');part[active]=tmp
                timers['columns']+=time.perf_counter()-t
                return part
            part=_collect(comm,read_columns);col=reduce_array(part);counters['column_payload_bytes']+=part.nbytes
            def spectral():
                nonlocal max_tau,errq,erre
                if rank!=owner:return
                ix=slice(a-lo,b-lo);col_saved[ix]=col
                for u in range(0,len(q),group_tile):
                    v=slice(u,u+group_tile);tau=col@s[:,v]
                    if not np.isfinite(tau).all() or np.any(tau<0):raise ValueError('optical depth')
                    trans=np.exp(-tau);loss=-np.expm1(-tau);flux=trans*q[v]*dilution[ix,None]
                    photo[ix]+=flux@g[:,v].T;jr[ix]+=flux@j[:,v].T
                    aq[ix]+=(loss*q[v]).sum(1);ae[ix]+=(loss*e[v]).sum(1)
                    max_tau=max(max_tau,float(tau.max()))
                    errq=max(errq,float(np.max(np.divide(abs((trans+loss)*q[v]-q[v]),q[v],out=np.zeros_like(tau),where=q[v]>0))))
                    erre=max(erre,float(np.max(np.divide(abs((trans+loss)*e[v]-e[v]),e[v],out=np.zeros_like(tau),where=e[v]>0))))
            t=time.perf_counter();_collect(comm,spectral);timers['spectral']+=time.perf_counter()-t
        t=time.perf_counter();candidate=_collect(comm,lambda:solve(photo,jr));ne,res=_collect(comm,lambda:residual(f,photo,jr));timers['equilibrium']+=time.perf_counter()-t
        norm=max(float(np.max(abs(f[:,a:b].sum(1)-1))) for a,b in zip(solver.table.layout.offsets[:-1],solver.table.layout.offsets[1:]))
        vals=np.max(comm.allgather([float(np.max(abs(candidate-f))),res,max_tau,errq,erre,norm]),axis=0)
        defect,stat,tau,qp,ep,norm=map(float,vals)
        if max(qp,ep,norm)>2e-12:raise ValueError('ray closure/normalization')
        if not replay:it+=1
        entry=dict(iteration=it,max_fixed_point_defect=defect,max_independent_stationarity=stat,max_normalization=norm,max_tau=tau,max_photon_closure=qp,max_energy_closure=ep)
        if replay:
            for k in ('max_fixed_point_defect','max_independent_stationarity','max_tau'):
                if not math.isclose(entry[k],history[-1][k],rel_tol=2e-7,abs_tol=2e-12):raise ValueError('restart audit')
            replay=False
        else:history.append(entry)
        if performed==1:sample('first_iteration')
        if max(defect,stat)<=tolerance:status='CONVERGED';break
        if stop_after is not None and it>=stop_after:status='PAUSED';break
        if it==max_iterations:break
        if checkpoint_every and it%checkpoint_every==0:checkpoint(out/f'iteration-{it:06d}')
        f=(1-damping)*f+damping*candidate
    checkpoint(out);sample('checkpoint')
    rank_info=dict(rank=rank,range=[lo,hi],owned_rows=nl,planning_bytes=estimate,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        elapsed_s=time.perf_counter()-start,cpu_s=time.process_time()-cpu,timers=timers,counters=counters,
        logical_io_mib_s={k:(counters[b]/1024**2/timers[k] if timers[k]>0 else None) for k,b in [('input','input_bytes'),('cache_read','cache_bytes_read'),('cache_write','cache_bytes_written'),('checkpoint','checkpoint_bytes'),('restart','restart_bytes')]},
        hostname=platform.node(),affinity=sorted(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else None)
    metrics=comm.allgather(rank_info)
    report=dict(status=status,schema=SCHEMA,signature=sig,stage_sha256=m['sha256'],identity=identity,rows=n,levels=m['levels'],
        ranks=size,threads=solver.actual_threads,groups=len(q),iteration=it,performed_iterations=performed,history=history,
        seconds=max(v['elapsed_s'] for v in metrics),rank_metrics=metrics,rss_samples=samples,
        max_rank_peak_rss_kib=max(v['peak_rss_kib'] for v in metrics),sum_rank_peak_rss_upper_bound_kib=sum(v['peak_rss_kib'] for v in metrics),
        path_length_relative_error=path_error,total_segments=sum(v['counters']['segments'] for v in metrics),
        target_batch=target_batch,group_tile=group_tile,scope='complete selected box; controlled point source; fixed hydro T; direct absorption; overlapping rays not global deposition')
    def done():
        if rank==0:_atomic_json(out/'REPORT.json',report)
    _collect(comm,done);return report
