"""M12.11.4b pilot: distributed direct point-source feedback on complete AMR boxes.

Bounded replicated pilot geometry, owned populations, rank-local sparse
ray chords, batched ionic column reductions. No global state exchange in
iteration; no diffuse field or global volume deposition from overlapping rays.
All paths must have complete material support. Not a production-size solver.
"""
from __future__ import annotations
import json,time,math
from pathlib import Path
import numpy as np
from .amr_geometry import LeafMesh,LeafIndex
from .amr_rays import Ray,trace_ray
from .amr_pie import _collect,_hash_arrays
from .amr_ownership import _atomic_json,_digest,sha256_file
from .amr_batched_equilibrium import _write_npz
from .amr_opacity_feedback import spectral_contract
from .coupled import reaction_residual
from .state import PlasmaState

SCHEMA="m12114b-point-feedback-v1"

def geometry(mesh,origin):
    if not isinstance(mesh,LeafMesh) or mesh.covered_finest_cells!=mesh.finest_cells:
        raise ValueError("complete AMR pilot box required; missing gas is not vacuum")
    n=len(mesh.ids);origin=np.asarray(origin,float)
    if not 1<=n<=4096 or origin.shape!=(3,) or not np.isfinite(origin).all() or np.any(origin<mesh.domain_left_cm) or np.any(origin>mesh.domain_right_cm):
        raise ValueError("pilot geometry/origin")
    delta=mesh.centers_cm-origin;r=np.linalg.norm(delta,axis=1)
    if np.any(r<=0) or not np.isfinite(r).all():raise ValueError("source coincides with target center")
    return tuple(Ray(origin,d,float(x)) for d,x in zip(delta,r)),r

def local_paths(mesh, rays, lo, hi, *, max_segments=100000):
    """One owned BVH; sparse lists are geometry only, reusable every iteration."""
    sl=slice(lo,hi)
    local=LeafMesh(mesh.domain_left_cm,mesh.domain_right_cm,mesh.root_shape,
                   mesh.levels[sl],mesh.indices[sl],mesh.ids[sl],allow_holes=True)
    index=LeafIndex(local);paths=[];nseg=0
    for ray in rays:
        p=trace_ray(index,ray);nseg+=len(p.rows)
        if nseg>max_segments:raise MemoryError("rank-local chord budget")
        paths.append((p.rows,p.length_cm))
    return paths,nseg

def _restart(root,sig,ids,lo,hi,n):
    p=Path(root);m=json.loads((p/"CHECKPOINT.json").read_text())
    if m["schema"]!=SCHEMA or m["signature"]!=sig or m["rows"]!=n or m["sha256"]!=_digest({k:v for k,v in m.items() if k!="sha256"}):
        raise ValueError("checkpoint identity")
    if m["iteration"]!=len(m["history"]):raise ValueError("checkpoint history")
    parts=[];pos=0
    for shard in m["shards"]:
        a,b=shard["range"]
        if a!=pos or b<=a or b>n:raise ValueError("checkpoint cover")
        pos=b
        if a>=hi or b<=lo:continue
        file=p/shard["file"]
        if sha256_file(file)!=shard["sha256"]:raise ValueError("checkpoint shard integrity")
        with np.load(file,allow_pickle=False) as z:
            l,h=max(a,lo),min(b,hi)
            np.testing.assert_array_equal(z["ids"][l-a:h-a],ids[l-lo:h-lo])
            parts.append(z["fractions"][l-a:h-a])
    if pos!=n or not parts:raise ValueError("checkpoint cover")
    f=np.concatenate(parts)
    if len(f)!=hi-lo:raise ValueError("checkpoint local cover")
    return f,m["history"],m["iteration"]

def solve_spatial(comm,mesh,origin,T,nh,solver,sigma,adj,jump_sigma,photons,energy,reference_radius,out,*,
                  identity,damping=.7,tolerance=1e-8,max_iterations=256,target_batch=32,group_tile=64,
                  max_segments=100000,max_work_bytes=128*1024**2,resume=None,stop_after=None):
    rays,r=geometry(mesh,origin);n=len(r);ns=solver.ns;nj=len(solver.jumps)
    T,nh=np.asarray(T,float),np.asarray(nh,float)
    s,g,j,q,e=spectral_contract(solver,sigma,adj,jump_sigma,photons,energy)
    if (T.shape!=(n,) or nh.shape!=(n,) or not np.isfinite(T).all() or not np.isfinite(nh).all() or np.any(nh<=0)
        or np.any(T<solver.table.temperature_K[0]) or np.any(T>solver.table.temperature_K[-1])):
        raise ValueError("unsupported hydro state in complete box")
    if (not 0<reference_radius<np.inf or not 0<damping<=1 or not 0<tolerance<=1e-6 or
        not 1<=comm.size<=n or not 1<=target_batch<=4096 or not 1<=group_tile<=16384 or
        not 1<=max_iterations<=10000 or not 1<=max_segments<=1000000 or
        (stop_after is not None and not 1<=stop_after<=max_iterations)):
        raise ValueError("pilot controls")
    sig=_hash_arrays(SCHEMA,mesh.ids,mesh.levels,mesh.indices,mesh.domain_left_cm,mesh.domain_right_cm,mesh.root_shape,
                     np.asarray(origin),T,nh,s,g,j,q,e,reference_radius,solver.identity,identity,damping,tolerance)
    if len(set(comm.allgather(sig)))!=1:raise ValueError("rank configuration mismatch")
    bounds=np.arange(comm.size+1)*n//comm.size;lo,hi=map(int,bounds[comm.rank:comm.rank+2]);sl=slice(lo,hi)
    estimate=solver.estimated_bytes+4*(s.nbytes+g.nbytes+j.nbytes)+n*512+(hi-lo)*(ns*56+nj*16)+max_segments*48+target_batch*(ns*32+group_tile*96)
    if max(comm.allgather(estimate))>max_work_bytes:raise MemoryError("spatial memory estimate")
    start=time.perf_counter()
    paths,nseg=_collect(comm,lambda:local_paths(mesh,rays,lo,hi,max_segments=max_segments))
    length=comm.allreduce(np.asarray([math.fsum(dl) for _,dl in paths]))
    path_error=float(np.max(abs(length-r)/r))
    if path_error>2e-12:raise ValueError("incomplete distributed paths")
    geometry_s=max(comm.allgather(time.perf_counter()-start))
    local_ids=mesh.ids[sl];tt=T[sl];hh=nh[sl]
    dilution=(reference_radius/r[sl])**2
    if not np.isfinite(dilution).all():raise ValueError("unrepresentable dilution")
    ab=np.repeat(solver.ab,np.diff(solver.table.layout.offsets))
    charge=ab*np.concatenate([np.arange(z+1) for z in solver.table.layout.atomic_numbers])
    out=Path(out)
    def mkdir():
        if comm.rank==0:out.mkdir(parents=True,exist_ok=False)
    _collect(comm,mkdir)
    def solve(photo,jump):
        fs=[]
        for a in range(0,len(tt),solver.batch_rows):
            b=slice(a,a+solver.batch_rows)
            x=solver.solve(local_ids[b],tt[b],hh[b],photo[b],jump[b],np.ones(len(tt[b]),bool))
            if np.any(x["reason"]):raise ValueError("unsupported material")
            fs.append(x["fractions"])
        return np.concatenate(fs)
    def residual(f,photo,jump):
        ne=hh*(f@charge);err=0.
        for a in range(0,len(tt),solver.batch_rows):
            b=slice(a,a+solver.batch_rows)
            c,rr=solver.table.evaluate_balance(tt[b]);st=PlasmaState(solver.table.layout,tt[b],hh[b],solver.ab,f[b])
            err=max(err,float(np.max(reaction_residual(st,ne[b],c,rr,photo[b],solver.jumps,jump[b],(),np.empty((len(tt[b]),0))))))
        return ne,err
    started=time.perf_counter()
    if resume:
        f,history,it=_collect(comm,lambda:_restart(resume,sig,local_ids,lo,hi,n))
        if len(set(comm.allgather(_digest(history))))!=1:raise ValueError("restart history")
    else:
        f=_collect(comm,lambda:solve(dilution[:,None]*(g@q),dilution[:,None]*(j@q)))
        history=[];it=0
    if it>=max_iterations:raise ValueError("iteration cap")
    replay=bool(resume);status="NONCONVERGED";logical_bytes=0
    while it<max_iterations:
        dens=hh[:,None]*f*ab
        photo=np.zeros((len(tt),ns));jr=np.zeros((len(tt),nj))
        aq=np.zeros(len(tt));ae=aq.copy();col_saved=np.zeros((len(tt),ns))
        max_tau=errq=erre=0.
        for a in range(0,n,target_batch):
            b=min(a+target_batch,n)
            def columns():
                col=np.zeros((b-a,ns))
                for k,(ix,dl) in enumerate(paths[a:b]):
                    if len(ix):col[k]=dl@dens[ix]
                return col
            part=_collect(comm,columns);col=comm.allreduce(part);logical_bytes+=part.nbytes
            def spectral():
                nonlocal max_tau,errq,erre
                l,h=max(a,lo),min(b,hi)
                if l>=h:return
                dc=col[l-a:h-a];ix=slice(l-lo,h-lo);col_saved[ix]=dc
                for u in range(0,len(q),group_tile):
                    v=slice(u,u+group_tile);tau=dc@s[:,v]
                    if not np.isfinite(tau).all() or np.any(tau<0):raise ValueError("optical depth")
                    trans=np.exp(-tau);loss=-np.expm1(-tau)
                    flux=trans*q[v]*dilution[ix,None]
                    photo[ix]+=flux@g[:,v].T;jr[ix]+=flux@j[:,v].T
                    aq[ix]+=(loss*q[v]).sum(1);ae[ix]+=(loss*e[v]).sum(1)
                    max_tau=max(max_tau,float(tau.max()))
                    errq=max(errq,float(np.max(np.divide(abs((trans+loss)*q[v]-q[v]),q[v],out=np.zeros_like(tau),where=q[v]>0))))
                    erre=max(erre,float(np.max(np.divide(abs((trans+loss)*e[v]-e[v]),e[v],out=np.zeros_like(tau),where=e[v]>0))))
            _collect(comm,spectral)
        candidate=_collect(comm,lambda:solve(photo,jr));ne,res=_collect(comm,lambda:residual(f,photo,jr))
        vals=[max(comm.allgather(x)) for x in (float(np.max(abs(candidate-f))),res,max_tau,errq,erre)]
        defect,stat,tau,qp,ep=vals
        norm=max(comm.allgather(max(float(np.max(abs(f[:,a:b].sum(1)-1))) for a,b in zip(solver.table.layout.offsets[:-1],solver.table.layout.offsets[1:]))))
        if max(qp,ep,norm)>2e-12:raise ValueError("ray closure/normalization")
        if not replay:it+=1
        entry=dict(iteration=it,max_fixed_point_defect=defect,max_independent_stationarity=stat,max_normalization=norm,max_tau=tau,max_photon_closure=qp,max_energy_closure=ep)
        if replay:
            for k in ("max_fixed_point_defect","max_independent_stationarity","max_tau"):
                if not math.isclose(entry[k],history[-1][k],rel_tol=2e-7,abs_tol=2e-12):raise ValueError("restart audit")
            replay=False
        else:history.append(entry)
        if max(defect,stat)<=tolerance:status="CONVERGED";break
        if stop_after is not None and it>=stop_after:status="PAUSED";break
        if it==max_iterations:break
        f=(1-damping)*f+damping*candidate
    def write():
        p=out/f"rank-{comm.rank:06d}.npz"
        _write_npz(p,dict(ids=local_ids,temperature_K=tt,hydrogen_density_cm3=hh,fractions=f,electron_density_cm3=ne,
                         ionic_columns_cm2=col_saved,ray_absorbed_photon_reference_flux=aq,ray_absorbed_energy_reference_flux=ae))
        return dict(range=[lo,hi],file=p.name,sha256=sha256_file(p))
    shards=comm.gather(_collect(comm,write),root=0)
    def commit():
        if comm.rank==0:
            m=dict(schema=SCHEMA,signature=sig,rows=n,iteration=it,history=history,shards=shards);m["sha256"]=_digest(m)
            _atomic_json(out/"CHECKPOINT.json",m)
    _collect(comm,commit)
    import resource
    report=dict(status=status,signature=sig,identity=identity,rows=n,ranks=comm.size,threads=solver.actual_threads,groups=len(q),iteration=it,
        group_tile=group_tile,target_batch=target_batch,history=history,path_length_relative_error=path_error,
        total_segments=sum(comm.allgather(nseg)),max_rank_segments=max(comm.allgather(nseg)),geometry_seconds=geometry_s,
        seconds=max(comm.allgather(time.perf_counter()-started)),peak_rank_rss_kib=max(comm.allgather(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)),
        max_estimated_work_bytes=max(comm.allgather(estimate)),logical_column_payload_bytes_per_rank=logical_bytes,
        scope="complete-box direct point-source center rays; overlapping rays are not global deposition")
    def done():
        if comm.rank==0:_atomic_json(out/"REPORT.json",report)
    _collect(comm,done);return report
