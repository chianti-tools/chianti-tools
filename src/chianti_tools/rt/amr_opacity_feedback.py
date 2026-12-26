"""M12.11.4 bounded fixed-T direct-beam feedback on an ordered ray tube.

One constant-area tube, prescribed boundary flux, piecewise-constant leaf
state sampled at chord midpoint. No diffuse field, CX, FS10, thermal balance,
or inference of global 3D volume deposition. Gaps/unsupported cells reject
the tube rather than being silently transparent. MPI partitions ordered
chords; only ionic prefix columns, scalar diagnostics and group budgets
are exchanged, never global plasma fractions during iteration.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import time
import numpy as np

from .amr_ownership import _digest, _atomic_json, sha256_file
from .amr_batched_equilibrium import _write_npz
from .amr_pie import _collect, _hash_arrays
from .coupled import reaction_residual
from .state import PlasmaState

SCHEMA = "m12114-tube-v1"


def validate_path(ids, enter, leave, T, nh):
    """A finite, unique, strictly contiguous ordered material path."""
    ids=np.asarray(ids); a,b,T,nh=map(lambda x:np.asarray(x,float),(enter,leave,T,nh))
    n=len(ids)
    if (ids.ndim!=1 or ids.dtype.kind not in "iu" or np.any(ids<0) or not n
            or n>4096 or len(np.unique(ids))!=n or any(x.shape!=(n,) for x in (a,b,T,nh))
            or any(not np.isfinite(x).all() for x in (a,b,T,nh))
            or np.any(a<0) or np.any(b<=a) or np.any(T<=0) or np.any(nh<=0)
            or not np.array_equal(a[1:],b[:-1])):
        raise ValueError("invalid or incomplete ordered tube; unknown material is not vacuum")
    return ids,a,b,T,nh


def spectral_contract(solver, sigma, adjacent, jumps, photons, energy):
    s,g,j,q,e=map(lambda x:np.asarray(x,float),(sigma,adjacent,jumps,photons,energy))
    if (q.ndim!=1 or not 0<len(q)<=16384 or e.shape!=q.shape
            or s.shape!=(solver.ns,len(q)) or g.shape!=s.shape
            or j.shape!=(len(solver.jumps),len(q))
            or any(not np.isfinite(x).all() or np.any(x<0) for x in (s,g,j,q,e))
            or np.any((q==0)!=(e==0)) or not np.any(q>0)):
        raise ValueError("invalid spectral input")
    total=g.copy()
    for k,(z,i,_) in enumerate(solver.jumps):
        total[solver.table.layout.stage_index(z,i)]+=j[k]
    np.testing.assert_allclose(total,s,rtol=2e-13,atol=0)
    return s,g,j,q,e


def attenuation(column, sigma):
    tau=column@sigma
    if not np.isfinite(tau).all() or np.any(tau<0):
        raise ValueError("invalid optical depth")
    return np.exp(-tau),tau


def field_tile(before, cells, sigma, q, e):
    """Calculate mid-chord flux and exact chord absorption in one group tile."""
    mid,tm=attenuation(before+.5*cells,sigma)
    ent,te=attenuation(before,sigma)
    out,to=attenuation(before+cells,sigma)
    dt=cells@sigma
    # expm1 avoids subtraction of near-equal fluxes in optically thin cells.
    loss=ent*(-np.expm1(-dt))
    return mid*q,loss*q,loss*e,out*q,out*e,tm


def _prefix(comm,cells):
    totals=comm.allgather(np.sum(cells,axis=0))
    # rank ordering corresponds to physical path order
    up=np.sum(totals[:comm.rank],axis=0) if comm.rank else np.zeros(cells.shape[1])
    return np.vstack((np.zeros(cells.shape[1]),np.cumsum(cells[:-1],axis=0)))+up, np.sum(totals,axis=0)


def _read_checkpoint(path, signature, ids, lo, hi):
    p=Path(path); m=json.loads((p/"CHECKPOINT.json").read_text())
    if m["signature"]!=signature or m["schema"]!=SCHEMA:raise ValueError("checkpoint input identity")
    if m["sha256"]!=_digest({k:v for k,v in m.items() if k!="sha256"}):raise ValueError("checkpoint manifest hash")
    parts=[]; seq=0
    for r in m["shards"]:
        a,b=r["range"]
        if a!=seq or a>=b:raise ValueError("checkpoint coverage")
        seq=b
        if a>=hi or b<=lo:continue
        f=p/r["file"]
        if sha256_file(f)!=r["sha256"]:raise ValueError("checkpoint shard hash")
        with np.load(f,allow_pickle=False) as z:
            start,end=max(a,lo),min(b,hi);sl=slice(start-a,end-a)
            np.testing.assert_array_equal(z["ids"][sl],ids[start-lo:end-lo])
            parts.append(z["fractions"][sl])
    if seq!=m["rows"] or not parts:raise ValueError("checkpoint coverage")
    result=np.concatenate(parts)
    if len(result)!=len(ids):raise ValueError("checkpoint local coverage")
    return result,m["history"],m["iteration"]


def _commit(comm,out,signature,lo,hi,ids,T,nh,f,ne,code,lossq,losse,history,iteration,rows):
    def write():
        p=out/f"rank-{comm.rank:06d}.npz"
        _write_npz(p,dict(ids=ids,temperature_K=T,hydrogen_density_cm3=nh,fractions=f,electron_density_cm3=ne,rate_code=code,absorbed_photons_per_cm2_s=lossq,absorbed_energy_erg_cm2_s=losse))
        return dict(range=[lo,hi],file=p.name,sha256=sha256_file(p))
    receipt=_collect(comm,write)
    allr=comm.gather(receipt,root=0)
    def finish():
        if comm.rank==0:
            m=dict(schema=SCHEMA,signature=signature,iteration=iteration,history=history,shards=allr,rows=rows)
            m["sha256"]=_digest(m);_atomic_json(out/"CHECKPOINT.json",m)
    _collect(comm,finish)


def solve_tube(comm, path, solver, sigma, adjacent, jumps, photons, energy, out, *,
               identity, damping=.7,tolerance=1e-8,max_iterations=256,
               group_tile=64, resume=None, stop_after=None, max_work_bytes=128*1024**2):
    ids,a,b,T,nh=validate_path(*path)
    s,g,j,q,e=spectral_contract(solver,sigma,adjacent,jumps,photons,energy)
    n=len(ids);ns=solver.ns;nj=len(solver.jumps)
    if (not 0<damping<=1 or not 0<tolerance<=1e-6 or not 0<group_tile<=16384
            or not 1<=max_iterations<=10000 or (stop_after is not None and not 1<=stop_after<=max_iterations)
            or not 1<=comm.size<=n):
        raise ValueError("iteration controls")
    bounds=np.arange(comm.size+1)*n//comm.size
    lo,hi=map(int,bounds[comm.rank:comm.rank+2]);sl=slice(lo,hi)
    sig=_hash_arrays(SCHEMA,ids,a,b,T,nh,s,g,j,q,e,solver.identity,identity,damping,tolerance)
    if len(set(comm.allgather(sig)))!=1:raise ValueError("rank input identity")
    # Small path geometry replicated, never global state. Local populations,
    # local column vectors, tiled spectral scratch, and frozen kernels.
    estimate=solver.estimated_bytes+4*(s.nbytes+g.nbytes+j.nbytes)+(hi-lo)*(ns*64+nj*16+group_tile*96)+len(q)*64
    if max(comm.allgather(estimate))>max_work_bytes:raise MemoryError("tube memory budget")
    if np.any(T<solver.table.temperature_K[0]) or np.any(T>solver.table.temperature_K[-1]):
        raise ValueError("unsupported tube temperature: no attenuation through unknown state; this pilot requires table support")
    local_ids,tt,hh=ids[sl],T[sl],nh[sl];ds=(b-a)[sl]
    ab=np.repeat(solver.ab,np.diff(solver.table.layout.offsets))
    charge=ab*np.concatenate([np.arange(z+1) for z in solver.table.layout.atomic_numbers])
    out=Path(out)
    def mkdir():
        if comm.rank==0:out.mkdir(parents=True,exist_ok=False)
    _collect(comm,mkdir)
    def batch(gamma,jump):
        fs=[];codes=[]
        for x in range(0,len(tt),solver.batch_rows):
            y=slice(x,x+solver.batch_rows)
            r=solver.solve(local_ids[y],tt[y],hh[y],gamma[y],jump[y],np.ones(len(tt[y]),bool))
            if np.any(r["reason"]):raise ValueError("unsupported equilibrium in material path")
            fs.append(r["fractions"]);codes.append(r["rate_code"])
        return np.concatenate(fs),np.concatenate(codes)
    def independent(f,photo,jump):
        ne=hh*(f@charge);err=0.
        for x in range(0,len(tt),solver.batch_rows):
            y=slice(x,x+solver.batch_rows)
            c,r=solver.table.evaluate_balance(tt[y])
            state=PlasmaState(solver.table.layout,tt[y],hh[y],solver.ab,f[y])
            residual=reaction_residual(state,ne[y],c,r,photo[y],solver.jumps,jump[y],(),np.empty((len(tt[y]),0)))
            err=max(err,float(np.max(residual)))
        return ne,err
    started=time.perf_counter()
    if resume:
        f,history,iteration=_collect(comm,lambda:_read_checkpoint(resume,sig,local_ids,lo,hi))
        if len(set(comm.allgather(_digest(history))))!=1:raise ValueError("checkpoint history")
    else:
        f,_=_collect(comm,lambda:batch(np.broadcast_to(g@q,(len(tt),ns)),np.broadcast_to(j@q,(len(tt),nj))))
        history=[];iteration=0
    if iteration>=max_iterations:raise ValueError("restart iteration budget")
    replay=bool(resume)
    status="NONCONVERGED"
    code=np.zeros((len(tt),len(solver.ab)),np.uint8)
    while iteration<max_iterations:
        cells=hh[:,None]*f*ab*ds[:,None]
        before,total=_prefix(comm,cells)
        def transport():
            photo=np.zeros((len(tt),ns));jump=np.zeros((len(tt),nj));pq=np.zeros(len(q));pe=pq.copy()
            local_lossq=np.zeros(len(tt));local_losse=local_lossq.copy()
            for u in range(0,len(q),group_tile):
                v=slice(u,u+group_tile)
                flux,lq,le,oq,oe,tm=field_tile(before,cells,s[:,v],q[v],e[v])
                photo+=flux@g[:,v].T;jump+=flux@j[:,v].T
                pq[v]=lq.sum(axis=0);pe[v]=le.sum(axis=0)
                local_lossq+=lq.sum(axis=1);local_losse+=le.sum(axis=1)
            return photo,jump,pq,pe,local_lossq,local_losse
        photo,jump,pq,pe,lossq,losse=_collect(comm,transport)
        aq=comm.allreduce(pq);ae=comm.allreduce(pe)
        exitatt,tau=attenuation(total[None,:],s);exitatt=exitatt[0];tau=tau[0]
        oq=q*exitatt;oe=e*exitatt
        errq=float(np.max(np.divide(abs(oq+aq-q),q,out=np.zeros_like(q),where=q>0)))
        erre=float(np.max(np.divide(abs(oe+ae-e),e,out=np.zeros_like(e),where=e>0)))
        if not np.isfinite([errq,erre]).all() or max(errq,erre)>2e-12:raise ValueError("ray photon/energy closure")
        candidate,code=_collect(comm,lambda:batch(photo,jump))
        ne,res=_collect(comm,lambda:independent(f,photo,jump))
        step=float(np.max(abs(candidate-f)))
        global_step=max(comm.allgather(step));global_res=max(comm.allgather(res))
        norm=max(float(np.max(abs(f[:,x:y].sum(1)-1))) for x,y in zip(solver.table.layout.offsets[:-1],solver.table.layout.offsets[1:]))
        global_norm=max(comm.allgather(norm))
        if global_norm>2e-12:raise ValueError("normalization")
        if not replay:iteration+=1
        entry=dict(iteration=iteration,max_fixed_point_defect=global_step,max_independent_stationarity=global_res,
                            max_normalization=global_norm,max_photon_closure=errq,max_energy_closure=erre,
                            max_tau=float(tau.max()),absorbed_photons_per_cm2_s=float(aq.sum()),
                            absorbed_energy_erg_cm2_s=float(ae.sum()))
        if replay:
            # Re-audit the saved iterate without double-counting its step.
            for k in ("max_fixed_point_defect","max_independent_stationarity","max_tau"):
                if not math.isclose(entry[k],history[-1][k],rel_tol=2e-8,abs_tol=2e-12):raise ValueError("restart audit mismatch")
            replay=False
        else:history.append(entry)
        if global_step<=tolerance and global_res<=tolerance:
            status="CONVERGED";break
        if stop_after is not None and iteration>=stop_after:
            status="PAUSED";break
        if iteration==max_iterations:break
        f=(1-damping)*f+damping*candidate
    # Checkpoint saves the EXACT audited iterate; resume repeats its audit
    # once, then continues, without silently accepting a stale field.
    _commit(comm,out,sig,lo,hi,local_ids,tt,hh,f,ne,code,lossq,losse,history,iteration,n)
    import resource
    elapsed=max(comm.allgather(time.perf_counter()-started))
    rss=max(comm.allgather(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    report=dict(status=status,signature=sig,identity=identity,rows=n,ranks=comm.size,threads=solver.actual_threads,
                group_tile=group_tile,groups=len(q),iteration=iteration,history=history,seconds=elapsed,
                peak_rank_rss_kib=rss,max_estimated_work_bytes=max(comm.allgather(estimate)),
                scope="fixed-T constant-area ray tube, prescribed boundary, no global 3D deposition",
                photon_incident=float(q.sum()),energy_incident=float(e.sum()),
                photon_out=float(oq.sum()),energy_out=float(oe.sum()),photon_absorbed=float(aq.sum()),energy_absorbed=float(ae.sum()))
    def finish():
        if comm.rank==0:_atomic_json(out/"REPORT.json",report)
    _collect(comm,finish)
    return report
