"""M12.11.3 bounded rank-local fixed-hydro-T 10-element equilibrium.

No new atomic fits, attenuation feedback, CX, FS10 or temperature solve.
PreparedBalance / PreparedResidual and the existing equilibrium ABI are
reused. Unsupported cells remain explicit NaNs, never neutral/zero fill.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import operator
from pathlib import Path
import tempfile
import time

import numpy as np

from .cooling_table import WARM_LAYOUT
from .electron_rates import ElectronRateTable
from .amr_fused import PreparedBalance, PreparedResidual
from .equilibrium import solve_equilibrium
from .coupled import reaction_residual
from .amr_ownership import (iter_owned_chunks, open_catalog, _atomic_json,
                            _digest, sha256_file, memory_model)
from .native import native_rt_status

SCHEMA="m12113-fixed-state-v1"
RATE_OUTSIDE=1
RADIATION_UNKNOWN=2
UNKNOWN_CODE=255
CODE_LABELS={0:"supplied table in domain",1:"accepted metal endpoint coefficients",
             2:"accepted metal D5e6e analytic",3:"accepted metal D5e6e endpoint coefficients",
             4:"accepted metal legacy bridge",5:"inherited HHeO extended provider",
             255:"unsupported/unknown"}


def _positive(x,name):
    if isinstance(x,(bool,np.bool_)):raise ValueError(name)
    x=operator.index(x)
    if x<=0:raise ValueError(name)
    return x


def table_digest(table):
    h=hashlib.sha256(_digest([table.layout.atomic_numbers,table.provenance]).encode())
    for a in (table.temperature_K,table.collisional_cm3_s,table.rr_cm3_s,
              table.dr_cm3_s,table.total_recombination_cm3_s):
        if a is None:h.update(b"none")
        else:
            a=np.asarray(a,dtype="<f8",order="C")
            h.update(str(a.shape).encode());h.update(a.tobytes())
    return h.hexdigest()


class BatchedEquilibrium:
    def __init__(self,table,abundance,jumps,*,library,threads=1,batch_rows=128,
                 max_work_bytes=128*1024**2,extension=None,extension_identity=None,
                 check_reference=True):
        if not isinstance(table,ElectronRateTable) or table.layout!=WARM_LAYOUT:
            raise ValueError("required full ten-element layout")
        self.table=table;self.ab=np.array(abundance,float,copy=True)
        if self.ab.shape!=(10,) or not np.isfinite(self.ab).all() or np.any(self.ab<0) or self.ab[0]!=1:
            raise ValueError("ten-element abundance")
        self.jumps=tuple(tuple(x) for x in jumps)
        for z,q,u in self.jumps:
            if z not in WARM_LAYOUT.atomic_numbers or not 0<=q<u-1<z:raise ValueError("jump identity")
        if len(set(self.jumps))!=len(self.jumps):raise ValueError("duplicate jump")
        self.batch_rows=_positive(batch_rows,"batch_rows")
        self.threads=_positive(threads,"threads")
        self.max_work_bytes=_positive(max_work_bytes,"max_work_bytes")
        self.library=library;self.extension=extension;self.check_reference=bool(check_reference)
        if (extension is None)!=(extension_identity is None):
            raise ValueError("extension must have explicit provenance identity")
        status=native_rt_status(library)
        if not status.get("available"):raise RuntimeError("native RT library unavailable")
        from .amr_native import actual_threads
        self.actual_threads=actual_threads(threads,library)
        if self.actual_threads!=threads:raise RuntimeError("requested native thread count unavailable")
        self.openmp=status["openmp"]
        self.identity=dict(schema=SCHEMA,rate_sha256=table_digest(table),
                           abundance=self.ab.tolist(),jumps=self.jumps,extension=extension_identity,
                           native_abi=status["library_sha256"])
        self.ns=table.layout.nstages
        # Preflight before creating prepared table copies. Conservative Python,
        # long-double residual and native workspace allowance; not RSS hard cap.
        table_bytes=8*len(table.temperature_K)*(8*self.ns+2)
        self.estimated_bytes=(32*1024**2+table_bytes+self.batch_rows*(self.ns*256+len(self.jumps)*64)
                              +self.threads*(self.ns+10)*128)
        if self.estimated_bytes>self.max_work_bytes:raise MemoryError("equilibrium work budget")
        self.balance=PreparedBalance(table,library=library,threads=threads)
        self.residual=PreparedResidual(table.layout,self.jumps,library=library,threads=threads)

    def solve(self,ids,T,nh,photo,jump,radiation_supported):
        """One bounded cell batch. Supplied photo/jump rates are frequencies s^-1."""
        ids=np.asarray(ids);T=np.asarray(T,float);nh=np.asarray(nh,float)
        photo=np.asarray(photo,float);jump=np.asarray(jump,float)
        ok=np.asarray(radiation_supported)
        n=len(ids)
        if (ids.shape!=(n,) or ids.dtype.kind not in "iu" or len(np.unique(ids))!=n or np.any(ids<0)
                or not 0<n<=self.batch_rows or T.shape!=(n,) or nh.shape!=(n,)
                or photo.shape!=(n,self.ns) or jump.shape!=(n,len(self.jumps))
                or ok.shape!=(n,) or ok.dtype.kind!="b"
                or not np.isfinite(T).all() or not np.isfinite(nh).all()
                or np.any(T<=0) or np.any(nh<=0)):
            raise ValueError("owned state identity/dimensions/hydro")
        if not np.isfinite(photo[ok]).all() or not np.isfinite(jump[ok]).all() or np.any(photo[ok]<0) or np.any(jump[ok]<0):
            raise ValueError("invalid supported radiation")
        outside=(T<self.table.temperature_K[0])|(T>self.table.temperature_K[-1])
        reason=np.zeros(n,np.uint8);reason[~ok]|=RADIATION_UNKNOWN
        if self.extension is None:reason[outside]|=RATE_OUTSIDE
        f=np.full((n,self.ns),np.nan);ne=np.full(n,np.nan)
        codes=np.full((n,10),UNKNOWN_CODE,np.uint8)
        charge=np.full(n,np.nan);station=np.full(n,np.nan);norm=np.full(n,np.nan)
        rate_error=0.;reference_residual_error=0.
        for extended in (False,True):
            ii=np.flatnonzero((reason==0)&(outside==extended))
            if not len(ii):continue
            tt=T[ii]
            if extended:
                # Accepted provider returns effective coefficients and
                # element-level support codes evaluated at *actual T*.
                c,r,code=self.extension(tt)
                c=np.asarray(c,float);r=np.asarray(r,float);code=np.asarray(code)
                if c.shape!=(len(ii),self.ns) or r.shape!=c.shape or code.shape!=(len(ii),10) or code.dtype.kind not in "iu" or np.any((code<1)|(code>5)):
                    raise ValueError("extension coefficient/support contract")
            else:
                c,r=self.balance.evaluate_balance(tt)
                code=np.zeros((len(ii),10),np.uint8)
                if self.check_reference:
                    cr,rr=self.table.evaluate_balance(tt)
                    for a,b in ((c,cr),(r,rr)):
                        np.testing.assert_allclose(a,b,rtol=3e-12,atol=0)
                        rate_error=max(rate_error,float(np.max(np.divide(abs(a-b),abs(b),out=np.zeros_like(a),where=b!=0))))
            eq=solve_equilibrium(self.table.layout,tt,nh[ii],self.ab,c,r,
                photoionization_s=photo[ii],upward_jumps=self.jumps,
                jump_rates_s=jump[ii] if self.jumps else None,library=self.library,
                threads=self.threads,tolerance=1e-13)
            ff,nn=eq.state.fractions,eq.electron_density_cm3
            re=self.residual.evaluate(ff,nn,c,r,photo[ii],jump[ii])
            if self.check_reference:
                independent=reaction_residual(eq.state,nn,c,r,photo[ii],self.jumps,jump[ii],(),np.empty((len(ii),0)))
                reference_residual_error=max(reference_residual_error,float(np.max(abs(re-independent))))
                if np.any(independent>1e-9) or np.any(abs(re-independent)>2e-12):
                    raise ValueError("independent reaction residual")
            ec=np.column_stack([ff[:,a:b].sum(1) for a,b in zip(self.table.layout.offsets[:-1],self.table.layout.offsets[1:])])
            nr=np.max(abs(ec-1),axis=1)
            q=self.ab.repeat(np.diff(self.table.layout.offsets))*np.concatenate([np.arange(z+1) for z in self.table.layout.atomic_numbers])
            expected=nh[ii]*(ff@q)
            ce=np.divide(abs(nn-expected),np.maximum(nn,expected),out=np.zeros_like(nn),where=np.maximum(nn,expected)>0)
            if np.any(nr>2e-12) or np.any(ce>2e-10) or np.any(re>1e-9):
                raise ValueError("normalization, charge or stationarity gate")
            f[ii]=ff;ne[ii]=nn;codes[ii]=code;charge[ii]=ce;station[ii]=re;norm[ii]=nr
        return dict(ids=ids.copy(),temperature_K=T.copy(),hydrogen_density_cm3=nh.copy(),
                    fractions=f,electron_density_cm3=ne,reason=reason,rate_code=codes,
                    relative_charge_error=charge,stationarity_residual=station,normalization_error=norm,
                    prepared_rate_error=rate_error,independent_residual_difference=reference_residual_error)


def accepted_extension(atomic,table,abundance):
    """Explicit adapter to frozen M12.10.4 per-temperature policy, no new fits."""
    from .bhw_bound_free import prepare_rates,LAYOUT
    def evaluate(T):
        rt,code=prepare_rates(atomic,T,table,abundance)
        c,r=rt.evaluate_balance(T)
        # Original code 0 includes inherited HHeO extension. Keep it
        # distinguishable from the in-domain frozen rate table.
        code=np.array(code,copy=True)
        for z in LAYOUT.atomic_numbers:code[:,WARM_LAYOUT.atomic_numbers.index(z)]=5
        return c,r,code
    return evaluate


def _write_npz(path,arrays):
    fd,tmp=tempfile.mkstemp(dir=path.parent,prefix=".tmp-")
    try:
        with os.fdopen(fd,"wb") as f:
            np.savez(f,**arrays);f.flush();os.fsync(f.fileno())
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)


def _max(a):
    a=np.asarray(a)
    return float(np.max(a[np.isfinite(a)],initial=0.))


def run_catalog(comm,catalog,out,solver,provider,*,provider_identity):
    """Stream rank-local payloads to per-chunk population shards.

    provider(ids, rows) -> (ids, nH, photo, jumps, radiation support mask).
    The caller controls source model, composition and radiation support.
    New output only. Every chunk contains unsupported rows with NaN fields.
    No per-cell population gather; only small rank metrics are gathered.
    """
    rank,size=comm.rank,comm.size
    out=Path(out)
    msg=None
    if rank==0:
        try:
            meta=open_catalog(catalog)
            out.mkdir(parents=True,exist_ok=False)
            identity=dict(solver=solver.identity,provider=provider_identity,catalog=meta["database_sha256"])
            _atomic_json(out/"RUN.json",dict(identity=identity,sha256=_digest(identity),meta=meta))
            msg=dict(meta=meta,identity=identity)
        except Exception as e:msg=dict(error=repr(e))
    msg=comm.bcast(msg,root=0)
    if "error" in msg:raise ValueError(msg["error"])
    meta=msg["meta"];key=_digest(msg["identity"])
    if len(set(comm.allgather(_digest([solver.identity,provider_identity]))))!=1:
        raise ValueError("MPI solver/provider identity mismatch")
    # Account for one entire output chunk (112 fractions) plus owned raw rows.
    estimate=solver.estimated_bytes+meta["batch_rows"]*(solver.ns*24+512)
    if estimate>solver.max_work_bytes:raise MemoryError("owned chunk output budget")
    stats=dict(rank=rank,rows=0,solved=0,unknown=0,chunks=0,max_charge=0.,max_stationarity=0.,
               max_normalization=0.,max_rate_parity=0.,max_residual_parity=0.,unknown_rate=0,unknown_radiation=0,
               code_counts={str(i):[0]*10 for i in CODE_LABELS},estimated_work_bytes=estimate,
               min_temperature_K=None,max_temperature_K=None,
               volume_cm3=0.,solved_volume_cm3=0.,mass_g=0.,solved_mass_g=0.)
    started=time.perf_counter();error=None
    try:
        for chunk,ids,rows in iter_owned_chunks(catalog,meta,rank,size,max_work_bytes=solver.max_work_bytes):
            parts=[]
            for i in range(0,len(ids),solver.batch_rows):
                sl=slice(i,i+solver.batch_rows);gid=ids[sl];rr=rows[sl]
                rowids,nh,photo,jump,mask=provider(gid,rr)
                if not np.array_equal(rowids,gid):raise ValueError("provider row identity")
                x=solver.solve(gid,rr["temperature_K"],nh,photo,jump,mask)
                stats["max_rate_parity"]=max(stats["max_rate_parity"],x.pop("prepared_rate_error"))
                stats["max_residual_parity"]=max(stats["max_residual_parity"],x.pop("independent_residual_difference"))
                parts.append(x)
            a={k:np.concatenate([p[k] for p in parts],axis=0) for k in parts[0]}
            reason=a["reason"];code=a["rate_code"];T=a["temperature_K"]
            stats["rows"]+=len(ids);stats["chunks"]+=1
            stats["solved"]+=int(np.count_nonzero(reason==0));stats["unknown"]+=int(np.count_nonzero(reason))
            v=rows["source_volume_cm3"];mass=v*rows["density_g_cm3"]
            stats["volume_cm3"]+=math.fsum(v);stats["solved_volume_cm3"]+=math.fsum(v[reason==0])
            stats["mass_g"]+=math.fsum(mass);stats["solved_mass_g"]+=math.fsum(mass[reason==0])
            stats["unknown_rate"]+=int(np.count_nonzero(reason&RATE_OUTSIDE))
            stats["unknown_radiation"]+=int(np.count_nonzero(reason&RADIATION_UNKNOWN))
            for k in CODE_LABELS:
                stats["code_counts"][str(k)]=(np.asarray(stats["code_counts"][str(k)])+(code==k).sum(0)).tolist()
            for k,field in (("max_charge","relative_charge_error"),("max_stationarity","stationarity_residual"),("max_normalization","normalization_error")):
                stats[k]=max(stats[k],_max(a[field]))
            stats["min_temperature_K"]=min(stats["min_temperature_K"] or float(T.min()),float(T.min()))
            stats["max_temperature_K"]=max(stats["max_temperature_K"] or float(T.max()),float(T.max()))
            path=out/f"chunk-{chunk:012d}.npz"
            _write_npz(path,a)
            _atomic_json(path.with_suffix(".json"),dict(run=key,chunk=chunk,rows=len(ids),sha256=sha256_file(path)))
    except Exception as e:error=repr(e)
    stats["elapsed_s"]=time.perf_counter()-started
    try:
        import resource
        stats["peak_rss_kib"]=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    except ImportError:stats["peak_rss_kib"]=None
    allstats=comm.gather(dict(error=error,stats=stats),root=0)
    message=None
    if rank==0:
        try:
            if any(x["error"] for x in allstats):raise RuntimeError(str(allstats))
            reports=[x["stats"] for x in allstats]
            if sum(r["rows"] for r in reports)!=meta["rows"] or sum(r["chunks"] for r in reports)!=meta["chunks"]:
                raise ValueError("ownership closure")
            report=dict(status="COMPLETE",identity=msg["identity"],ranks=size,threads=solver.threads,
                        actual_threads=solver.actual_threads,openmp=solver.openmp,
                        batch_rows=solver.batch_rows,rows=meta["rows"],chunks=meta["chunks"],
                        rank_reports=reports,code_labels=CODE_LABELS,
                        wall_s=max(r["elapsed_s"] for r in reports),
                        logical_report_bytes=sum(len(json.dumps(r,separators=(",",":")).encode()) for r in reports),
                        solved=sum(r["solved"] for r in reports),unknown=sum(r["unknown"] for r in reports),
                        unknown_rate=sum(r["unknown_rate"] for r in reports),unknown_radiation=sum(r["unknown_radiation"] for r in reports),
                        max_charge=max(r["max_charge"] for r in reports),
                        max_stationarity=max(r["max_stationarity"] for r in reports),
                        max_normalization=max(r["max_normalization"] for r in reports),
                        max_rate_parity=max(r["max_rate_parity"] for r in reports),
                        max_residual_parity=max(r["max_residual_parity"] for r in reports),
                        volume_cm3=math.fsum(r["volume_cm3"] for r in reports),
                        solved_volume_cm3=math.fsum(r["solved_volume_cm3"] for r in reports),
                        mass_g=math.fsum(r["mass_g"] for r in reports),
                        solved_mass_g=math.fsum(r["solved_mass_g"] for r in reports))
            report["code_counts"]={str(k):np.sum([r["code_counts"][str(k)] for r in reports],axis=0).tolist() for k in CODE_LABELS}
            report["solved_volume_fraction"]=report["solved_volume_cm3"]/report["volume_cm3"]
            report["solved_mass_fraction"]=report["solved_mass_g"]/report["mass_g"]
            _atomic_json(out/"REPORT.json",report);message=dict(report=report)
        except Exception as e:message=dict(error=repr(e))
    message=comm.bcast(message,root=0)
    if "error" in message:raise RuntimeError(message["error"])
    return message["report"] if rank==0 else None


def compare_shards(a,b):
    """Independent bounded partition / output comparison; no old campaigns."""
    a,b=Path(a),Path(b)
    ar,br=[json.loads((p/"REPORT.json").read_text()) for p in (a,b)]
    if ar["identity"]!=br["identity"] or ar["status"]!=br["status"] or ar["status"]!="COMPLETE":
        raise ValueError("population run identity")
    maxf=maxne=0.;rows=0
    key=_digest(ar["identity"])
    for i in range(ar["chunks"]):
        paths=[p/f"chunk-{i:012d}.npz" for p in (a,b)]
        for p in paths:
            r=json.loads(p.with_suffix(".json").read_text())
            if r["run"]!=key or r["chunk"]!=i or r["sha256"]!=sha256_file(p):raise ValueError("shard receipt identity")
        with np.load(paths[0],allow_pickle=False) as x,np.load(paths[1],allow_pickle=False) as y:
            for k in ("ids","temperature_K","hydrogen_density_cm3","reason","rate_code"):
                np.testing.assert_array_equal(x[k],y[k])
            for k in ("fractions","electron_density_cm3"):
                np.testing.assert_allclose(x[k],y[k],rtol=3e-11,atol=1e-300,equal_nan=True)
            maxf=max(maxf,_max(abs(x["fractions"]-y["fractions"])))
            ne=x["electron_density_cm3"];yn=y["electron_density_cm3"]
            maxne=max(maxne,_max(np.divide(abs(ne-yn),np.maximum(ne,yn),out=np.zeros_like(ne),where=np.maximum(ne,yn)>0)))
            rows+=len(ne)
    if rows!=ar["rows"]:raise ValueError("shard cover")
    return dict(status="PASS",rows=rows,ranks=[ar["ranks"],br["ranks"]],threads=[ar["threads"],br["threads"]],
                max_absolute_fraction_difference=maxf,max_relative_ne_difference=maxne,
                exact_identity_support_parity=True)
