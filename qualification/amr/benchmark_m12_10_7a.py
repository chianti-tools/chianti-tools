#!/usr/bin/env python3
"""Matched M12.10.7 vs fused direct transport plus branch rates (not whole application)."""
import argparse,hashlib,json,time,resource,os
from pathlib import Path
import numpy as np
from mpi4py import MPI
from benchmark_m12_10_7 import ROOT,fixture,bhw,digest
from chianti_tools.rt.amr_native import build_ray_cache, SparseOpacity, iter_transport,actual_threads
from chianti_tools.rt.amr_fused import FusedTransport
from chianti_tools.rt.bhw_bound_free import PreparedBoundFreeBranches
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.state import RadiationField

def main(comm):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workload',choices=('fixture','bhw'),default='fixture')
    p.add_argument('--mode',choices=('strong','weak'),default='strong')
    p.add_argument('--rays',type=int,default=4096);p.add_argument('--threads',type=int,default=1)
    p.add_argument('--repeat',type=int,default=3);p.add_argument('--batch',type=int,default=128)
    p.add_argument('--library',type=Path,required=True);p.add_argument('--atomic-root',type=Path,default=ROOT/'atomic')
    p.add_argument('--out-dir',type=Path,required=True);p.add_argument('--reference',type=Path)
    for k in ('inputs','emission-reference','bound-free-run'):p.add_argument('--'+k,type=Path)
    a=p.parse_args()
    if min(a.rays,a.threads,a.repeat,a.batch)<1:raise ValueError('positive controls')
    if a.workload=='bhw' and not all((a.inputs,a.emission_reference,a.bound_free_run)):raise ValueError('BHW inputs required')
    for path in (a.inputs,a.emission_reference,a.bound_free_run,a.atomic_root):
        if path is not None and (a.out_dir.resolve().is_relative_to(path.resolve()) or path.resolve().is_relative_to(a.out_dir.resolve())):raise ValueError('independent output')
    if actual_threads(a.threads,a.library)!=a.threads:raise ValueError('OpenMP team mismatch')
    n=a.rays*(comm.size if a.mode=='weak' else 1)
    loc,lo,hi,o,points,d,sigma,src=(fixture if a.workload=='fixture' else bhw)(a,n)
    prep=PreparedBoundFreeBranches(a.atomic_root,WARM_LAYOUT,EnergyGrid(src.grid.edges_eV),library=a.library,allow_missing_auger_single=True)
    np.testing.assert_array_equal(prep.grid.edges_eV,src.grid.edges_eV)
    branch=prep.branches
    bs=np.concatenate((branch.adjacent_sigma_cm2,branch.jump_sigma_cm2))
    identity=digest(loc,lo,hi,o,points,d,sigma,bs,src.grid.edges_eV,src.photon_rate_s,src.luminosity_erg_s)
    if len(set(comm.allgather(identity)))!=1:raise ValueError('input identity')
    ix=np.arange(comm.rank,n,comm.size);pts=points[ix];del points
    area=4*np.pi*np.sum((pts-o)**2,axis=1)
    def timed(fn):
        comm.Barrier();t=time.perf_counter();v=fn();dt=time.perf_counter()-t
        return v,comm.allreduce(dt,op=MPI.MAX)
    cache,cache_time=timed(lambda:build_ray_cache(loc,lo,hi,o,pts,len(d),library=a.library,threads=a.threads))
    sparse=SparseOpacity.from_dense(sigma)
    fused,prepare_time=timed(lambda:FusedTransport(cache,sigma,bs,src,area,library=a.library,threads=a.threads,batch_size=a.batch))
    if fused.batch_size!=a.batch:raise ValueError('matched batch required')
    def reference():
        for sl,col,tau in iter_transport(cache,d,sparse,library=a.library,threads=a.threads,batch_size=a.batch):
            def moment(incident):
                escaped=incident[None,:]*np.exp(-tau)
                thick=(tau>700)&(incident[None,:]>0)
                logs=np.log(incident,where=incident>0,out=np.zeros_like(incident))
                escaped[thick]=np.exp((logs[None,:]-tau)[thick])
                return escaped/area[sl,None]
            q=moment(src.photon_rate_s);e=moment(src.luminosity_erg_s)
            # Branch rates use photons alone. Extremely extinct groups can
            # have a subnormal photon or energy moment; do not divide them.
            adj,jump=branch.rates(RadiationField(src.grid.edges_eV,q),threads=a.threads,library=a.library)
            yield sl,np.concatenate((adj,jump),axis=1)
    err=closure=0.;hashes=[]
    for (sl,r),(sl2,v,c,_) in zip(reference(),fused.iter_batches(d)):
        if sl!=sl2:raise ValueError('batch ownership')
        err=max(err,float(np.max(abs(r-v)/np.maximum(abs(r),1e-300),initial=0)))
        closure=max(closure,float(c.max(initial=0)));hashes.extend(hashlib.sha256(x.tobytes()).digest() for x in v)
    if len(hashes)!=len(ix) or err>2e-10 or closure>2e-12:raise ValueError(('parity',err,closure))
    def consume(it):
        for _ in it:pass
    times={'m12_10_7':[],'fused_rates_only':[]}
    for k in range(a.repeat):
        for key,fn in ((('m12_10_7',reference),('fused_rates_only',lambda:fused.iter_batches(d))) if k%2==0 else (('fused_rates_only',lambda:fused.iter_batches(d)),('m12_10_7',reference))):
            _,dt=timed(lambda:consume(fn()));times[key].append(dt)
    # Baseline visible arrays, not Python/RSS allocator or native scratch estimate.
    old_batch=8*a.batch*(len(sigma)+4*len(src.photon_rate_s)+len(bs))
    gather=comm.gather((ix,hashes,err,closure,fused.owned_bytes,fused.batch_output_bytes,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),root=0)
    if comm.rank:return
    buf=np.empty(n,dtype='S32')
    for i,h,*_ in gather:buf[i]=h
    sig=hashlib.sha256(buf.tobytes()).hexdigest()
    if a.reference:
        ref=json.loads(a.reference.read_text())
        if ref['workload_sha256']!=identity or ref['native_rate_sha256']!=sig:raise ValueError('matched workload or rank invariant digest')
    median={k:float(np.median(v)) for k,v in times.items()}
    report=dict(status='PASS_FUSED_PARITY',workload=a.workload,mode=a.mode,ranks=comm.size,threads=a.threads,rays=n,groups=len(src.photon_rate_s),branches=len(bs),batch=a.batch,
        workload_sha256=identity,native_rate_sha256=sig,reference_verified=bool(a.reference),max_relative_rate_error=max(x[2] for x in gather),max_closure=max(x[3] for x in gather),
        cache_seconds=cache_time,fused_prepare_seconds=prepare_time,times_seconds=times,median_seconds=median,speedup=median['m12_10_7']/median['fused_rates_only'],
        reference_visible_batch_bytes_estimate=old_batch,fused_output_batch_bytes=max(x[5] for x in gather),fused_persistent_owned_bytes=max(x[4] for x in gather),
        combined_process_peak_rss_KiB=max(x[6] for x in gather),scope='matched transport and branch rates; excludes atomic prep and PIE/emission; shared-process RSS not comparative')
    a.out_dir.mkdir(parents=True,exist_ok=False);(a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report),flush=True)
if __name__=='__main__':
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback;traceback.print_exc();MPI.COMM_WORLD.Abort(1)
