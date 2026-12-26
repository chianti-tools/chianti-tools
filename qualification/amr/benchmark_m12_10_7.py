#!/usr/bin/env python3
"""Matched strong/weak aligned-ray benchmark; native vs frozen NumPy path.

BHW uses fixed accepted emission centers and shielding populations exactly.
Fixture uses a heterogeneous mixed-level mesh and actual ten-element opacity.
No atomic solve or requalification; timings exclude data preparation and
numerical checks, report cache build separately. No spectral cubes gathered.
"""
import argparse,hashlib,json,resource,sys,time,platform,os
from pathlib import Path
import numpy as np
from mpi4py import MPI
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'examples/bhw_uniform64'))
from prepare_inputs import sha,verify_inputs
from chianti_tools.rt.amr_native import build_ray_cache,SparseOpacity,iter_transport,locator_for_mesh,actual_threads
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.bhw_coarsen import Domain,PC
from chianti_tools.rt.bhw_adaptive_shielding import ray_columns,dyadic_mesh,row_locator,ion_density
from chianti_tools.rt.bhw_bound_free import PreparedBoundFreeBranches
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.native import native_rt_status

def fixture(a,count):
    # Split a deterministic subset of 8^3 cells to side 16; then split a
    # subset of those into side 32. Same geometry for all rank/thread runs.
    root=np.indices((8,8,8)).reshape(3,-1).T
    fine=np.indices((2,2,2)).reshape(3,-1).T
    flag=np.arange(len(root))%4==0;child=(root[flag,None,:]*2+fine).reshape(-1,3)
    flag2=np.arange(len(child))%8==0;grand=(child[flag2,None,:]*2+fine).reshape(-1,3)
    levels=np.r_[np.zeros((~flag).sum(),int),np.ones((~flag2).sum(),int),np.full(len(grand),2,int)]
    mesh=LeafMesh([-1e20]*3,[1e20]*3,[8]*3,levels,np.r_[root[~flag],child[~flag2],grand])
    prep=PreparedBoundFreeBranches(a.atomic_root,WARM_LAYOUT,EnergyGrid.logarithmic(13.6,13600,512),library=a.library,allow_missing_auger_single=True)
    rng=np.random.default_rng(12107);ab=np.array([1,.1,3e-4,1e-4,5e-4,1e-4,3e-5,3e-5,1e-5,3e-5])
    f=rng.random((mesh.nleaf,WARM_LAYOUT.nstages))
    for l,r in zip(WARM_LAYOUT.offsets[:-1],WARM_LAYOUT.offsets[1:]):f[:,l:r]/=f[:,l:r].sum(1)[:,None]
    st=PlasmaState(WARM_LAYOUT,np.full(mesh.nleaf,1e5),10**rng.uniform(-2,2,mesh.nleaf),ab,f)
    pts=mesh.domain_left_cm+(mesh.domain_right_cm-mesh.domain_left_cm)*rng.random((count,3))
    src=prep.grid.bin(SED.from_shape(ROOT/'examples/sed/pg1211_spectrum.dat',format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45))
    return locator_for_mesh(mesh),mesh.domain_left_cm,mesh.domain_right_cm,np.array([0.,0.,0.]),pts,ion_density(st),prep.energy.opacity.sigma_cm2,src

def domain_from(f,g):
    # Same mapping as the frozen Uniform64 driver, without importing run.py:
    # its one-thread MPI policy is intentionally incompatible with hybrid runs.
    d=f["geometry"];s=g["source"]
    return Domain(d["domain_left_cm"],d["domain_right_cm"],np.array(s["position_pc"])*PC,
                  s["inner_radius_pc"]*PC,f["composition"]["mass_per_hydrogen_g"],
                  f["metadata"]["assumptions"]["gamma"])

def bhw(a,count):
    bf=a.bound_free_run;em=a.emission_reference
    read=lambda p:json.loads(p.read_text())
    r=read(bf/'REPORT.json');ident=r['identity']
    frozen=ROOT/'frozen-references/v0.6.10-M12.10.4/m12_10_4-ten-element/REPORT.json'
    if sha(bf/'REPORT.json')!=sha(frozen) or sha(bf/'final/state.npz')!=r['state_sha256'] or sha(bf/'diagnostics.npz')!=r['diagnostics_sha256'] or sha(em/'geometry.npz')!=ident['emission_geometry_sha256'] or sha(em/'REPORT.json')!=ident['emission_report_sha256'] or verify_inputs(a.inputs)!=ident['input_manifest']:
        raise ValueError("frozen BHW receipt mismatch")
    mf=a.atomic_root/'RESTORED-DATA-SHA256.json'
    from prepare_inputs import manifest
    if sha(mf)!=manifest()['restored_manifest_sha256'] or not all(sha(a.atomic_root/k)==v['sha256'] for k,v in read(mf)['files'].items()):raise ValueError('restored data identity')
    dom=domain_from(read(a.inputs/'prepared.json'),read(a.inputs/'illumination.json'))
    with np.load(em/'geometry.npz',allow_pickle=False) as z:
        side,ids,q,nuclear=[z[k] for k in ('side','ids','phase_moments','nuclear_excluded')]
    with np.load(bf/'final/state.npz',allow_pickle=False) as z:
        ss,si,T,nh,f=[z[k] for k in ('side','ids','temperature_K','hydrogen_density_cm3','fractions')]
    with np.load(bf/'diagnostics.npz',allow_pickle=False) as z:edges=z['energy_edges_eV']
    b=read(a.inputs/'rate_report.json')['layout']
    st=PlasmaState(WARM_LAYOUT,T,nh,b['abundance_per_H'],f)
    use=np.flatnonzero((q[:,1,0]>0)&~nuclear)
    if count>len(use):raise ValueError(f'requested {count} rays but only {len(use)} eligible warm cells')
    take=np.random.default_rng(12107).permutation(use)[:count]
    cent=np.empty((count,3))
    for n in np.unique(side[take]):
        k=side[take]==n;cent[k]=dom.center(ids[take[k]],int(n))
    prep=PreparedBoundFreeBranches(a.atomic_root,WARM_LAYOUT,EnergyGrid(edges),library=a.library,allow_missing_auger_single=True)
    np.testing.assert_array_equal(prep.grid.edges_eV,edges)
    sedpath=ROOT/'examples/sed/pg1211_spectrum.dat'
    if sha(sedpath)!=ident['sed_sha256']:raise ValueError('SED identity')
    src=prep.grid.bin(SED.from_shape(sedpath,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45))
    return row_locator(ss,si,int(ss.max())),dom.left,dom.right,dom.source,cent,ion_density(st),prep.energy.opacity.sigma_cm2,src

def digest(*items):
    h=hashlib.sha256()
    for x in items:
        x=np.ascontiguousarray(x);h.update(str((x.shape,x.dtype.str)).encode());h.update(x.tobytes())
    return h.hexdigest()

def main(comm):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--workload',choices=('fixture','bhw'),default='fixture')
    p.add_argument('--mode',choices=('strong','weak'),default='strong')
    p.add_argument('--rays',type=int,default=4096,help='total in strong; per MPI rank in weak (threads fixed in weak series)')
    p.add_argument('--threads',type=int,default=1);p.add_argument('--repeat',type=int,default=3)
    p.add_argument('--batch',type=int,default=128)
    p.add_argument('--library',type=Path,required=True);p.add_argument('--atomic-root',type=Path,default=ROOT/'atomic')
    p.add_argument('--out-dir',type=Path,required=True)
    for k in ('inputs','emission-reference','bound-free-run'):p.add_argument('--'+k,type=Path)
    p.add_argument('--reference',type=Path,help='serial strong benchmark REPORT.json, same workload')
    a=p.parse_args()
    if min(a.rays,a.threads,a.repeat,a.batch)<1 or a.threads>1024:raise ValueError('positive controls')
    if a.workload=='bhw' and not all((a.inputs,a.emission_reference,a.bound_free_run)):raise ValueError('BHW input directories required')
    for path in (a.inputs,a.emission_reference,a.bound_free_run,a.atomic_root):
        if path is not None and (a.out_dir.resolve().is_relative_to(path.resolve()) or path.resolve().is_relative_to(a.out_dir.resolve())):raise ValueError('independent output')
    count=a.rays*(comm.size if a.mode=='weak' else 1)
    team=actual_threads(a.threads,a.library)
    if team!=a.threads:raise ValueError(f"requested {a.threads} OpenMP threads, obtained {team}")
    affinity=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else None
    # Preparation replicated (not included in transport timings).
    setup=time.perf_counter()
    loc,lo,hi,o,points,d,sigma,src=(fixture if a.workload=='fixture' else bhw)(a,count)
    workload_sha=digest(loc,lo,hi,o,points,d,sigma,src.grid.edges_eV,src.photon_rate_s,src.luminosity_erg_s)
    if len(set(comm.allgather(workload_sha)))!=1:raise ValueError('rank data mismatch')
    ix=np.arange(comm.rank,count,comm.size);pts=points[ix];del points
    prepar=time.perf_counter()-setup
    def timed(fn):
        comm.Barrier();t=time.perf_counter();result=fn();elapsed=time.perf_counter()-t
        return result,comm.allreduce(elapsed,op=MPI.MAX)
    cache,cold=timed(lambda:build_ray_cache(loc,lo,hi,o,pts,len(d),library=a.library,threads=a.threads))
    sparse,compress=timed(lambda:SparseOpacity.from_dense(sigma))
    def native():
        return iter_transport(cache,d,sparse,library=a.library,threads=a.threads,batch_size=a.batch)
    # Parity includes exact zero cross sections, transmission and both
    # incident source moments; one digest per ray, no global spectral gather.
    err=np.zeros(4);hashes=[]
    for sl,col,tau in native():
        ref,e=ray_columns(loc,lo,hi,o,pts[sl],d,batch=a.batch)
        rt=ref@sigma
        def rel(x,y):return float(np.max(abs(x-y)/np.maximum(abs(y),1e-300),initial=0))
        err[0]=max(err[0],rel(col,ref));err[1]=max(err[1],rel(tau,rt))
        tr=np.exp(-tau);reference=np.exp(-rt)
        err[2]=max(err[2],float(np.max(abs(tr-reference),initial=0)))
        err[3]=max(err[3],float(np.max(abs(tr-np.expm1(-tau)-1),initial=0)))
        hashes.extend(hashlib.sha256(x.tobytes()).digest() for x in tau)
    for e,lim in zip(err,(2e-10,2e-10,2e-10,2e-12)):
        if e>lim:raise ValueError(f'parity gate: {err}')
    def ref_pass():
        for i in range(0,len(pts),a.batch):
            c,_=ray_columns(loc,lo,hi,o,pts[i:i+a.batch],d,batch=a.batch);t=c@sigma
    def native_pass():
        for _ in native():pass
    times={'numpy':[],'native':[]}
    for _ in range(a.repeat):
        _,t=timed(ref_pass);times['numpy'].append(t)
        _,t=timed(native_pass);times['native'].append(t)
    gather=comm.gather((ix,hashes,err,cache.segments,cache.nbytes,cache.max_length_error,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,prepar,team,affinity),root=0)
    if comm.rank:return
    buf=np.empty(count,dtype='S32')
    for i,h,*_ in gather:buf[i]=h
    # S32 includes embedded NUL; tobytes retains all 32 digest bytes.
    result_sha=hashlib.sha256(buf.tobytes()).hexdigest()
    med={k:float(np.median(v)) for k,v in times.items()}
    status=native_rt_status(a.library)
    report=dict(status='PASS_MATCHED_TRANSPORT',workload=a.workload,mode=a.mode,ranks=comm.size,threads=a.threads,rays=count,
        groups=sigma.shape[1],ions=sigma.shape[0],shield_leaves=len(d),locator_side=len(loc),workload_sha256=workload_sha,result_sha256=result_sha,
        segments=sum(x[3] for x in gather),geometry_bytes_total=sum(x[4] for x in gather),geometry_bytes_max_rank=max(x[4] for x in gather),
        sparse_bytes=sparse.nbytes,dense_opacity_bytes=sparse.dense_bytes,
        max_reference_density_gather_bytes=8*min(a.batch,max(len(x[0]) for x in gather))*(3*(len(loc)-1)+1)*sigma.shape[0],
        max_native_batch_output_bytes=8*min(a.batch,max(len(x[0]) for x in gather))*(sigma.shape[0]+sigma.shape[1]),
        observed_openmp_threads=[x[8] for x in gather],rank_affinity_cpu_counts=[x[9] for x in gather],
        nonzero_fraction=len(sparse.values)/sigma.size,
        max_ray_length_error=max(x[5] for x in gather),max_errors=np.max([x[2] for x in gather],axis=0).tolist(),
        preparation_seconds=max(x[7] for x in gather),geometry_seconds=cold,compression_seconds=compress,
        samples_seconds=times,median_seconds=med,warm_speedup_vs_numpy=med['numpy']/med['native'],
        cold_speedup_vs_numpy=med['numpy']/(med['native']+cold+compress),
        native_rays_per_second=count/med['native'],peak_rss_kib_max_rank=max(x[6] for x in gather),peak_rss_kib_sum_ranks=sum(x[6] for x in gather),
        native_library=status,platform=platform.platform(),python=platform.python_version(),omp_environment=os.environ.get('OMP_NUM_THREADS'),
        scope='matched fixed-state aligned ray traversal and spectral attenuation, not full PIE/application wall time; Linux ru_maxrss includes setup and both backends')
    if a.reference:
        base=json.loads(a.reference.read_text())
        if base['mode']!='strong' or a.mode!='strong' or base['workload_sha256']!=workload_sha or base['result_sha256']!=result_sha:raise ValueError('strong reference workload or deterministic digest mismatch')
        report['strong_speedup_vs_reference']=base['median_seconds']['native']/med['native']
        report['strong_efficiency']=report['strong_speedup_vs_reference']/(comm.size*a.threads/(base['ranks']*base['threads']))
    a.out_dir.mkdir(parents=True,exist_ok=False)
    (a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('PASS M12.10.7',a.workload,a.mode,comm.size,a.threads,count,json.dumps(med),flush=True)

if __name__=='__main__':
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)
