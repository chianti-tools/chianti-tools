#!/usr/bin/env python3
"""M11.9 native deposition qualification and stage profiling.

Use a real M11.8 shared HDF5 emission store and accepted NPZ maps, or run
synthetic geometry and line-power fixtures (not actual atomic calculations).
No original snapshot/atomic database is required for store replay. Validate
same exact inputs, loss budgets, map/profile/moment parity and thread
reproducibility. Timings are measured, not pass/fail speedup requirements.
"""
import argparse
import cProfile
import hashlib
import json
from pathlib import Path
import platform
import pstats
try:
    import resource
except ImportError:
    resource=None
import sys
import time
import tempfile
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from chianti_tools.synth.native import _Depositor


def l1(a,b):
    a,b=np.asarray(a),np.asarray(b)
    num=float(np.sum(np.abs(a-b))); den=float(np.sum(np.abs(b)))
    return num/den if den else (0. if num==0 else float('inf'))


def synthetic(nside,chunk):
    """Independent regular leaf geometry and reproducible synthetic powers."""
    n=nside**3; w=20*1000*PC/nside
    for start in range(0,n,chunk):
        i=np.arange(start,min(n,start+chunk)); k=len(i)
        x,y,z=(i//(nside*nside),(i//nside)%nside,i%nside)
        pos=tuple((q+.5-nside/2)*w for q in (x,y,z))
        a=(i%103)/102.; b=(i%127)/126.
        t=1e4+5e5*a; rho=1e-26*(1+a); vol=np.full(k,w**3)
        c=synth.HydroCells(pos,(np.full(k,w),)*3,tuple(v*1e5 for v in (200*(a-.5),400*(b-.5),200*(a+b-1))),rho,rho*t*1.35e8,t,vol,0.,'synthetic fixture',.61)
        lines=[]
        for j,(ion,wave) in enumerate([('o_3',5008.239),('o_3',4960.29),('n_2',6585.27),('o_6',1031.912),('o_7',21.6015)]):
            status=np.where(i%31==0,2,1).astype(np.uint8)
            eps=np.where(status==1,1e-28*(j+1)*(a+b),np.nan)
            prov=dict(ion=ion,matched_wavelength_A=wave,requested_wavelength_A=wave,nlevels_used=5,bounds='mask',kind='synthetic powers; not CIE')
            lines.append(synth.SelectedEmission(c,eps,status,np.where(status==1,t,np.nan),prov))
        yield tuple(lines)


def profile_pass(fn):
    pr=cProfile.Profile(); pr.enable(); fn(); pr.disable()
    stats=pstats.Stats(pr)
    ranked=sorted(stats.stats.items(),key=lambda kv:kv[1][2],reverse=True)[:20]
    return [dict(file=Path(key[0]).name,line=key[1],function=key[2],calls=int(v[1]),self_seconds=v[2],cumulative_seconds=v[3]) for key,v in ranked]


def run(a):
    status=synth.native_synth_status()
    if not status['available']: raise RuntimeError(status.get('reason','Native synthesis library unavailable'))
    if not status['openmp'] and any(t!=1 for t in a.threads): raise RuntimeError('OpenMP build required for thread sweep')
    if min(a.threads)<1 or min(a.chunk_size,a.bins,a.ppv_bins,a.channels,a.nside)<1 or a.fov_kpc<=0 or a.vmax<=0: raise ValueError('Invalid dimensions')
    if a.reference_npz and not a.store: raise ValueError('Reference maps require real shared store')
    if a.store:
        meta=synth.multiline_store_metadata(a.store)
        if not 0<=a.line_index<len(meta['line_provenance']): raise ValueError('Invalid line index')
        def source(): return synth.iter_multiline_store(a.store,chunk_size=a.chunk_size)
        def line_source(): return synth.iter_multiline_contribution(a.store,a.line_index,chunk_size=a.chunk_size)
        p=meta['line_provenance'][a.line_index]; summary=meta['line_summaries'][a.line_index]
        if summary['clipped_below']['cells'] or summary['clipped_above']['cells']: raise ValueError('Clipped-cell thermal PPV is not qualified')
        ion,wave=p['ion'],p['matched_wavelength_A']; count=meta['cells']
    else:
        if not 0<=a.line_index<5: raise ValueError('Invalid line index')
        def source(): return synthetic(a.nside,a.chunk_size)
        def line_source():
            for rs in synthetic(a.nside,a.chunk_size): yield rs[a.line_index].cells,rs[a.line_index].contribution
        p=next(source())[a.line_index].provenance; ion,wave=p['ion'],p['matched_wavelength_A']; count=a.nside**3
    he=np.linspace(-a.fov_kpc/2,a.fov_kpc/2,a.bins+1)*1000*PC
    pe=np.linspace(-a.fov_kpc/2,a.fov_kpc/2,a.ppv_bins+1)*1000*PC
    ve=np.linspace(-a.vmax,a.vmax,a.channels+1)
    kw=dict(axis=a.axis,horizontal_edges_cm=he,vertical_edges_cm=he,chunk_size=a.chunk_size,pair_budget=a.pair_budget)
    pk=dict(axis=a.axis,horizontal_edges_cm=pe,vertical_edges_cm=pe,chunk_size=a.chunk_size,pair_budget=a.pair_budget,ion=ion,wavelength=wave)
    gates={}; runs={}
    stage=""
    def announce(name):
        nonlocal stage
        stage=name
        if not a.quiet: print(f"[M11.9] {name}",file=sys.stderr,flush=True)
    def track(iterable, paired=False):
        done=0; next_report=a.progress_every; start=time.perf_counter()
        for item in iterable:
            done+=len((item[0] if paired else item[0].cells).cell_volume)
            yield item
            if not a.quiet and a.progress_every and (done>=next_report or done==count):
                print(f"[M11.9] {stage}: {done:,}/{count:,} cells; {time.perf_counter()-start:.1f} s",file=sys.stderr,flush=True)
                next_report=(done//a.progress_every+1)*a.progress_every
    raw_source,raw_line_source=source,line_source
    def source(): return track(raw_source())
    def line_source(): return track(raw_line_source(),paired=True)
    # Python reference runs precede native runs. Repeated I/O may benefit
    # from OS caching; separate kernel-only benchmark below for fairer timing.
    # Warm dependency import (not the input file) outside measured passes.
    import scipy.special
    announce("Python reference: multi-line maps")
    start=time.perf_counter(); ref=synth.project_multiline(source(),**kw); map_s=time.perf_counter()-start
    if a.store:
        gates['store_count_mass_volume']=(ref.maps[0].cells==meta['cells'] and l1([ref.phase_mass_g.sum()],[meta['mass_g']])<=1e-10 and l1([ref.phase_volume_cm3.sum()],[meta['volume_cm3']])<=1e-10)
        gates['store_line_power']=all(l1([m.input_luminosity],[s['calculated_luminosity_erg_s']])<=1e-10 for m,s in zip(ref.maps,meta['line_summaries']))
    if a.reference_npz:
        with np.load(a.reference_npz,allow_pickle=False) as f:
            for k,e in [('horizontal_edges_cm',he),('vertical_edges_cm',he)]:
                if not np.array_equal(f[k],e): raise ValueError('Accepted NPZ grid differs from qualification grid')
            if str(f['los_axis'])!=a.axis or len(f['ions'])!=len(ref.maps): raise ValueError('Accepted NPZ line/axis differs')
            if not np.array_equal(f['ions'],[p['ion'] for p in ref.provenance]) or not np.array_equal(f['wavelengths_A'],[p['matched_wavelength_A'] for p in ref.provenance]): raise ValueError('Accepted line order differs')
            if 'depth_cm' in f and f['depth_cm'].size: raise ValueError('Expected reference full LOS depth')
            gates['accepted_map_reference']=all(l1(m.luminosity_map,v)<=1e-10 for m,v in zip(ref.maps,f['luminosity_map']))
            gates['accepted_volume_reference']=l1(ref.maps[0].volume_map_cm3,f['volume_map_cm3'])<=1e-10
            gates['accepted_phase_reference']=np.array_equal(ref.phase_status_cell_counts,f['phase_status_cell_counts']) and all(l1(getattr(ref,k),f[k])<=1e-10 for k in ('phase_status_mass_g','phase_status_volume_cm3','phase_calculated_luminosity_erg_s'))
            gates['accepted_budget_reference']=all(l1([getattr(m,k) for m in ref.maps],f[k])<=1e-10 for k in ('input_luminosity','total_luminosity','lost_luminosity','expected_window_luminosity'))
    with tempfile.TemporaryDirectory(prefix='ct-native-qualification-',dir=a.scratch) as temp:
        def make_ppv(backend,threads,thermal,path):
            return synth.ppv_amr(line_source(),ve,thermal=thermal,instrumental_fwhm_kms=20. if thermal else 0.,backend=backend,threads=threads,output_dir=path,**pk)
        refs={}; times={}
        for thermal in (False,True):
            key='thermal' if thermal else 'delta'; announce(f'Python reference: {key} PPV'); start=time.perf_counter()
            refs[key]=make_ppv('python',1,thermal,Path(temp)/f'ref-{key}'); times[key]=time.perf_counter()-start
        runs['python']={'map_seconds':map_s,**{f'{k}_ppv_seconds':v for k,v in times.items()}}
        def budget(m): return abs(m.total_luminosity+m.lost_luminosity-m.input_luminosity)/max(m.input_luminosity,1e-300)
        gates['python_map_budgets']=all(budget(m)<=1e-10 and m.cells==count for m in ref.maps)
        gates['python_ppv_budgets']=all(budget(q)<=1e-10 and q.cells==count for q in refs.values())
        first_maps=None; first_cube={}
        for t in dict.fromkeys(a.threads):
            prefix=f'cpp_{t}'; announce(f'C++ {t} threads: multi-line maps'); start=time.perf_counter(); actual=synth.project_multiline(source(),backend='cpp',threads=t,**kw); map_time=time.perf_counter()-start
            err=[l1(x.luminosity_map,y.luminosity_map) for x,y in zip(actual.maps,ref.maps)]
            verr=l1(actual.maps[0].volume_map_cm3,ref.maps[0].volume_map_cm3)
            gates[prefix+'_map_parity']=max(err+[verr])<=1e-10
            gates[prefix+'_map_budget']=all(budget(m)<=1e-10 and m.cells==count for m in actual.maps)
            gates[prefix+'_phase_counts']=np.array_equal(actual.phase_status_cell_counts,ref.phase_status_cell_counts)
            gates[prefix+'_phase_mass_volume_power']=all(l1(getattr(actual,k),getattr(ref,k))<=1e-10 for k in ('phase_status_mass_g','phase_status_volume_cm3','phase_calculated_luminosity_erg_s'))
            if first_maps is None: first_maps=[m.luminosity_map.copy() for m in actual.maps]
            gates[prefix+'_map_thread_reproducibility']=all(np.array_equal(x.luminosity_map,y) for x,y in zip(actual.maps,first_maps))
            info=dict(map_seconds=map_time,map_L1=err,volume_L1=verr,map_speedup=map_s/map_time,openmp_probe_threads=_Depositor("cpp",t).observed_threads())
            for thermal in (False,True):
                key='thermal' if thermal else 'delta'; announce(f'C++ {t} threads: {key} PPV'); refq=refs[key]; start=time.perf_counter()
                q=make_ppv('cpp',t,thermal,Path(temp)/f'{prefix}-{key}'); elapsed=time.perf_counter()-start
                # Plane-wise normalized error and hash avoid a cube-sized temporary.
                num=sum(float(np.abs(x-y).sum()) for x,y in zip(q.luminosity_cube,refq.luminosity_cube)); den=refq.total_luminosity
                err=num/den if den else (0. if num==0 else float('inf'))
                profile_err=l1(q.profile().luminosity,refq.profile().luminosity)
                map_err=l1(q.luminosity_map,refq.luminosity_map)
                m=synth.moment_maps(q); mr=synth.moment_maps(refq)
                # Faint tails may be subnormal or round differently, so compare
                # kinematics on materially emitting pixels only.
                good=mr.moment0>=max(float(mr.moment0.max())*1e-8,1e-300)
                mom_error=max(float(np.max(np.abs(x[good]-y[good]),initial=0)) for x,y in [(m.moment1,mr.moment1),(m.moment2,mr.moment2)])
                dg=hashlib.sha256(); [dg.update(np.ascontiguousarray(x).tobytes()) for x in q.luminosity_cube]; digest=dg.hexdigest()
                first_cube.setdefault(key,digest)
                gates[f'{prefix}_{key}_thread_reproducibility']=digest==first_cube[key]
                gates[f'{prefix}_{key}_cube_profile_map']=max(err,profile_err,map_err)<=1e-10
                gates[f'{prefix}_{key}_moments']=bool(np.isfinite(mom_error) and mom_error<=1e-6)
                gates[f'{prefix}_{key}_budget']=budget(q)<=1e-10 and q.cells==count and l1([q.spatial_lost_luminosity,q.spectral_lost_luminosity],[refq.spatial_lost_luminosity,refq.spectral_lost_luminosity])<=1e-10
                info.update({f'{key}_ppv_seconds':elapsed,f'{key}_ppv_speedup':times[key]/elapsed,f'{key}_cube_L1':err,f'{key}_profile_L1':profile_err,f'{key}_map_L1':map_err,f'{key}_moment_max_error_kms':mom_error,f'{key}_sha256':digest})
            runs[prefix]=info
            if not a.quiet: print(f"[M11.9] C++ {t}: observed probe team={info['openmp_probe_threads']}; maps={map_time:.2f}s, delta={info['delta_ppv_seconds']:.2f}s, thermal={info['thermal_ppv_seconds']:.2f}s",file=sys.stderr,flush=True)
        if a.profile:
            announce("Profiling Python maps")
            profiling=profile_pass(lambda:synth.project_multiline(source(),**kw))
            # Isolate read/validation from downstream projection. This includes
            # data restoration and selected-emission validation, not pure I/O.
            announce("Profiling source reading and validation")
            start=time.perf_counter(); rows=0
            for rs in source(): rows+=len(rs[0].cells.cell_volume)
            source_seconds=time.perf_counter()-start
            gates['profile_read_count']=rows==count
        else: profiling=[]; source_seconds=None
    if "cpp_1" in runs:
        for t in dict.fromkeys(a.threads):
            for field in ("map","delta_ppv","thermal_ppv"):
                ratio=runs["cpp_1"][field+"_seconds"]/runs[f"cpp_{t}"][field+"_seconds"]
                runs[f"cpp_{t}"][field+"_speedup_vs_cpp_1"]=ratio
                runs[f"cpp_{t}"][field+"_parallel_efficiency"]=ratio/t
    announce("Scientific qualification: "+("PASS" if all(gates.values()) else "FAIL"))
    return dict(scope='actual M11.8 shared-store replay; no new atomic calculation' if a.store else 'synthetic geometry and powers, NOT CIE',native=status,platform=platform.platform(),python=sys.version,numpy=np.__version__,cells=count,line=ion,wavelength_A=wave,axis=a.axis,fov_kpc=a.fov_kpc,bins=a.bins,ppv_bins=a.ppv_bins,channels=a.channels,chunk_size=a.chunk_size,pair_budget=a.pair_budget,runs=runs,python_map_profile=profiling,source_read_validation_seconds=source_seconds,gates={k:bool(v) for k,v in gates.items()},status='PASS' if all(gates.values()) else 'FAIL',peak_rss_mib=None if resource is None else resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024 if sys.platform!='darwin' else 1024**2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--store',type=Path); p.add_argument('--reference-npz',type=Path)
    p.add_argument('--nside',type=int,default=32); p.add_argument('--threads',type=int,nargs='+',default=[1,2,4])
    p.add_argument('--line-index',type=int,default=0); p.add_argument('--axis',choices=list('xyz'),default='y')
    p.add_argument('--fov-kpc',type=float,default=20); p.add_argument('--bins',type=int,default=512); p.add_argument('--ppv-bins',type=int,default=128)
    p.add_argument('--vmax',type=float,default=500); p.add_argument('--channels',type=int,default=50)
    p.add_argument('--chunk-size',type=int,default=65536); p.add_argument('--pair-budget',type=int,default=262144)
    p.add_argument('--scratch',type=Path); p.add_argument('--profile',action='store_true'); p.add_argument('--out',type=Path,required=True)
    p.add_argument('--progress-every',type=int,default=1000000,help='Report after this many cells (0 disables chunk updates)'); p.add_argument('--quiet',action='store_true',help='Suppress stderr stage progress')
    a=p.parse_args()
    if a.progress_every<0: p.error('progress-every must be nonnegative')
    if a.out.exists(): p.error('Output already exists')
    report=run(a)
    def clean(value):
        if isinstance(value,dict): return {k:clean(v) for k,v in value.items()}
        if isinstance(value,list): return [clean(v) for v in value]
        if isinstance(value,(float,np.floating)) and not np.isfinite(value): return str(value)
        return value
    encoded=json.dumps(clean(report),indent=2,allow_nan=False)
    a.out.write_text(encoded+'\n'); print(encoded)
    return 0 if report['status']=='PASS' else 1

if __name__=='__main__': raise SystemExit(main())
