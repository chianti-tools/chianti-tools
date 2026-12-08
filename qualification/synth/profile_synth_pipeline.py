#!/usr/bin/env python3
"""Profile real raw-snapshot reading, MultiLineCIE evaluation and AMR projection.

Optional companion to M11.9 store-replay qualification. A single cache is
retained across the cold and warm passes. Timed reader blocks include parsing,
validation, conversions and chunk creation; projection residual includes
selection summaries, footprint generation, accumulation and reductions.
This does not alter atomic solvers or infer a speedup for unmeasured stages.
"""
import argparse
import json
from pathlib import Path
import time
import sys
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from qualify_multiline import DEFAULT_LINES, _peak_mib, _l1


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--snapshot',type=Path,required=True); p.add_argument('--root',type=Path,required=True)
    p.add_argument('--ioneq',type=Path,required=True); p.add_argument('--abund-file',type=Path,required=True)
    p.add_argument('--composition-metallicity-solar',type=float,default=1.); p.add_argument('--allow-composition-mismatch',action='store_true')
    p.add_argument('--sink-radius-pc',type=float,default=3.052); p.add_argument('--line',action='append')
    p.add_argument('--chunk-size',type=int,default=65536); p.add_argument('--pair-budget',type=int,default=262144)
    p.add_argument('--bins',type=int,default=512); p.add_argument('--fov-kpc',type=float,default=20.)
    p.add_argument('--backend',choices=['python','cpp'],default='cpp'); p.add_argument('--threads',type=int,default=4)
    p.add_argument('--progress-every',type=int,default=1000000); p.add_argument('--quiet',action='store_true')
    p.add_argument('--out',type=Path,required=True); a=p.parse_args()
    if a.progress_every<0: p.error('progress-every must be nonnegative')
    if a.out.exists(): p.error('Output already exists')
    if min(a.chunk_size,a.pair_budget,a.bins,a.threads)<1 or a.fov_kpc<=0: p.error('Invalid dimensions')
    lines=[]
    for spec in a.line or DEFAULT_LINES:
        ion,w,n,d=spec.split(','); lines.append(synth.LineSpec(ion,float(w),int(n),float(d)))
    start=time.perf_counter(); ev=synth.MultiLineCIE(synth.Composition.from_chianti(a.abund_file),lines,root=a.root,ioneq_path=a.ioneq,
        pop_solver='numpy',bounds='mask',sink_radius_pc=a.sink_radius_pc,composition_metallicity_solar=a.composition_metallicity_solar,allow_composition_mismatch=a.allow_composition_mismatch)
    setup=time.perf_counter()-start
    edges=np.linspace(-a.fov_kpc/2,a.fov_kpc/2,a.bins+1)*1000*PC
    def one_pass(backend,threads,label):
        if not a.quiet: print(f"[M11.9 profile] {label}: {backend}, {threads} thread(s)",file=sys.stderr,flush=True)
        next_report=a.progress_every; started=time.perf_counter()
        d=dict(reader_seconds=0.,emissivity_seconds=0.,cells=0)
        def source():
            nonlocal next_report
            chunks=iter(synth.iter_snapshot(a.snapshot,chunk_size=a.chunk_size))
            while True:
                t=time.perf_counter()
                try: c=next(chunks)
                except StopIteration:
                    d['reader_seconds']+=time.perf_counter()-t; break
                d['reader_seconds']+=time.perf_counter()-t; d['cells']+=len(c.cell_volume)
                t=time.perf_counter(); result=ev(c); d['emissivity_seconds']+=time.perf_counter()-t
                yield result
                if not a.quiet and a.progress_every and d['cells']>=next_report:
                    print(f"[M11.9 profile] {label}: {d['cells']:,} cells; {time.perf_counter()-started:.1f} s",file=sys.stderr,flush=True)
                    next_report=(d['cells']//a.progress_every+1)*a.progress_every
        t=time.perf_counter(); m=synth.project_multiline(source(),axis='y',horizontal_edges_cm=edges,vertical_edges_cm=edges,chunk_size=a.chunk_size,pair_budget=a.pair_budget,backend=backend,threads=threads)
        d['total_seconds']=time.perf_counter()-t
        d['projection_and_summary_seconds']=max(0.,d['total_seconds']-d['reader_seconds']-d['emissivity_seconds'])
        d.update(backend=backend,threads=threads,cache=ev.cache_info(),luminosity=[x.total_luminosity for x in m.maps])
        if not a.quiet: print(f"[M11.9 profile] {label}: {d['cells']:,} cells complete, {d['total_seconds']:.2f} s",file=sys.stderr,flush=True)
        return m,d
    cold,cd=one_pass('python',1,'cold Python'); warm,wd=one_pass('python',1,'warm Python'); native,nd=one_pass(a.backend,a.threads,'warm selected')
    errors=[_l1(x.luminosity_map,y.luminosity_map) for x,y in zip(native.maps,warm.maps)]
    gates=dict(cold_warm_parity=all(_l1(x.luminosity_map,y.luminosity_map)<=1e-10 for x,y in zip(cold.maps,warm.maps)),native_warm_parity=max(errors)<=1e-10,
        warm_no_new_population_solves=cd['cache']['population_solves']==wd['cache']['population_solves']==nd['cache']['population_solves'])
    r=dict(scope='actual supplied atomic data and raw snapshot selected CIE; timed stages include validation, not isolated kernel timings',setup_seconds=setup,cold_python=cd,warm_python=wd,warm_selected=nd,map_L1=errors,peak_rss_mib=_peak_mib(),gates=gates,status='PASS' if all(gates.values()) else 'FAIL')
    a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n'); print(json.dumps(r,indent=2,allow_nan=False)); return 0 if all(gates.values()) else 1
if __name__=='__main__': raise SystemExit(main())
