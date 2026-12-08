#!/usr/bin/env python3
"""M11.8 synthetic-plasma timing: shared, separate and legacy chunk-local grids.

Use real atomic files or a small parser fixture. Input thermodynamics are
synthetic, not a simulation; no geometry or I/O timing is included.
"""
import argparse
import json
from pathlib import Path
import time
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import MH,KB


def benchmark(comp,lines,settings,*,chunks=4,chunk_size=4096,logt_range=(4.1,5.),logrho_range=(-25.,-23.),legacy=False):
    """Measure actual timings on reproducible, independently drawn batches."""
    def batches():
        # Reproducible across each timed pass; distinct rows between chunks.
        gen=np.random.default_rng(118)
        for i in range(chunks):
            t=10**gen.uniform(*logt_range,chunk_size); rho=10**gen.uniform(*logrho_range,chunk_size)
            zero=np.zeros(chunk_size); one=np.ones(chunk_size)
            yield synth.HydroCells((zero,zero,zero),(one,one,one),(zero,zero,zero),rho,rho*KB*t/(.61*MH),t,one,0.,'synthetic timing',.61)
    start=time.perf_counter(); ev=synth.MultiLineCIE(comp,lines,**settings); setup_s=time.perf_counter()-start
    def pass_shared():
        result=np.zeros(len(lines))
        for c in batches():
            for j,r in enumerate(ev(c)): result[j]+=r.contribution.sum()
        return result
    start=time.perf_counter(); cold=pass_shared(); cold_s=time.perf_counter()-start; ci=ev.cache_info()
    start=time.perf_counter(); warm=pass_shared(); warm_s=time.perf_counter()-start; wi=ev.cache_info()
    start=time.perf_counter(); single=[synth.MultiLineCIE(comp,[s],**settings) for s in lines]; separate=np.zeros(len(lines))
    for c in batches():
        for j,e in enumerate(single): separate[j]+=e(c)[0].contribution.sum()
    separate_s=time.perf_counter()-start
    report=dict(scope='synthetic thermodynamics; excludes snapshot/geometry I/O; not real BHW speed',chunks=chunks,chunk_size=chunk_size,
                setup_seconds=setup_s,cold_seconds=cold_s,warm_seconds=warm_s,separate_fixed_grid_seconds=separate_s,
                cold_cache=ci,warm_cache=wi,separate_population_solves=sum(e.cache_info()['population_solves'] for e in single),
                same_warm_totals=bool(np.array_equal(cold,warm)),same_separate_totals=bool(np.array_equal(cold,separate)),
                warm_no_new_solves=wi['population_solves']==ci['population_solves'])
    if legacy:
        # Legacy approximation uses chunk-local nodes; its numerical errors
        # need not equal the fixed lattice. Compare totals, not bitwise values.
        start=time.perf_counter(); old=[synth.MultiphaseCIE(comp,s.ion,s.wavelength,nlevels=s.nlevels,max_delta=s.max_delta,**settings) for s in lines]
        totals=np.zeros(len(lines))
        for c in batches():
            for j,e in enumerate(old): totals[j]+=e(c).contribution.sum()
        report['legacy_chunk_grid_seconds']=time.perf_counter()-start
        report['legacy_total_relative_difference']=[float(abs(a-b)/abs(b)) if b else (0. if a==0 else None) for a,b in zip(cold,totals)]
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True); p.add_argument('--ioneq',type=Path,required=True); p.add_argument('--abund-file',type=Path,required=True)
    p.add_argument('--line',action='append',required=True,help='ion,wavelength_A,nlevels,max_delta_A; repeat')
    p.add_argument('--chunks',type=int,default=4); p.add_argument('--chunk-size',type=int,default=4096)
    p.add_argument('--logt-range',type=float,nargs=2,default=[4.1,5.]); p.add_argument('--logrho-range',type=float,nargs=2,default=[-25.,-23.])
    p.add_argument('--logt-step',type=float,default=.0125); p.add_argument('--logne-step',type=float,default=.125); p.add_argument('--max-grid-points',type=int,default=100000)
    p.add_argument('--legacy-grid',action='store_true'); p.add_argument('--out',type=Path,default=Path('multiline_benchmark.json'))
    a=p.parse_args()
    if min(a.chunks,a.chunk_size)<1 or any(not np.isfinite(x).all() or x[1]<=x[0] for x in (a.logt_range,a.logrho_range)): p.error('Invalid sizes or ranges')
    if a.out.exists(): p.error('Output already exists')
    lines=[]
    for item in a.line:
        ion,w,n,d=item.split(','); lines.append(synth.LineSpec(ion,float(w),int(n),float(d)))
    settings=dict(root=a.root,ioneq_path=a.ioneq,pop_solver='numpy',bounds='mask',logt_step=a.logt_step,logne_step=a.logne_step,max_grid_points=a.max_grid_points)
    report=benchmark(synth.Composition.from_chianti(a.abund_file),lines,settings,chunks=a.chunks,chunk_size=a.chunk_size,
        logt_range=a.logt_range,logrho_range=a.logrho_range,legacy=a.legacy_grid)
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n'); print(json.dumps(report,indent=2,allow_nan=False))
    return 0 if report['same_warm_totals'] and report['same_separate_totals'] and report['warm_no_new_solves'] else 1


if __name__=='__main__': raise SystemExit(main())
