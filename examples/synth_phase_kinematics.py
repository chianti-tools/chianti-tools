#!/usr/bin/env python3
"""M11.10: phase diagrams and intrinsic projected kinematics from a shared CIE store.

No new atomic solves. Use an accepted M11.8+ multiline HDF5 store. Example:
  python examples/synth_phase_kinematics.py bhw_multiline_emission.h5 \
    --axis z --fov-kpc 20 --bins 128 --phase-preset bhw \
    --radial-edges-pc 100 1000 10000 50000 --out bhw_phase_kinematics.npz
  MPLBACKEND=Agg python examples/plot_synth_kinematics.py bhw_phase_kinematics.npz \
    --out bhw_phase_kinematics --formats png pdf eps
"""
import argparse
from pathlib import Path
import sys
import time
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.phases import DEFAULT_PHASE_EDGES
from chianti_tools.synth.readers._common import PC


def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('store',type=Path); p.add_argument('--out',type=Path,required=True)
    p.add_argument('--axis',choices=list('xyz'),default='z'); p.add_argument('--los-sign',type=int,choices=[-1,1],default=1)
    p.add_argument('--center-pc',type=float,nargs=3,default=(0,0,0)); p.add_argument('--fov-kpc',type=float,default=20)
    p.add_argument('--depth-kpc',type=float,help='Full LOS depth around center (default all)')
    p.add_argument('--bins',type=int,default=128); p.add_argument('--systemic-velocity-kms',type=float,default=0)
    p.add_argument('--phase-preset',choices=['m11','bhw'],default='m11',help='m11: accepted M11.7 phases; bhw: published BlackHoleWeather bins')
    p.add_argument('--phase-edges',type=float,nargs='*',help='Custom temperature boundaries in K; overrides preset')
    p.add_argument('--radial-edges-pc',type=float,nargs='*',default=[100,1000,10000,50000])
    p.add_argument('--reference-scope',choices=['all','common-selected'],default='all')
    p.add_argument('--line-index',type=int,help='Optional single zero-based line index from the store')
    p.add_argument('--no-thermal',action='store_true'); p.add_argument('--fwhm-kms',type=float,default=0.)
    p.add_argument('--rapid-fraction-c',type=float,default=.01); p.add_argument('--hot-temperature-k',type=float,default=1e9)
    p.add_argument('--kplot-range-kms',type=float,nargs=2,default=(.1,1e5)); p.add_argument('--kplot-bins',type=int,default=120)
    p.add_argument('--temperature-range-k',type=float,nargs=2,default=(1.,1e11)); p.add_argument('--density-range-cgs',type=float,nargs=2,default=(1e-32,1e-18)); p.add_argument('--pressure-range-cgs',type=float,nargs=2,default=(1e-24,1e-4)); p.add_argument('--phase-hist-bins',type=int,default=110)
    p.add_argument('--backend',choices=['python','cpp'],default='python'); p.add_argument('--threads',type=int,default=1)
    p.add_argument('--chunk-size',type=int,default=65536); p.add_argument('--pair-budget',type=int,default=262144); p.add_argument('--max-output-mib',type=int,default=512)
    p.add_argument('--progress-every',type=int,default=1000000,help='Cells per progress update; 0 disables updates')
    a=p.parse_args()
    if a.out.suffix.lower()!='.npz' or a.out.exists(): p.error('Supply a new .npz output path')
    if not np.isfinite(a.fov_kpc) or a.fov_kpc<=0 or min(a.bins,a.phase_hist_bins,a.kplot_bins,a.chunk_size,a.pair_budget,a.max_output_mib)<1 or a.progress_every<0: p.error('Invalid grid or progress parameters')
    for limits in (a.kplot_range_kms,a.temperature_range_k,a.density_range_cgs,a.pressure_range_cgs):
        if not np.isfinite(limits).all() or not 0<limits[0]<limits[1]: p.error('Invalid positive logarithmic histogram range')
    if a.depth_kpc is not None and (not np.isfinite(a.depth_kpc) or a.depth_kpc<=0): p.error('Invalid LOS depth')
    meta=synth.multiline_store_metadata(a.store)
    if a.line_index is not None and not 0<=a.line_index<len(meta['line_provenance']): p.error('Invalid line-index')
    # Rectangular aperture centered on requested sky origin.
    h,v=[i for i in range(3) if 'xyz'[i]!=a.axis]; d='xyz'.index(a.axis)
    edge=np.linspace(-a.fov_kpc/2,a.fov_kpc/2,a.bins+1)*1000*PC
    center=np.asarray(a.center_pc)*PC
    depth=None if a.depth_kpc is None else center[d]+np.array([-a.depth_kpc/2,a.depth_kpc/2])*1000*PC
    phases=a.phase_edges if a.phase_edges is not None else (synth.BHW_PHASE_EDGES if a.phase_preset=='bhw' else DEFAULT_PHASE_EDGES)
    start=time.perf_counter(); next_report=a.progress_every
    def progress(done):
        nonlocal next_report
        if a.progress_every and (done>=next_report or done==meta['cells']):
            print(f'[M11.10] {done:,}/{meta["cells"]:,} cells; {time.perf_counter()-start:.1f} s',file=sys.stderr,flush=True)
            next_report=(done//a.progress_every+1)*a.progress_every
    print(f'[M11.10] replay {a.store}; {a.axis} LOS, {a.bins} x {a.bins}, {a.reference_scope} hydro reference',file=sys.stderr,flush=True)
    product=synth.phase_kinematics(synth.iter_multiline_store(a.store,chunk_size=a.chunk_size,line_index=a.line_index),
        horizontal_edges_cm=edge+center[h],vertical_edges_cm=edge+center[v],axis=a.axis,los_sign=a.los_sign,center_pc=a.center_pc,depth_cm=depth,
        systemic_velocity_kms=a.systemic_velocity_kms,phase_edges=phases,radial_edges_pc=a.radial_edges_pc,reference_scope=a.reference_scope,thermal=not a.no_thermal,
        instrumental_fwhm_kms=a.fwhm_kms,rapid_fraction_c=a.rapid_fraction_c,hot_temperature_K=a.hot_temperature_k,
        temperature_edges_K=np.geomspace(*a.temperature_range_k,a.phase_hist_bins+1),density_edges_g_cm3=np.geomspace(*a.density_range_cgs,a.phase_hist_bins+1),
        pressure_edges_erg_cm3=np.geomspace(*a.pressure_range_cgs,a.phase_hist_bins+1),kplot_edges_kms=np.geomspace(*a.kplot_range_kms,a.kplot_bins+1),
        backend=a.backend,threads=a.threads,chunk_size=a.chunk_size,pair_budget=a.pair_budget,max_output_bytes=a.max_output_mib*1024**2,progress=progress)
    synth.write_kinematics_npz(a.out,product)
    for name,unit,whole,window in zip(product.arrays['weight_names'],product.arrays['weight_units'],product.arrays['source_weight'].sum(axis=(1,2)),product.arrays['aperture_weight'].sum(axis=(1,2))):
        print(f'{name}: source={whole:.8e}, aperture={window:.8e} {unit}')
    print(f'[M11.10] wrote {a.out} ({time.perf_counter()-start:.2f} s)')


if __name__=='__main__': main()
