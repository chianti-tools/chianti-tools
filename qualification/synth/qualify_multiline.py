#!/usr/bin/env python3
"""M11.8 actual BHW sampled CIE parity, cached streaming/store and map qualification.

The full run evaluates selected CIE contributions, not all physical emission.
Numerical reference: accepted single-line direct solver plus independent raw
HDF5 partitions; this is not an independent atomic-physics or relativistic test.
"""
import argparse
import json
from pathlib import Path
try:
    import resource
except ImportError:  # Windows: qualification still runs without RSS measurement.
    resource=None
import sys
import tempfile
import time
import h5py
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from chianti_tools.synth.readers.blackholeweather import _as_cells
from qualify_multiphase import raw_reference

# Keep the original M10/M11.7 three lines and add a same-ion transition and a
# second element. New lines still need individual atomic level convergence.
DEFAULT_LINES=['O III,5008.24,5,1','O III,4960.29,5,1','N II,6585.27,5,1','O VI,1031.93,5,0.5','O VII,21.602,10,0.05']
PHASE_EDGES=(1e4,1e5,1e6,1e8)
TOL=1e-10


def _rel(x,y):
    return float(abs(x-y)/abs(y)) if y else (0. if x==0 else 1.)


def _l1(x,y,weights=1.):
    num=float(np.sum(np.abs(x-y)*weights)); den=float(np.sum(np.abs(y)*weights))
    return num/den if den else (0. if num==0 else 1.)


def _equal(x,y): return bool(np.array_equal(x,y,equal_nan=True))


def _peak_mib():
    # Linux ru_maxrss is KiB; macOS is bytes; this is process high-water.
    if resource is None: return None
    return float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform=='darwin' else 1024))


def sample_qualification(c,comp,lines,settings,*,grid_tolerance=.01,sample_chunk_size=17,map_settings):
    """Compare three independent call paths on identical raw sample cells."""
    gates={}; per_line=[]
    base=dict(settings)
    for k in ('logt_step','logne_step','max_grid_points'): base.pop(k,None)
    start=time.perf_counter(); legacy=tuple(synth.MultiphaseCIE(comp,s.ion,s.wavelength,nlevels=s.nlevels,max_delta=s.max_delta,method='direct',**base)(c) for s in lines)
    legacy_s=time.perf_counter()-start
    start=time.perf_counter(); exact_ev=synth.MultiLineCIE(comp,lines,method='direct',**settings); exact=exact_ev(c); exact_s=time.perf_counter()-start
    start=time.perf_counter(); ev=synth.MultiLineCIE(comp,lines,method='grid',**settings); grid=ev(c); cold_s=time.perf_counter()-start
    cold=ev.cache_info(); start=time.perf_counter()
    chunks=list(synth.iter_cell_chunks(c,chunk_size=sample_chunk_size)); warm=[ev(b) for b in chunks]
    warm_s=time.perf_counter()-start; warm_info=ev.cache_info()
    fresh=synth.MultiLineCIE(comp,lines,method='grid',**settings)
    reversed_results=[fresh(b) for b in reversed(chunks)][::-1]
    fresh_info=fresh.cache_info()
    start=time.perf_counter(); separate=[]; separate_stats=[]
    for spec in lines:
        single=synth.MultiLineCIE(comp,[spec],method='grid',**settings)
        separate.append(single(c)[0]); separate_stats.append(single.cache_info())
    separate_s=time.perf_counter()-start
    gates['warm_no_new_population_solves']=warm_info['population_solves']==cold['population_solves'] and warm_info['cache_hits']>cold['cache_hits']
    gates['fresh_chunk_cache_nodes']=fresh_info['cached_nodes']==cold['cached_nodes'] and fresh_info['population_solves']==cold['population_solves']
    gates['population_reuse_not_more_than_separate']=cold['population_solves']<=sum(x['population_solves'] for x in separate_stats)
    gates['same_ion_population_reuse']=all(len(g['lines'])<2 or g['cached_nodes']==0 or g['population_solves']<sum(separate_stats[j]['population_solves'] for j in g['lines']) for g in cold['groups'])
    gates['shared_atomic_data_loads']=cold['atomic_data_loads']==len({(r.provenance['ion'],s.nlevels) for r,s in zip(grid,lines)}) and cold['equilibrium_loads']==1
    gates['shared_charge_grid']=cold['plasma_evaluations']==len(set(ev.temperature_bounds))
    # Accepted M11.4 path for each line, compared to new shared-footprint map.
    product=synth.project_multiline([grid],**map_settings)
    for j,(a,b,g,s) in enumerate(zip(legacy,exact,grid,separate)):
        direct_err=_l1(b.contribution,a.contribution,c.cell_volume); interp_err=_l1(g.contribution,a.contribution,c.cell_volume)
        old_map=synth.project_amr(c,g.contribution,**map_settings)
        map_err=_l1(product.maps[j].luminosity_map,old_map.luminosity_map)
        positive=int(np.count_nonzero(a.contribution))
        gate=dict(nonzero_direct_reference=positive>0,matched_transition=a.provenance['matched_wavelength_A']==g.provenance['matched_wavelength_A'],
            direct_parity=direct_err<=TOL,grid_direct_parity=interp_err<=grid_tolerance,
            status_and_model_temperature=all(_equal(r.status,a.status) and _equal(r.model_temperature,a.model_temperature) for r in (b,g,s)),
            chunk_invariance=all(_equal(np.concatenate([r[j].emissivity for r in seq]),g.emissivity) and _equal(np.concatenate([r[j].status for r in seq]),g.status) for seq in (warm,reversed_results)),
            separate_fixed_grid_parity=_equal(s.emissivity,g.emissivity),sample_map_parity=map_err<=TOL,
            unknown_power_preserved=bool(np.isnan(g.emissivity[~np.isin(g.status,[1,4,5])]).all()))
        per_line.append(dict(ion=g.provenance['ion'],wavelength_A=g.provenance['matched_wavelength_A'],gates=gate,
            direct_L1=direct_err,grid_direct_L1=interp_err,sample_map_L1=map_err,positive_reference_samples=positive,
            selected_support_samples=int(np.count_nonzero(g.status==1))))
        gates.update({f'line_{j}_{k}':v for k,v in gate.items()})
    return dict(gates={k:bool(v) for k,v in gates.items()},lines=per_line,sample_cells=len(c.cell_volume),
        legacy_direct_seconds=legacy_s,shared_direct_seconds=exact_s,cold_grid_seconds=cold_s,warm_grid_seconds=warm_s,
        separate_fixed_grid_seconds=separate_s,cold_cache=cold,warm_cache=warm_info,independent_chunk_cache=fresh_info,
        separate_cache=separate_stats,shared_direct_cache=exact_ev.cache_info(),grid_tolerance=grid_tolerance)


def qualify(path,reference,comp,lines,settings,*,chunk_size=65536,random_samples=128,
            grid_tolerance=.01,fov_kpc=20,bins=256,store=None,map_out=None,samples_only=False):
    """Qualify on an already leaf-audited BHW snapshot; optionally retain store/maps."""
    start=time.perf_counter(); ev=synth.MultiLineCIE(comp,lines,**settings)
    edges=np.linspace(-fov_kpc/2,fov_kpc/2,bins+1)*1000*PC
    map_settings=dict(axis='y',horizontal_edges_cm=edges,vertical_edges_cm=edges)
    # Independent HDF5 phase/selection sums, one pass per distinct support;
    # obtain representative extrema and temperature strata independently.
    raw={}; ids=set(); raw_start=time.perf_counter()
    for bounds in dict.fromkeys(ev.temperature_bounds):
        sums,_,chosen,_=raw_reference(path,PHASE_EDGES,bounds,sink_radius_pc=settings.get('sink_radius_pc'),chunk_size=chunk_size+13)
        raw[bounds]=sums; ids.update(chosen)
    with h5py.File(path,'r') as f:
        data=f['members']; rng=np.random.default_rng(118)
        ids.update(int(i) for i in rng.choice(len(data),size=min(random_samples,len(data)),replace=False))
        ids=sorted(ids); rows=data[ids]
    c=_as_cells(rows,synth.blackholeweather_metadata(path),str(path))
    sample=sample_qualification(c,comp,lines,settings,grid_tolerance=grid_tolerance,map_settings=map_settings)
    gates=dict(sample['gates']); raw_seconds=time.perf_counter()-raw_start
    raw_total=next(iter(raw.values()))['total']
    gates['accepted_leaf_reference']=reference['status']=='PASS' and raw_total['cells']==reference['cells'] and all(_rel(raw_total[k],reference[k])<=TOL for k in ('mass_g','volume_cm3'))
    report=dict(scope='sampled direct CIE plus full cached selected contributions; unsupported power unknown',sample_indices=ids,
        sample=sample,raw_reference=raw_total,raw_and_sample_seconds=raw_seconds,full=None)
    print('Sample gates:',sum(gates.values()),'/',len(gates),flush=True)
    if samples_only:
        report.update(status='SAMPLE_ONLY_PASS' if all(gates.values()) else 'FAIL',gates={k:bool(v) for k,v in gates.items()},seconds=time.perf_counter()-start,peak_rss_mib=_peak_mib())
        return report
    # Do not spend a full BHW evaluation if sample physics failed.
    if not all(gates.values()):
        report.update(status='FAIL',gates={k:bool(v) for k,v in gates.items()},seconds=time.perf_counter()-start,peak_rss_mib=_peak_mib())
        return report
    def full(store_path):
        def source(size): return synth.iter_snapshot(path,chunk_size=size)
        begin=time.perf_counter(); meta=synth.write_multiline_store(store_path,source(chunk_size),ev,chunk_size=chunk_size,compression='lzf')
        write_s=time.perf_counter()-begin; cache_written=ev.cache_info(); print(f'Full shared store: {write_s:.2f} s; {cache_written["population_solves"]} population solves',flush=True)
        alt=max(1,chunk_size//2+7)
        begin=time.perf_counter(); replay=synth.project_multiline(synth.iter_multiline_store(store_path,chunk_size=alt),chunk_size=alt,**map_settings)
        replay_s=time.perf_counter()-begin
        print(f'Full shared replay: {replay_s:.2f} s',flush=True)
        begin=time.perf_counter(); direct=synth.project_multiline((ev(b) for b in source(alt)),chunk_size=alt,**map_settings)
        warm_s=time.perf_counter()-begin; cache_warm=ev.cache_info(); print(f'Full warm direct projection: {warm_s:.2f} s',flush=True)
        gates['full_source_count_mass_volume']=meta['cells']==reference['cells'] and all(_rel(meta[k],reference[k])<=TOL for k in ('mass_g','volume_cm3'))
        gates['full_cache_no_new_solves']=cache_warm['population_solves']==cache_written['population_solves'] and cache_warm['cache_hits']>cache_written['cache_hits']
        gates['full_phase_partition']=int(replay.phase_cell_counts.sum())==reference['cells'] and _rel(replay.phase_mass_g.sum(),reference['mass_g'])<=TOL and _rel(replay.phase_volume_cm3.sum(),reference['volume_cm3'])<=TOL
        gates['full_phase_raw']=all(replay.phase_cell_counts[i]==raw_total_n['cells'] and _rel(replay.phase_mass_g[i],raw_total_n['mass_g'])<=TOL and _rel(replay.phase_volume_cm3[i],raw_total_n['volume_cm3'])<=TOL for i,raw_total_n in enumerate(next(iter(raw.values()))[f'phase_{i}'] for i in range(len(PHASE_EDGES)+1)))
        gates['full_phase_replay']=_equal(replay.phase_status_cell_counts,direct.phase_status_cell_counts) and np.allclose(replay.phase_status_mass_g,direct.phase_status_mass_g,rtol=TOL,atol=0) and np.allclose(replay.phase_status_volume_cm3,direct.phase_status_volume_cm3,rtol=TOL,atol=0)
        gates['full_per_line_phase_partition']=bool(np.all(replay.phase_status_cell_counts.sum(axis=2)==replay.phase_cell_counts[None,:]) and np.allclose(replay.phase_status_mass_g.sum(axis=2),replay.phase_mass_g[None,:],rtol=TOL,atol=0) and np.allclose(replay.phase_status_volume_cm3.sum(axis=2),replay.phase_volume_cm3[None,:],rtol=TOL,atol=0))
        lines_out=[]
        for j,(m,other,s,prov,bounds) in enumerate(zip(replay.maps,direct.maps,meta['line_summaries'],replay.provenance,ev.temperature_bounds)):
            expected=raw[bounds]; names={'excluded':'excluded','supported':'selected_supported','below_support':'selected_below','above_support':'selected_above'}
            status_ok=all(s[a]['cells']==expected[b]['cells'] and all(_rel(s[a][k],expected[b][k])<=TOL for k in ('mass_g','volume_cm3')) for a,b in names.items())
            err=_l1(m.luminosity_map,other.luminosity_map); budget=_rel(m.total_luminosity+m.lost_luminosity,m.input_luminosity)
            lineg=dict(status_raw_partition=status_ok,positive_selected_power=m.input_luminosity>0,
                       map_replay=err<=TOL,spatial_budget=budget<=TOL,window_reference=_rel(m.total_luminosity,m.expected_window_luminosity)<=TOL,
                       store_power=_rel(m.input_luminosity,s['calculated_luminosity_erg_s'])<=TOL,
                       phase_power=_rel(replay.phase_calculated_luminosity_erg_s[j].sum(),m.input_luminosity)<=TOL,
                       original_line_support=prov['temperature_bounds_K']==list(bounds) or tuple(prov['temperature_bounds_K'])==tuple(bounds),
                       phase_power_replay=_l1(replay.phase_calculated_luminosity_erg_s[j],direct.phase_calculated_luminosity_erg_s[j])<=TOL)
            gates.update({f'full_line_{j}_{k}':v for k,v in lineg.items()})
            lines_out.append(dict(ion=prov['ion'],wavelength_A=prov['matched_wavelength_A'],gates={k:bool(v) for k,v in lineg.items()},
                 input_calculated_luminosity_erg_s=m.input_luminosity,window_luminosity_erg_s=m.total_luminosity,lost_luminosity_erg_s=m.lost_luminosity,
                 map_replay_L1=err,budget_error=budget,summary=s,provenance=prov))
        if map_out is not None:
            synth.write_multiline_maps_npz(map_out,replay)
            with np.load(map_out,allow_pickle=False) as f:
                gates['NPZ_roundtrip']=_equal(f['luminosity_map'],np.stack([m.luminosity_map for m in replay.maps])) and _equal(f['phase_status_cell_counts'],replay.phase_status_cell_counts)
        return dict(store_bytes=Path(store_path).stat().st_size,write_seconds=write_s,replay_seconds=replay_s,warm_direct_projection_seconds=warm_s,
                    store_cache=cache_written,warm_cache=cache_warm,chunk_size=chunk_size,replay_chunk_size=alt,lines=lines_out,phase_cell_counts=replay.phase_cell_counts.tolist(),
                    phase_mass_g=replay.phase_mass_g.tolist(),phase_volume_cm3=replay.phase_volume_cm3.tolist())
    if store is None:
        with tempfile.TemporaryDirectory(prefix='chianti-multiline-') as temp: report['full']=full(Path(temp)/'selected.h5')
    else: report['full']=full(Path(store))
    report.update(status='PASS' if all(gates.values()) else 'FAIL',gates={k:bool(v) for k,v in gates.items()},seconds=time.perf_counter()-start,peak_rss_mib=_peak_mib())
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--blackholeweather',type=Path,required=True); p.add_argument('--reference-json',type=Path,required=True)
    p.add_argument('--root',type=Path,required=True); p.add_argument('--ioneq',type=Path,required=True); p.add_argument('--abund-file',type=Path,required=True)
    p.add_argument('--composition-metallicity-solar',type=float); p.add_argument('--allow-composition-mismatch',action='store_true'); p.add_argument('--sink-radius-pc',type=float)
    p.add_argument('--line',action='append',help='ion,wavelength_A,nlevels,max_delta_A; repeat')
    p.add_argument('--chunk-size',type=int,default=65536); p.add_argument('--random-samples',type=int,default=128)
    p.add_argument('--logt-step',type=float,default=.0125); p.add_argument('--logne-step',type=float,default=.125); p.add_argument('--max-grid-points',type=int,default=100000)
    p.add_argument('--grid-tolerance',type=float,default=.01); p.add_argument('--fov-kpc',type=float,default=20); p.add_argument('--bins',type=int,default=256)
    p.add_argument('--store',type=Path,help='Retain shared HDF5; default temporary store is removed'); p.add_argument('--map-out',type=Path,default=Path('multiline_maps.npz'))
    p.add_argument('--samples-only',action='store_true',help='Quick check, not full M11.8 acceptance')
    p.add_argument('--out',type=Path,default=Path('multiline_qualification.json'))
    a=p.parse_args()
    if a.random_samples<0 or min(a.chunk_size,a.bins)<1 or not 0<a.grid_tolerance<=.01 or not np.isfinite(a.fov_kpc) or a.fov_kpc<=0: p.error('Invalid sample/geometry/grid tolerance settings')
    if a.map_out.suffix.lower()!='.npz': p.error('--map-out must be NPZ')
    if any(x is not None and x.exists() for x in (a.out,a.store,None if a.samples_only else a.map_out)): p.error('Choose new output paths')
    specs=[]
    for item in a.line or DEFAULT_LINES:
        ion,w,n,d=item.split(','); specs.append(synth.LineSpec(ion,float(w),int(n),float(d)))
    comp=synth.Composition.from_chianti(a.abund_file); ref=json.loads(a.reference_json.read_text())['blackholeweather']
    settings=dict(root=a.root,ioneq_path=a.ioneq,pop_solver='numpy',bounds='mask',sink_radius_pc=a.sink_radius_pc,
        composition_metallicity_solar=a.composition_metallicity_solar,allow_composition_mismatch=a.allow_composition_mismatch,
        logt_step=a.logt_step,logne_step=a.logne_step,max_grid_points=a.max_grid_points)
    try: report=qualify(a.blackholeweather,ref,comp,specs,settings,chunk_size=a.chunk_size,random_samples=a.random_samples,
                    grid_tolerance=a.grid_tolerance,fov_kpc=a.fov_kpc,bins=a.bins,store=a.store,map_out=a.map_out,samples_only=a.samples_only)
    except Exception as e:
        import traceback
        traceback.print_exc(); report=dict(status='FAIL',error=f'{type(e).__name__}: {e}')
    with a.out.open('x') as f: json.dump(report,f,indent=2,allow_nan=False); f.write('\n')
    print(json.dumps(report,indent=2,allow_nan=False)); print('M11.8:',report['status'])
    return 0 if report['status'] in ('PASS','SAMPLE_ONLY_PASS') else 1


if __name__=='__main__': raise SystemExit(main())
