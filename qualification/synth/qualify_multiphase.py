#!/usr/bin/env python3
"""M11.7: raw BHW phase-partition oracle and sampled real CHIANTI CIE parity.

Full-snapshot statistics are hydro-only. Only bounded representative samples
undergo real line calculations; this is not full-snapshot CIE qualification.
"""
import argparse
import json
import time
from pathlib import Path
import h5py
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from chianti_tools.synth.readers.blackholeweather import _as_cells


def raw_reference(path, phase_edges, bounds, *, sink_radius_pc=None,
                  temperature_cut=None, max_speed_kms=None,
                  rapid_fraction_c=.01, hot_temperature_K=1e9, chunk_size=65536):
    """Independent direct HDF5 field sums; sample at most two per phase plus extrema."""
    totals={}; extrema={}; chosen={}
    def count(name,mask,rho,vol):
        vals=np.array([np.count_nonzero(mask),(rho[mask]*vol[mask]).sum(),vol[mask].sum()],float)
        totals[name]=totals.get(name,np.zeros(3))+vals
    def candidate(name,mask,score,start):
        indices=np.flatnonzero(mask)
        if not len(indices): return
        i=indices[np.argmax(score[indices])]; val=float(score[i])
        if name not in chosen or val>chosen[name][0]: chosen[name]=(val,int(start+i))
    with h5py.File(path,'r') as f:
        d=f['members']
        for start in range(0,len(d),chunk_size):
            a=d[start:start+chunk_size]
            t=a['temperature_K']; rho=a['density_g_cm3']; vol=a['source_volume_cm3']; p=a['pressure_erg_cm3']
            speed=np.linalg.norm(a['velocity_km_s'],axis=1)
            if any(not np.isfinite(x).all() or np.any(x<=0) for x in (t,rho,vol,p)) or not np.isfinite(speed).all():
                raise ValueError('Invalid raw physical fields')
            sel=np.ones(len(a),bool)
            if sink_radius_pc is not None: sel &= np.linalg.norm(a['source_center_cm']/PC,axis=1)>=sink_radius_pc
            if temperature_cut is not None: sel &= (t>=temperature_cut[0])&(t<=temperature_cut[1])
            if max_speed_kms is not None: sel &= speed<=max_speed_kms
            rapid=speed>=rapid_fraction_c*299792.458; hot=t>=hot_temperature_K
            low=t<bounds[0]; high=t>bounds[1]; ok=~(low|high)
            groups=dict(total=np.ones(len(a),bool),selected=sel,excluded=~sel,rapid=rapid,hot=hot,
                selected_rapid=sel&rapid,selected_hot=sel&hot,below_support=low,supported=ok,above_support=high,
                selected_supported=sel&ok,selected_below=sel&low,selected_above=sel&high,
                supported_rapid=ok&rapid,supported_hot=ok&hot,selected_supported_rapid=sel&ok&rapid,selected_supported_hot=sel&ok&hot)
            edges=[0.,*phase_edges,float('inf')]
            for j,(l,h) in enumerate(zip(edges[:-1],edges[1:])):
                mask=(t>=l)&(t<h)
                groups[f'phase_{j}']=mask; groups[f'selected_phase_{j}']=mask&sel
                sample=mask&sel&ok
                candidate(f'phase{j}_dense',sample,rho,start); candidate(f'phase{j}_diffuse',sample,-rho,start)
            # Additional log-temperature strata across actual line support, and extreme cells.
            bins=np.geomspace(bounds[0],bounds[1],9) if bounds[0]<bounds[1] else np.array(bounds)
            for j,(l,h) in enumerate(zip(bins[:-1],bins[1:])):
                mask=sel&ok&(t>=l)&(t<=h if j==len(bins)-2 else t<h)
                candidate(f'tbin{j}',mask,rho,start)
            for k,mask,score in [('supported_fastest',sel&ok,speed),('supported_coolest',sel&ok,-t),
                    ('supported_hottest',sel&ok,t),('below',sel&low,-t),('above',sel&high,t),('excluded',~sel,rho)]:
                candidate(k,mask,score,start)
            for k,mask in groups.items(): count(k,mask,rho,vol)
            for k,arr in [('temperature_K',t),('density_g_cm3',rho),('pressure_erg_cm3',p),('speed_kms',speed)]:
                lo,hi=float(arr.min()),float(arr.max()); old=extrema.get(k,(lo,hi)); extrema[k]=[min(old[0],lo),max(old[1],hi)]
        ids=sorted(set(i for _,i in chosen.values()))
        rows=d[ids]
    return {k:dict(cells=int(x[0]),mass_g=float(x[1]),volume_cm3=float(x[2])) for k,x in totals.items()},extrema,ids,rows


def qualify(path,reference,ev,*,phase_edges,temperature_cut,max_speed_kms,chunk_size):
    start=time.perf_counter()
    kw=dict(edges=phase_edges,temperature_bounds=ev.temperature_bounds,predicate=ev.predicate,sink_radius_pc=ev.sink_radius_pc)
    audit=synth.audit_phases(synth.iter_snapshot(path,chunk_size=chunk_size),**kw)
    raw,extrema,ids,rows=raw_reference(path,phase_edges,ev.temperature_bounds,sink_radius_pc=ev.sink_radius_pc,
                  temperature_cut=temperature_cut,max_speed_kms=max_speed_kms,chunk_size=chunk_size+13)
    report={}; gates={}; tol=1e-10
    def rel(x,y): return abs(x-y)/max(abs(y),np.finfo(float).tiny) if y else (0. if x==0 else 1.)
    for k,ref in raw.items():
        got=audit['groups'][k]
        errs={q:rel(got[q],ref[q]) for q in ('mass_g','volume_cm3')}
        report[k]=dict(count_matches=got['cells']==ref['cells'],**errs)
    gates['independent_raw_counts']=all(x['count_matches'] for x in report.values())
    gates['independent_raw_mass_volume']=all(max(x['mass_g'],x['volume_cm3'])<=tol for x in report.values())
    gates['independent_extrema']=all(np.allclose(audit['extrema'][k],v,rtol=tol,atol=0) for k,v in extrema.items())
    total=audit['groups']['total']; groups=audit['groups']
    gates['accepted_leaf_reference']=reference['status']=='PASS' and total['cells']==reference['cells'] and all(rel(total[k],reference[k])<=tol for k in ('mass_g','volume_cm3'))
    for name,parts,base in [('phases',[f'phase_{j}' for j in range(len(phase_edges)+1)],'total'),
          ('selected_phases',[f'selected_phase_{j}' for j in range(len(phase_edges)+1)],'selected'),
          ('selection',['selected','excluded'],'total'),('support',['below_support','supported','above_support'],'total'),
          ('selected_support',['selected_below','selected_supported','selected_above'],'selected')]:
        gates[name+'_partition']=sum(groups[p]['cells'] for p in parts)==groups[base]['cells'] and all(rel(sum(groups[p][k] for p in parts),groups[base][k])<=tol for k in ('mass_g','volume_cm3'))
    # Independently construct legacy hydro state from raw rows for supported samples.
    c=_as_cells(rows,synth.blackholeweather_metadata(path),str(path))
    r=ev(c)
    t=rows['temperature_K']; speed=np.linalg.norm(rows['velocity_km_s'],axis=1)
    sel=np.ones(t.shape,bool)
    if ev.sink_radius_pc is not None: sel &= np.linalg.norm(rows['source_center_cm']/PC,axis=1)>=ev.sink_radius_pc
    if temperature_cut is not None: sel &= (t>=temperature_cut[0])&(t<=temperature_cut[1])
    if max_speed_kms is not None: sel &= speed<=max_speed_kms
    lo,hi=ev.temperature_bounds; valid=sel&(t>=lo)&(t<=hi)
    expected=np.where(sel,np.where(t<lo,2,np.where(t>hi,3,1)),0)
    gates['sample_status']=np.array_equal(r.status,expected)
    gates['sample_unknown_not_zero']=bool(np.isnan(r.emissivity[~valid]).all() and np.all(r.contribution[~valid]==0))
    gates['original_temperature']=np.array_equal(c.temperature,t) and np.array_equal(r.model_temperature[valid],t[valid])
    gates['supported_sample_present']=bool(valid.any())
    err=None; positive=0
    if valid.any():
        a=rows[valid]; n=len(a)
        h=synth.HydroCells(tuple(a['source_center_cm'][:,i] for i in range(3)),tuple(a['source_width_cm'][:,i] for i in range(3)),
            tuple(a['velocity_km_s'][:,i]*1e5 for i in range(3)),a['density_g_cm3'],a['pressure_erg_cm3'],a['temperature_K'],a['source_volume_cm3'],c.time_myr,'raw oracle',c.mu)
        state=synth.plasma_state(h,ev.composition,root=ev.root,ioneq_path=ev.table.path,bounds='raise')
        line=synth.cie_model(state,root=ev.root,pop_solver=ev.pop_solver).line_emissivity(ev.ion,ev.wavelength,**ev.line_options)
        weights=a['source_volume_cm3']; ref=line.emissivity
        num=float(np.sum(np.abs(r.emissivity[valid]-ref)*weights)); den=float(np.sum(ref*weights))
        err=num/den if den else (0. if num==0 else None)
        positive=int(np.count_nonzero(ref>0))
        gates['direct_CIE_parity']=err is not None and err<=1e-10
        gates['nonzero_direct_reference']=positive>0
        gates['matched_transition']=r.provenance['matched_wavelength_A']==line.matched_wavelength
    else: gates['direct_CIE_parity']=False
    return dict(status='PASS' if all(gates.values()) else 'FAIL',gates={k:bool(v) for k,v in gates.items()},audit=audit,
                raw_partition_errors=report,provenance=r.provenance,sample_indices=ids,sample_summary=r.summary(),
                supported_sample_count=int(valid.sum()),positive_reference_samples=positive,sampled_direct_volume_weighted_L1=err,
                sample_density_range_cm3=None if not valid.any() else [float(state.electron_density.min()),float(state.electron_density.max())],seconds=time.perf_counter()-start)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--blackholeweather',type=Path,required=True); p.add_argument('--reference-json',type=Path,required=True)
    p.add_argument('--root',type=Path,required=True); p.add_argument('--ioneq',type=Path,required=True); p.add_argument('--abund-file',type=Path,required=True)
    p.add_argument('--composition-metallicity-solar',type=float); p.add_argument('--allow-composition-mismatch',action='store_true')
    p.add_argument('--sink-radius-pc',type=float); p.add_argument('--temperature-cut',type=float,nargs=2); p.add_argument('--max-speed-kms',type=float)
    p.add_argument('--phase-edges',type=float,nargs='*',default=[1e4,1e5,1e6,1e8]); p.add_argument('--chunk-size',type=int,default=65536)
    p.add_argument('--line',action='append',help='ion,wavelength_A,nlevels,max_delta_A; repeat for multiple lines')
    p.add_argument('--out',type=Path,default=Path('multiphase_qualification.json'))
    a=p.parse_args(); comp=synth.Composition.from_chianti(a.abund_file); ref=json.loads(a.reference_json.read_text())['blackholeweather']
    pred=None
    if a.temperature_cut: pred=synth.field_range('temperature',*a.temperature_cut)
    if a.max_speed_kms is not None:
        speed=synth.field_range('speed_kms',upper=a.max_speed_kms); pred=speed if pred is None else pred&speed
    lines=a.line or ['O III,5008.24,5,1','O VI,1031.93,5,0.5','O VII,21.602,10,0.05']
    results={}
    for item in lines:
        try:
            ion,w,n,d=item.split(',')
            ev=synth.MultiphaseCIE(comp,ion,float(w),root=a.root,ioneq_path=a.ioneq,bounds='mask',
                predicate=pred,sink_radius_pc=a.sink_radius_pc,allow_composition_mismatch=a.allow_composition_mismatch,
                composition_metallicity_solar=a.composition_metallicity_solar,pop_solver='numpy',nlevels=int(n),max_delta=float(d),method='direct')
            results[item]=qualify(a.blackholeweather,ref,ev,phase_edges=a.phase_edges,temperature_cut=a.temperature_cut,max_speed_kms=a.max_speed_kms,chunk_size=a.chunk_size)
        except Exception as exc: results[item]=dict(status='FAIL',error=f'{type(exc).__name__}: {exc}')
        print(item,results[item]['status'],flush=True)
    a.out.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n'); print(json.dumps(results,indent=2,allow_nan=False))
    return int(any(r['status']!='PASS' for r in results.values()))

if __name__=='__main__': raise SystemExit(main())
