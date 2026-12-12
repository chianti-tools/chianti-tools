#!/usr/bin/env python3
"""Matched-state spherical thermal cooling; actual GF2012 with optional CHIANTI.

This example consumes the separately preserved uniform 1D benchmark. It never
solves new ionization fractions, reconstructs a radiation spectrum, or infers
applied source-step energy from the historical instantaneous diagnostics.
"""
import argparse
import csv
import json
import time
from pathlib import Path
import numpy as np
from chianti_tools import rt
from chianti_tools.rt.cooling_comparison import PROCESSES
from chianti_tools.rt.superwind_audit import (Z_PRIORITY, HistoricalCooling, read_input, sha256)
from chianti_tools.rt.superwind_cooling import POLICIES, _rel

ROOT=Path(__file__).resolve().parents[1]
PRIVATE=ROOT/'qualification/private/m12_5'
MODELS=('adiabatic','cie','nei','nei_pie','nei_pie_rt')
ANCHOR=PRIVATE/'m12_5i2/workstation_final/m12_5i2.json'


def prepare_modern(db):
    """One accepted warm low-density CEL/DI/EA table for all runs."""
    l=rt.IonLayout(Z_PRIORITY)
    # Accepted 801-node warm base grid plus exact historical AGN anchor.
    # The 81 CIE nodes are nominally every tenth base node; do not insert
    # separately rounded near-duplicate knots (log spacings could vanish).
    t_anchor=json.loads((PRIVATE/'m12_5g1/workstation_final/m12_5g1.json').read_text())['agn']['temperature_K']
    grid=np.unique(np.r_[np.geomspace(1e4,1e8,801),t_anchor])
    print('Preparing shared warm CEL/DI/EA table (once)',flush=True)
    b=rt.RobustChiantiCooling(db).prepare_table(l,grid,missing='partial',exclude_inverted_radiative=True,generalized_metastable=True)
    return b,rt.RecombinationThermalLosses(db),rt.ChiantiContinuumLosses(db)


def independent_gf(snapshot, result, historical):
    """Independent log-knot evaluation on *all* selected cells, including zeros."""
    s=snapshot.plasma_state; m=result['evaluated']; t=result['evaluation_temperature_K'][m]
    if not len(t): return 0.
    logs=np.log(t); g=np.log(historical.grid); coeff=[]
    for z in s.layout.atomic_numbers:
        table=historical.tables[z]
        coeff.extend(np.exp(np.interp(logs,g,np.log(table[:,q+1]))) for q in range(z+1))
    a=np.repeat(s.abundance_per_H,np.diff(s.layout.offsets)); f=s.fractions[m]
    q=np.concatenate([np.arange(z+1) for z in s.layout.atomic_numbers]); nh=s.hydrogen_density_cm3[m]
    n=nh[:,None]*f*a; ne=np.sum(n*q,axis=1)
    ion=n*ne[:,None]*np.asarray(coeff).T
    return max(_rel(ion,result['power']['gf_ion'][m]),_rel(ion.sum(1),result['power']['gf_same'][m]))


def summarize(snapshot, result, historical):
    """Compact all-time records; preserve process, element and ionic integrals."""
    v=snapshot.volume_cm3; hist=result['historical']; s=snapshot.plasma_state
    row=dict(time_Myr=snapshot.time_Myr,cycles=snapshot.cycles,cells=len(v),
        fraction_origin=snapshot.fraction_origin,full_volume_cm3=float(v.sum()),
        full_mass_g=float(v@snapshot.density_g_cm3),floor_ambiguous_cells=int(snapshot.masks['floor_ambiguous'].sum()),
        historical_power_erg_s={k:float(v@hist[k]) for k in ('stored_cooling','stored_heating','historical_cooling','historical_printed_cooling')},
        historical_relative_error=_rel(hist['historical_cooling'],hist['stored_cooling']),
        historical_lambda_error=_rel(hist['historical_lambda'],snapshot.diagnostics['cooling_lambda']),policies={})
    if snapshot.ionization_mode=='cie':
        tc=np.maximum(s.temperature_K,historical.grid[0]);grid=historical.grid
        lam=np.exp(np.interp(np.log(tc),np.log(grid),np.log(historical.aggregate)))
        high=tc>grid[-1];lam[high]*=np.sqrt(tc[high]/grid[-1])
        row['printed_direct_error']=_rel(np.where(hist['historical_active'],lam,0.),hist['historical_printed_lambda'])
    else:row['printed_direct_error']=_rel(hist['historical_lambda'],hist['historical_printed_lambda'])
    for name,d in result['policies'].items():
        m=d['evaluated'];integ={k:np.asarray(x).tolist() for k,x in d['integrated'].items()};
        err=max(_rel(np.sum(integ['gf_ion']),integ['gf_same']),_rel(np.sum(integ['gf_element']),integ['gf_same']))
        checks=dict(d['checks'],independent_GF_error=independent_gf(snapshot,d,historical),integrated_GF_error=err)
        p=dict(coverage=d['coverage'],substituted_cells=int(d['boundary_substituted'].sum()),
            maximum_temperature_shift_K=float(np.max(abs(d['evaluation_temperature_K'][m]-s.temperature_K[m]),initial=0.)),
            evaluated_power_erg_s=integ,checks=checks,
            gf_integrated_ratio_to_published_extra=(integ['gf_same']/integ['gf_same_plus_published_extra'] if integ['gf_same_plus_published_extra']>0 else None))
        if 'modern_total' in integ:
            p['checks']['integrated_modern_error']=max(_rel(np.sum(integ['modern_process']),integ['modern_total']),_rel(np.sum(integ['modern_element']),integ['modern_total']),_rel(np.sum(integ['modern_ion']),integ['modern_total']))
            p['integrated_modern_GF_ratio']=integ['modern_total']/integ['gf_same'] if integ['gf_same']>0 else None
            p['ratio_min']=float(np.nanmin(d['ratio'])) if m.any() else None;p['ratio_max']=float(np.nanmax(d['ratio'])) if m.any() else None
            if m.any():
                masks=d['atomic_masks'];p['atomic_masks']={k:np.asarray(masks[k]).tolist() for k in ('missing_cel','partial_cel','missing_moment','total_override')}
                p['mao_nodes_by_stage']=masks['mao_used'][m].sum(0).tolist();p['gaunt_outside_nodes_by_stage']=masks['gaunt_outside'][m].sum(0).tolist()
                p['mao_on_TR']=bool(masks['mao_used'][:,masks['total_override']].any())
        # Mass and volume are valid partial sums even for an empty selection.
        p['checks']['coverage_integral_error']=max(_rel(d['cumulative_volume_cm3'][-1],v[m].sum()),_rel(d['cumulative_mass_g'][-1],(v*snapshot.density_g_cm3)[m].sum()))
        # Independently certify the selection and evaluation temperatures.
        t=s.temperature_K;warm=(t>=1e4)&(t<=1e8);near=snapshot.masks['floor_ambiguous']&(abs(t/1e4-1)<=1e-6)
        expected=warm if name=='strict_warm' else warm|near
        target=np.where(near,1e4,t) if name=='floor_boundary' else t
        p['temperature_policy_ok']=bool(np.array_equal(m,expected) and np.array_equal(d['evaluation_temperature_K'][m],target[m]) and np.isnan(d['evaluation_temperature_K'][~m]).all() and all(np.isnan(x[~m]).all() for x in d['power'].values()))
        row['policies'][name]=p
    return row


def write_radial(snapshot, result, dest, prefix, *, arrays=True):
    """Final profiles, integrated ionic arrays, masks and reproducible NPZ data.

    CSV column names explicitly encode units. IEEE NaN = not evaluated. No
    physical value is inferred from a missing temperature-domain evaluation.
    """
    s=snapshot.plasma_state
    for policy,d in result['policies'].items():
        base=dest/(prefix+'_'+policy)
        cols=dict(radius_pc=snapshot.radius_pc,inner_pc=snapshot.inner_pc,outer_pc=snapshot.outer_pc,volume_cm3=snapshot.volume_cm3,
            hydro_temperature_K=s.temperature_K,evaluation_temperature_K=d['evaluation_temperature_K'],nH_cm3=s.hydrogen_density_cm3,
            ne_ionic_cm3=snapshot.ne_ionic_cm3,ne_historical_cm3=snapshot.ne_historical_cm3,evaluated=d['evaluated'].astype(int),floor_ambiguous=snapshot.masks['floor_ambiguous'].astype(int),boundary_substituted=d['boundary_substituted'].astype(int),
            cumulative_evaluated_mass_g=d['cumulative_mass_g'],cumulative_evaluated_volume_cm3=d['cumulative_volume_cm3'])
        cols.update({'full_'+k+'_erg_cm_minus3_s':x for k,x in result['historical'].items() if k in ('stored_cooling','stored_heating','stored_net','historical_cooling','historical_printed_cooling')})
        cols.update({'power_'+k+'_erg_cm_minus3_s':x for k,x in d['power'].items() if x.ndim==1})
        cols.update({'coefficient_'+k+'_erg_cm3_s':x for k,x in d['coefficient'].items() if x.ndim==1})
        cols.update({'cumulative_'+k+'_erg_s':x for k,x in d['cumulative'].items() if x.ndim==1})
        if 'modern_process' in d['power']:
            cols['modern_GF_ratio']=d['ratio']
            for i,p in enumerate(PROCESSES):
                cols['power_'+p+'_erg_cm_minus3_s']=d['power']['modern_process'][:,i];cols['cumulative_'+p+'_erg_s']=d['cumulative']['modern_process'][:,i]
        with base.with_suffix('.csv').open('w') as f:
            w=csv.writer(f);w.writerow(cols);w.writerows(zip(*cols.values()))
        if arrays:
            np.savez_compressed(base.with_suffix('.npz'),**cols,
                atomic_numbers=s.layout.atomic_numbers,abundance_per_H=s.abundance_per_H,fractions=s.fractions,
                **{'power_'+k:x for k,x in d['power'].items() if x.ndim>1},
                **{'integral_'+k:x for k,x in d['integrated'].items()},
                **{'atomic_mask_'+k:x for k,x in d.get('atomic_masks',{}).items()})


def plot_radial(snapshot, result, dest, prefix):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    s=snapshot.plasma_state;r=snapshot.radius_pc; p=result['policies'];d=p['floor_boundary'];h=result['historical']
    fig,ax=plt.subplots(4,1,figsize=(8,10),sharex=True)
    positive=lambda x:np.where(np.asarray(x)>0,x,np.nan)
    ax[0].loglog(r,s.temperature_K,label='Hydro T');ax[0].loglog(r,d['evaluation_temperature_K'],ls=':',label='Floor-boundary T');ax[0].set_ylabel('T [K]');ax[0].legend(framealpha=1.)
    ax[1].loglog(r,s.hydrogen_density_cm3,label='H nuclei');ax[1].loglog(r,positive(snapshot.ne_ionic_cm3),label='Ionic electrons');ax[1].loglog(r,positive(snapshot.ne_historical_cm3),ls=':',label='Historical electrons');ax[1].set_ylabel(r'Density [cm$^{-3}$]');ax[1].legend(framealpha=1.)
    for k,label in [('stored_cooling','Stored historical GF'),('historical_printed_cooling','Printed-knot historical GF')]:ax[2].loglog(r,positive(h[k]),label=label)
    ax[2].loglog(r,positive(d['power']['gf_same']),label='Matched GF (10)')
    ax[2].loglog(r,positive(p['strict_warm']['power']['gf_same']),ls='--',label='Matched GF, strict warm')
    if 'modern_total' in d['power']:
        ax[2].loglog(r,positive(d['power']['modern_total']),label='Modern partial (10)')
        for i,k in enumerate(PROCESSES):ax[2].loglog(r,positive(d['power']['modern_process'][:,i]),ls=':',label=k.upper(),lw=.8)
        ax[3].semilogx(r,d['ratio'],label='Floor-boundary');ax[3].semilogx(r,p['strict_warm']['ratio'],ls='--',label='Strict warm');ax[3].axhline(1,color='gray',ls=':');ax[3].set_ylabel('Modern / matched GF');ax[3].legend(framealpha=1.)
    else:
        ax[3].semilogx(r,np.divide(d['coefficient']['gf_same'],d['coefficient']['gf_same_plus_published_extra'],out=np.full(len(r),np.nan),where=d['evaluated']),label='Matched 10 / hybrid 30');ax[3].set_ylabel('GF coefficient ratio');ax[3].legend(framealpha=1.)
    ax[2].set_ylabel(r'Cooling [erg cm$^{-3}$ s$^{-1}$]');ax[2].legend(fontsize=7,ncol=2,framealpha=1.);ax[3].set_xlabel('Radius [pc]');fig.suptitle(prefix.replace('_',' ')+' — '+f'{snapshot.time_Myr:g} Myr');fig.tight_layout()
    for ext in ('png','eps','pdf'):fig.savefig(dest/(prefix+'_radial.'+ext),dpi=150)
    plt.close(fig)
    fig,ax=plt.subplots(2,1,figsize=(8,6),sharex=True)
    for policy,rd in p.items():
        ls='-' if policy=='floor_boundary' else '--'
        for name in ('gf_same','modern_total'):
            if name in rd['cumulative']:ax[0].loglog(snapshot.outer_pc,positive(rd['cumulative'][name]),ls=ls,label=name+' '+policy)
        ax[1].semilogx(snapshot.outer_pc,rd['cumulative_mass_g']/np.sum(snapshot.volume_cm3*snapshot.density_g_cm3),ls=ls,label=policy+' mass')
        ax[1].semilogx(snapshot.outer_pc,rd['cumulative_volume_cm3']/snapshot.volume_cm3.sum(),ls=ls,label=policy+' volume',lw=.8)
    ax[0].loglog(snapshot.outer_pc,positive(np.cumsum(h['stored_cooling']*snapshot.volume_cm3)),label='Historical stored (all cells)',color='gray')
    ax[0].set_ylabel('Evaluated power [erg/s]');ax[0].legend(fontsize=8,framealpha=1.);ax[1].set_ylabel('Cumulative coverage / full domain');ax[1].set_xlabel('Outer shell face [pc]');ax[1].legend(fontsize=8,framealpha=1.);fig.tight_layout()
    for ext in ('png','eps','pdf'):fig.savefig(dest/(prefix+'_cumulative.'+ext),dpi=150)
    plt.close(fig)


def write_history(records,dest,*,plots=True):
    cols=['run','snapshot','time_Myr','policy','cells','evaluated_cells','cell_fraction','volume_fraction','mass_fraction','substituted_cells','full_stored_cooling_erg_s','full_stored_heating_erg_s','selected_stored_cooling_erg_s','selected_historical_cooling_erg_s','selected_historical_printed_cooling_erg_s','gf_same_erg_s','gf_published_30_erg_s','gf_same_plus_published_extra_erg_s','modern_total_erg_s','modern_GF_ratio']+[k+'_erg_s' for k in PROCESSES]
    with (dest/'integrated_history.csv').open('w') as f:
        w=csv.writer(f);w.writerow(cols)
        for run,rows in records.items():
            for r in rows:
                for policy,d in r['policies'].items():
                    c=d['coverage'];x=d['evaluated_power_erg_s'];h=r['historical_power_erg_s'];w.writerow([run,r['snapshot'],r['time_Myr'],policy,r['cells'],c['cells'],c['cell_fraction'],c['volume_fraction'],c['mass_fraction'],d['substituted_cells'],h['stored_cooling'],h['stored_heating'],x['stored_cooling'],x['historical_cooling'],x['historical_printed_cooling'],x['gf_same'],x['gf_published_30'],x['gf_same_plus_published_extra'],x.get('modern_total'),d.get('integrated_modern_GF_ratio'),*x.get('modern_process',[None]*6)])
    if not plots:return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,1,figsize=(8,7),sharex=True)
    for run,rows in records.items():
        if not run.startswith('production/'):continue
        label=run.split('/')[-1];ts=[r['time_Myr'] for r in rows];data=[r['policies']['floor_boundary']['evaluated_power_erg_s'] for r in rows]
        line,=ax[0].semilogy(ts,np.where(np.array([x['gf_same'] for x in data])>0,[x['gf_same'] for x in data],np.nan),label=label+' GF')
        if 'modern_total' in data[0]:ax[0].semilogy(ts,np.where(np.array([x['modern_total'] for x in data])>0,[x['modern_total'] for x in data],np.nan),ls='--',color=line.get_color(),label=label+' modern')
        ax[1].plot(ts,[r['policies']['strict_warm']['coverage']['mass_fraction'] for r in rows],color=line.get_color(),label=label)
    ax[0].set_ylabel('Boundary evaluated power [erg/s]');ax[0].legend(fontsize=7,ncol=2,framealpha=1.);ax[1].set_ylabel('Strict warm mass coverage');ax[1].set_xlabel('Time [Myr]');ax[1].legend(fontsize=7,framealpha=1.);fig.tight_layout()
    for ext in ('png','eps','pdf'):fig.savefig(dest/('integrated_history.'+ext),dpi=150)
    plt.close(fig)


def calculate(benchmark_root,runs_root,dest,*,modern=None,plots=True,final_only=False):
    """Process one snapshot at a time; final profiles and all-time integral records."""
    dest=Path(dest);dest.mkdir(parents=True,exist_ok=True);bench=Path(benchmark_root);runs=Path(runs_root)
    ab=bench/'atomic/abundances.dat';aa=rt.read_superwind_abundance(ab,'ism');gf=rt.GnatFerlandCooling(bench/'atomic/cooling');historical=HistoricalCooling(bench/'atomic',aa)
    records={};hashes={};input_hashes={};sources={}
    for stage in ('production','smoke'):
        for model in MODELS:
            key=stage+'/'+model;folder=runs/key;cfg=read_input(folder/'input.in');prims=sorted(folder.glob('superwind.prim.*.athdf'));uovs=sorted(folder.glob('superwind.uov.*.athdf'))
            if not prims or len(prims)!=len(uovs):raise ValueError('missing paired snapshots '+key)
            pairs=list(zip(prims,uovs));pairs=pairs[-1:] if final_only else pairs;rows=[];records[key]=rows
            start=time.perf_counter();print(f'{key}: {len(pairs)} snapshots',flush=True)
            for i,(prim,uov) in enumerate(pairs):
                if prim.name.replace('.prim.','.')!=uov.name.replace('.uov.','.'):raise ValueError('mismatched snapshot names')
                s=rt.read_superwind_state(prim,uov,folder/'input.in',ab)
                for path,tag in ((prim,'prim'),(uov,'uov')):hashes[str(path.relative_to(runs))]=s.provenance[tag]
                input_hashes[key]=s.provenance['input'];result=rt.compare_superwind_cooling(s,gf,historical,cfg,modern=modern)
                row=summarize(s,result,historical);row['snapshot']=prim.name;rows.append(row)
                for name,h in result.get('modern_source_sha256',{}).items():
                    if name in sources and sources[name]!=h:raise ValueError('atomic source changed during evaluation: '+name)
                    sources[name]=h
                if i==len(pairs)-1:
                    prefix=key.replace('/','_')+'_final';write_radial(s,result,dest,prefix,arrays=stage=='production')
                    if plots and stage=='production':plot_radial(s,result,dest,prefix)
                if (i+1)%5==0 or i==len(pairs)-1:print(f'  {key}: {i+1}/{len(pairs)}',flush=True)
            print(f'  {key}: {time.perf_counter()-start:.2f} s',flush=True)
            # Checkpoint completed records without claiming resume support.
            (dest/'records.json').write_text(json.dumps(records,allow_nan=False)+'\n')
    write_history(records,dest,plots=plots)
    return records,dict(snapshot_sha256=hashes,input_hashes=input_hashes,abundance_sha256=sha256(ab),modern_source_sha256=sources,gf_source_sha256=dict(gf.source_sha256))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('benchmark-root','runs-root'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--chianti-root',type=Path);p.add_argument('--out-dir',type=Path,default=Path('m12_5i5-radial'));p.add_argument('--no-plots',action='store_true');p.add_argument('--final-only',action='store_true',help='exploratory final snapshots only, not full qualification');a=p.parse_args()
    modern=prepare_modern(a.chianti_root) if a.chianti_root else None
    r,meta=calculate(a.benchmark_root,a.runs_root,a.out_dir,modern=modern,plots=not a.no_plots,final_only=a.final_only)
    (a.out_dir/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
