#!/usr/bin/env python3
"""Matched-population PIE cooling at prescribed T, with separate FS10 heating.

Actual curves require the full CHIANTI 11.0.2 database. The archived AGN state
is replayed at its exact temperature, not a new thermal root. One prepared
rate table and one low-density cooling table are reused for every case.
"""
import argparse
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import time
import numpy as np
from chianti_tools import rt
from chianti_tools.rt.cooling_comparison import PROCESSES
from rt_compare_cooling_curves import ROOT, REF, PRIORITY, write as write_curves

SED_DIR = ROOT/'qualification/private/sed_reference'
ANCHOR = ROOT/'qualification/private/m12_5/m12_5e/workstation_final/m12_5e.json'
HISTORICAL_ABUNDANCE = np.array([1.,.085,2.7e-4,6.8e-5,4.9e-4,8.5e-5,4e-5,3.2e-5,1.3e-5,3.2e-5])
STATIC = {'missing_cel','partial_cel','missing_moment','total_override'}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def anchor_record():
    return json.loads(ANCHOR.read_text())['cases']['agn']['roots'][0]['solution']


def concatenate(rows):
    """Join only cell-major data; verify that static atomic masks agree."""
    if not rows or any(set(r)!=set(rows[0]) for r in rows):
        raise ValueError('inconsistent PIE batches')
    out={}
    for k in rows[0]:
        if k in STATIC:
            if not all(np.array_equal(r[k],rows[0][k]) for r in rows):
                raise ValueError(f'atomic mask changed between batches: {k}')
            out[k]=rows[0][k]
        else:
            out[k]=np.concatenate([r[k] for r in rows],axis=0)
    return out


def _slice_moments(r, sl):
    return replace(r, **{k:getattr(r,k)[sl] for k in ('temperature_K','rr_rate','dr_rate','rr_loss','dr_loss')})


def calculate(db, *, threads=8, batch_size=4, out_dir=None):
    if threads<1 or batch_size<1: raise ValueError('positive threads and batch size required')
    db=Path(db); ar=ROOT/'atomic'; l=rt.IonLayout(PRIORITY)
    cie_grid=np.geomspace(1e4,1e8,81); t=cie_grid[::2]; anchor=anchor_record(); ta=np.array([anchor['temperature_K']])
    aa=rt.read_superwind_abundance(REF/'abundances.dat','ism'); ab=aa[np.array(PRIORITY)-1]
    gf=rt.GnatFerlandCooling(ar/'cooling')
    start=time.perf_counter(); print('Preparing shared CEL/DI/EA and electron rate tables',flush=True)
    baseline=rt.RobustChiantiCooling(db).prepare_table(l,np.unique(np.r_[np.geomspace(1e4,1e8,801),ta,cie_grid]),missing='partial',exclude_inverted_radiative=True,generalized_metastable=True)
    provider=rt.ChiantiElectronRates(db)
    rate=provider.prepare_table(l,np.geomspace(100.,1e8,1201),fit_policy='full',di_interpolation='local_pchip',di_negative='error',recombination='prefer_total',quadrature='split',ngl=24,temperature_scope='nonrelativistic')
    recp=rt.RecombinationThermalLosses(db); cont=rt.ChiantiContinuumLosses(db)
    def moments(ts):
        rec=recp.evaluate(l,ts,missing='partial',total_policy='omit')
        rec,used=cont.apply_mao(rec,unavailable='derivative');gaunt,clip=cont.gaunt_factor(l,ts,outside='clip')
        return rec,used,gaunt,clip
    rm=moments(t); am=moments(ta)
    print('Preparing shared Verner/KM93/FS10 radiation kernels',flush=True)
    data=rt.PhotoCrossSections(ar);ap=rt.AugerProbabilities(ar/'auger/table2');fl=rt.FluorescenceYields(ar/'auger/table3')
    ip=rt.IonizationPotentials(db);dep=rt.FS10Deposition(ar/'sec');cx=rt.ChargeExchangeFits(ar/'cx/CHXDAT.txt')
    grid=rt.EnergyGrid.logarithmic(1,1e5,2048,thresholds_eV=np.r_[rt.primary_electron_thresholds(data,l,dep.electron_edges_eV),1000.])
    rel=rt.RelaxationEnergyKernels.prepare(data,ap,fl,ip,l,grid,missing_auger='single',missing_fluorescence='partial')
    bands=rt.FS10AugerKernels.prepare(data,rt.AugerEnergyKernels.prepare(data,ap,rel,prescription='energy_balance',invalid='partial'),dep)
    star=rt.SED.from_starburst99(SED_DIR/'standard.spectrum1',age_myr=1)
    ag=rt.SED.from_shape(SED_DIR/'pg1211_spectrum.dat',format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)
    cases=[('dark',None,1000.,None,'native',False,t,ab,aa,rm),
           ('dark_cx',None,1000.,None,'reduced',True,t,ab,aa,rm),
           ('stellar',star,10.,None,'native',True,t,ab,aa,rm),
           ('agn',ag,1000.,None,'native',True,t,ab,aa,rm),
           ('hard',ag,1e6,1000.,'reduced',True,t,ab,aa,rm),
           ('agn_anchor',ag,1000.,None,'native',True,ta,HISTORICAL_ABUNDANCE,None,am)]
    outputs={}; metadata={}; checks={}
    # Independent cold/CIE validation is not repeated. Check the same case
    # powers against the established volumetric API on each batch.
    for name,sed,r,cut,method,enable_cx,ts,abund,full_abund,mm in cases:
        print(f'{name}: {len(ts)} prescribed temperature nodes (CX={enable_cx}, method={method})',flush=True)
        clock=time.perf_counter();rows=[];errors=[]
        rec,used,gaunt,clip=mm
        field1=rt.prescribed_pie_field(sed,grid,[r],cutoff_eV=cut)
        for lo in range(0,len(ts),batch_size):
            hi=min(lo+batch_size,len(ts));sl=slice(lo,hi);n=hi-lo
            field=rt.RadiationField(grid.edges_eV,np.repeat(field1.photon_intensity_cm2_s,n,axis=0),np.repeat(field1.energy_intensity_erg_cm2_s,n,axis=0))
            sol=rt.solve_coupled_equilibrium(rate,ts[sl],np.full(n,100.),abund,rel.branches,field,charge_exchange=cx if enable_cx else None,cx_outside='zero',cx_invalid='zero',cx_method=method,primary_bands=bands,deposition=dep,threads=threads)
            st=sol.equilibrium.state; rr=_slice_moments(rec,sl)
            d=rt.compare_pie_cooling(sol,gf,baseline=baseline,recombination=rr,gaunt=gaunt[sl],mao_used=used[sl],gaunt_outside=clip[sl],abundance_30=full_abund,cx=cx if enable_cx else None,ip=ip if enable_cx else None)
            g=gf.prepare_table(l).volume_rates(st); modern=rt.modern_thermal_losses(st,baseline,rr,gaunt_factor=gaunt[sl])
            def err(x,y):
                x,y=np.asarray(x),np.asarray(y);return float(np.max(abs(x-y)/np.maximum(np.maximum(abs(x),abs(y)),1e-300)))
            errors.append([err(g.total_power,d['gf_cooling_power']),err(modern.electron_cooling,d['modern_cooling_power'])])
            rows.append(d); print(f'  {name}: {hi}/{len(ts)} nodes',flush=True)
        outputs[name]=concatenate(rows);checks[name]=np.max(errors,axis=0).tolist()
        metadata[name]=dict(distance_pc=r,cutoff_eV=cut,source='none' if sed is None else 'Starburst99_1Myr' if sed is star else 'PG1211+143',composition='historical' if full_abund is None else 'superwind_ism',abundance_per_H=abund.tolist(),atomic_numbers=list(PRIORITY),cx_enabled=enable_cx,cx_method=method,photon_flux_cm2_s=float(field1.photon_intensity_cm2_s.sum()),energy_flux_erg_cm2_s=float(field1.energy_intensity_erg_cm2_s.sum()),seconds=time.perf_counter()-clock)
        if out_dir is not None:
            # Preserve completed numerical cases if a later case fails.
            Path(out_dir).mkdir(parents=True,exist_ok=True)
            (Path(out_dir)/(name+'.json')).write_text(json.dumps({k:np.asarray(v).tolist() for k,v in outputs[name].items()},allow_nan=False)+'\n')
    # Independently compare the zero-radiation, no-CX branch with direct
    # CIE recurrence; the dark+CX case is deliberately not called pure CIE.
    C,R=rate.evaluate_balance(t);f=[]
    with np.errstate(divide='ignore'):
        for a,b in zip(l.offsets[:-1],l.offsets[1:]):
            w=np.column_stack([np.zeros(len(t)),np.cumsum(np.log(C[:,a:b-1])-np.log(R[:,a+1:b]),axis=1)])
            f.append(np.exp(w-np.logaddexp.reduce(w,axis=1,keepdims=True)))
    dark_expected=np.concatenate(f,axis=1)
    # Separate exact archived-population thermal replay: independent of any
    # small differences in the newly solved fixed-T anchor populations.
    saved=rt.PlasmaState(l,ta,[100.],HISTORICAL_ABUNDANCE,[anchor['fractions']],'external')
    rec,used,gaunt,clip=am
    d=rt.compare_cooling(saved,gf,baseline=baseline,recombination=rec,gaunt=gaunt,mao_used=used,gaunt_outside=clip)
    scale=d['electron_density_cm3']*100
    checks['archived_anchor']=dict(gf=float(d['gf_same'][0]*scale[0]),modern=float(d['modern_total'][0]*scale[0]),process=(d['modern_process']*scale[:,None])[0].tolist())
    checks['dark_CIE_max_absolute']=float(np.max(abs(outputs['dark']['fractions']-dark_expected)))
    info=dict(cases=metadata,checks=checks,photon_edges_eV=grid.edges_eV.tolist(),rate_sources=dict(provider.source_sha256),relaxation_sources=dict(rel.source_sha256),cx_sha256=cx.sha256,continuum_sources=dict(cont.source_sha256),cooling_sources=dict(baseline.source_sha256),recombination_sources=dict(recp.provider.source_sha256),fs10_sources=dict(dep.source_sha256),sed_sha256={k:digest(SED_DIR/k) for k in ('standard.spectrum1','pg1211_spectrum.dat')},seconds=time.perf_counter()-start)
    return outputs,info


def write(out, info, dest):
    # The inherited coefficient plot shows explicitly labelled published CIE
    # reference curves. A separate plot gives signed partial thermal powers.
    import csv
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    dest=Path(dest);dest.mkdir(parents=True,exist_ok=True)
    write_curves({k:v for k,v in out.items() if k!='agn_anchor'},dest)
    (dest/'metadata.json').write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')
    (dest/'agn_anchor.json').write_text(json.dumps({k:np.asarray(v).tolist() for k,v in out['agn_anchor'].items()},allow_nan=False)+'\n')
    for name,d in out.items():
        if name=='agn_anchor': continue
        fig,ax=plt.subplots(2,1,figsize=(8,7),sharex=True)
        t=d['temperature_K'];p=ax[0]
        power_cols={'temperature_K':t,'electron_density_cm3':d['electron_density_cm3'],'hydrogen_density_cm3':d['hydrogen_density_cm3']}
        power_cols.update({k:d[k] for k in ('gf_cooling_power','modern_cooling_power','primary_heat','auger_heat','photoheat','gf_partial_net_heating','modern_partial_net_heating','absorbed_photon_power','signed_relaxation_remainder')})
        power_cols.update({k+'_cooling_power':d['modern_process_power'][:,i] for i,k in enumerate(PROCESSES)})
        if 'cx_potential_power' in d: power_cols['cx_potential_power']=d['cx_potential_power']
        with (dest/(name+'_powers.csv')).open('w') as f:
            w=csv.writer(f);w.writerow(power_cols);w.writerows(zip(*power_cols.values()))
        for k,label in [('gf_cooling_power','GF2012 cooling (10)'),('modern_cooling_power','Modern partial cooling (10)'),('primary_heat','Primary electron heat'),('auger_heat','Auger electron heat'),('photoheat','Total electron heat')]:
            v=d[k];p.loglog(t,np.where(v>0,v,np.nan),label=label)
        p.set_ylabel(r'Power [erg cm$^{-3}$ s$^{-1}$]');p.legend(framealpha=1,fontsize=8);p.set_title(name+' — prescribed T, no thermal root')
        for k,label in [('gf_partial_net_heating','GF2012 partial net'),('modern_partial_net_heating','Modern partial net')]:ax[1].semilogx(t,d[k],label=label)
        ax[1].axhline(0,color='gray',ls='--');ax[1].set_yscale('symlog',linthresh=1e-24);ax[1].set_ylabel('Partial net heating');ax[1].set_xlabel('Temperature [K]');ax[1].legend(framealpha=1,fontsize=8);fig.tight_layout()
        for ext in ('png','eps','pdf'):fig.savefig(dest/(name+'_heating.'+ext),dpi=160)
        plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chianti-root',required=True,type=Path);p.add_argument('--out-dir',type=Path,default=Path('m12_5i2-curves'));p.add_argument('--threads',type=int,default=8);p.add_argument('--batch-size',type=int,default=4);a=p.parse_args();out,info=calculate(a.chianti_root,threads=a.threads,batch_size=a.batch_size,out_dir=a.out_dir);write(out,info,a.out_dir)
