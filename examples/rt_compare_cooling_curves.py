#!/usr/bin/env python3
"""Generate CIE cooling comparison CSV, JSON and PNG/EPS/PDF plots.
Without --chianti-root only the actual GF2012/archived-superwind reference
is evaluated. No modern curve is fabricated in that mode.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
from chianti_tools import rt
from chianti_tools.rt.cooling_comparison import PROCESSES
ROOT=Path(__file__).resolve().parents[1]
REF=ROOT/'qualification/private/m12_5/m12_5i1/superwind_reference'
PRIORITY=(1,2,6,7,8,10,12,14,16,26)

def calculate(db=None):
    l=rt.IonLayout(PRIORITY); t=np.geomspace(1e4,1e8,81)
    gf=rt.GnatFerlandCooling(ROOT/'atomic/cooling'); legacy=rt.superwind_cie_fractions(l,t,REF/'cie_ion_fractions')
    populations={'superwind':legacy}; kw={}
    if db is not None:
        grid=np.unique(np.r_[np.geomspace(1e4,1e8,801),t]); print('Preparing warm CEL/DI/EA and electron balance tables',flush=True)
        b=rt.RobustChiantiCooling(db).prepare_table(l,grid,missing='partial',exclude_inverted_radiative=True,generalized_metastable=True)
        rates=rt.ChiantiElectronRates(db).prepare_table(l,grid,fit_policy='full',di_interpolation='local_pchip',di_negative='error',recombination='prefer_total',quadrature='split',ngl=24,temperature_scope='nonrelativistic')
        C,R=rates.evaluate_balance(t)
        populations['modern_cie']=rt.solve_equilibrium(l,t,np.ones(len(t)),np.ones(len(PRIORITY)),C,R,photoionization_s=np.zeros(l.nstages),threads=1).state.fractions
        rec=rt.RecombinationThermalLosses(db).evaluate(l,t,missing='partial',total_policy='omit'); cont=rt.ChiantiContinuumLosses(db); rec,used=cont.apply_mao(rec,unavailable='derivative'); gaunt,clip=cont.gaunt_factor(l,t,outside='clip')
        kw=dict(baseline=b,recombination=rec,gaunt=gaunt,mao_used=used,gaunt_outside=clip)
    out={}
    for name in ('ism','gass10','gnat'):
        a=rt.read_superwind_abundance(REF/'abundances.dat',name)
        for pop,f in populations.items():
            st=rt.PlasmaState(l,t,np.ones(len(t)),a[np.array(PRIORITY)-1],f)
            out[name+'_'+pop]=rt.compare_cooling(st,gf,abundance_30=a,**kw)
    return out

def write(out,dest):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    dest.mkdir(parents=True,exist_ok=True)
    (dest/'curves.json').write_text(json.dumps({k:{n:np.asarray(v).tolist() for n,v in d.items()} for k,d in out.items()},allow_nan=False)+'\n')
    for name,d in out.items():
        cols={k:v for k,v in d.items() if np.ndim(v)==1 and len(v)==len(d['temperature_K']) and k not in ('missing_cel','partial_cel','total_override')}
        if 'modern_process' in d: cols.update({p:d['modern_process'][:,i] for i,p in enumerate(PROCESSES)})
        with (dest/(name+'.csv')).open('w') as f:
            w=csv.writer(f);w.writerow(cols);w.writerows(zip(*cols.values()))
        fig,ax=plt.subplots(2 if 'ratio' in d else 1,1,figsize=(8,7 if 'ratio' in d else 5),squeeze=False,sharex=True); a=ax[0,0];t=d['temperature_K']
        for k,label in [('gf_same','GF2012 same populations (10)'),('gf_published','GF2012 published CIE (10)'),('gf_published_30','GF2012 published CIE (30)'),('gf_same_plus_published_extra','GF2012 same + published extra (30)'),('modern_total','Modern partial (10)')]:
            if k in d:a.loglog(t,d[k],label=label)
        if 'modern_process' in d:
            for i,p in enumerate(PROCESSES):a.loglog(t,np.where(d['modern_process'][:,i]>0,d['modern_process'][:,i],np.nan),ls=':',label=p.upper())
            ax[1,0].semilogx(t,d['ratio']);ax[1,0].axhline(1,ls='--',color='gray');ax[1,0].set_ylabel('Modern / GF2012 same')
        a.set_ylabel(r'$\Lambda$ [erg cm$^3$ s$^{-1}$]');a.set_title(name.replace('_',' '));a.legend(fontsize=8,ncol=2,framealpha=1.0);ax[-1,0].set_xlabel('Temperature [K]');fig.tight_layout()
        for ext in ('png','eps','pdf'):fig.savefig(dest/(name+'.'+ext),dpi=160)
        plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chianti-root',type=Path);p.add_argument('--out-dir',type=Path,default=Path('m12_5i1-curves'));a=p.parse_args();write(calculate(a.chianti_root),a.out_dir)
