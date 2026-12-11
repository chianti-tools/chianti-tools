#!/usr/bin/env python3
"""Qualify supplied-rate equilibrium against independent stationary matrices.
Raw database parity is a separate gate, not inferred from this qualification.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from chianti_tools import rt
from audit_m12_1 import verify_frozen_source
ROOT=Path(__file__).resolve().parents[2]

def dense(layout,c,r,g,jumps,j,ne):
    out=[]
    for z,lo,hi in zip(layout.atomic_numbers,layout.offsets[:-1],layout.offsets[1:]):
        Q=np.zeros((z+1,z+1))
        for q in range(z):Q[q+1,q]+=ne*c[lo+q]+g[lo+q];Q[q,q+1]+=ne*r[lo+q+1]
        for k,(zz,q,u) in enumerate(jumps):
            if zz==z:Q[u,q]+=j[k]
        Q-=np.diag(Q.sum(axis=0));scale=np.max(np.abs(Q))
        if scale==0:raise ValueError('degenerate dense reference')
        Q/=scale;row=np.argmax(np.abs(Q.diagonal()));Q[row,:]=1.;b=np.zeros(z+1);b[row]=1.;out.extend(np.linalg.solve(Q,b))
    return np.array(out)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--rate-comparison',type=Path,required=True);p.add_argument('--sed-dir',type=Path,required=True);p.add_argument('--threads',type=int,default=1);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    table=rt.ElectronRateTable.from_comparison(a.rate_comparison);l=table.layout;t=table.temperature_K;ab=np.array([1.,.085,2.7e-4,6.8e-5,4.9e-4,8.5e-5,4e-5,3.2e-5,1.3e-5,3.2e-5]);c,rr,dr=table.evaluate(t);r=rr+dr
    dark=rt.solve_equilibrium(l,t,np.ones(len(t)),ab,c,r,photoionization_s=np.zeros(l.nstages),threads=a.threads)
    # independent adjacent equilibrium using log ratios, rather than native recurrence implementation
    err=0.
    for z,lo,hi in zip(l.atomic_numbers,l.offsets[:-1],l.offsets[1:]):
        with np.errstate(divide='ignore'):
            w=np.column_stack((np.zeros(len(t)),np.cumsum(np.log(c[:,lo:hi-1])-np.log(r[:,lo+1:hi]),axis=1)))
        w=np.exp(w-np.max(w,axis=1,keepdims=True));w/=w.sum(axis=1,keepdims=True);err=max(err,float(np.max(np.sum(np.abs(w-dark.state.fractions[:,lo:hi]),axis=1))))
    data=rt.PhotoCrossSections(ROOT/'atomic');grid=rt.EnergyGrid.logarithmic(1,1e5,512,thresholds_eV=data.thresholds(l));branches=rt.AugerProbabilities(ROOT/'atomic/auger/table2').kernels(data,l,grid,missing='single');d=a.sed_dir
    specs={'stellar':rt.SED.from_starburst99(d/'standard.spectrum1',age_myr=1),'agn':rt.SED.from_shape(d/'pg1211_spectrum.dat',format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)}
    results={};maxdense=0.;maxcharge=0.;exact=True
    for name,sed in specs.items():
        pos=np.column_stack((np.geomspace(1,1e4,len(t)),np.zeros(len(t)),np.zeros(len(t))));field=rt.PointSource(sed).thin_field(pos,grid);g,j=branches.rates(field,threads=a.threads);nh=np.full(len(t),100.)
        kw=dict(photoionization_s=g,upward_jumps=branches.upward_jumps,jump_rates_s=j)
        sol=rt.solve_equilibrium(l,t,nh,ab,c,r,threads=a.threads,**kw);serial=rt.solve_equilibrium(l,t,nh,ab,c,r,threads=1,**kw)
        exact=exact and np.array_equal(sol.state.fractions,serial.state.fractions) and np.array_equal(sol.electron_density_cm3,serial.electron_density_cm3)
        e=0.
        for i in range(len(t)):
            ref=dense(l,c[i],r[i],g[i],branches.upward_jumps,j[i],sol.electron_density_cm3[i]);e=max(e,float(np.sum(np.abs(ref-sol.state.fractions[i]))))
        maxdense=max(maxdense,e);charge=float(np.max(sol.relative_charge_error));maxcharge=max(maxcharge,charge)
        results[name]={'cells':len(t),'max_dense_L1':e,'max_relative_charge_error':charge,'ne_range_cm3':list(map(float,[sol.electron_density_cm3.min(),sol.electron_density_cm3.max()]))}
    frozen=verify_frozen_source();gates={'frozen':frozen['pass'],'exact_table_nodes':all(np.array_equal(x,y) for x,y in zip((c,rr,dr),(table.collisional_cm3_s,table.rr_cm3_s,table.dr_cm3_s))),'dark_CIE_reference_recurrence':err<1e-12,'dense_matrix_reference':maxdense<1e-8,'charge_neutrality':maxcharge<2e-10,'thread_reproducibility':exact}
    out={'gates':gates,'frozen':frozen,'source_sha256':hashlib.sha256(a.rate_comparison.read_bytes()).hexdigest(),'raw_fit_parity':'not evaluated by this qualifier','dark_max_element_L1':err,'spectra':results,'auger_jumps':len(branches.upward_jumps),'missing_auger_shells_assumed_single':len(branches.missing_shells),'temperature_range_K':[float(t[0]),float(t[-1])],'scope':'Supplied rates only; illustrative abundances and optically thin fields; no thermal balance, no coupled secondary feedback.'}
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2));print(f'{sum(gates.values())}/{len(gates)} gates passed');raise SystemExit(0 if all(gates.values()) else 1)
if __name__=='__main__':main()
