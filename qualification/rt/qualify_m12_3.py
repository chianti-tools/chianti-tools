#!/usr/bin/env python3
"""Qualify native bound-free kernels against resolved quadrature and supplied states.

Tests numerical implementation and grouping, not experimental atomic accuracy,
net thermal balance, equilibrium, or transfer. The band is explicitly 1--100000 eV.
"""
import argparse,json,time
from pathlib import Path
import numpy as np
import chianti_tools as ct
from chianti_tools import rt,pie
from chianti_tools.rt.sed import EV_ERG
from chianti_tools.rt.sources import PC_CM
from audit_m12_1 import verify_frozen_source,digest,PRIORITY
ROOT=Path(__file__).resolve().parents[2]

def maxerr(a,b):
    a,b=np.asarray(a),np.asarray(b)
    if np.any((b==0)&(a!=0)): return float('inf')
    return float(np.max(np.abs(a[b!=0]/b[b!=0]-1),initial=0.))

def point_parity(data,atomic_root):
    v96=pie.parse_v96(atomic_root/'photo/verner96/photo.dat'); v95={}
    for row in pie.parse_v95(atomic_root/'photo/verner95/table1.dat'):
        v95.setdefault((row.Z,row.N),[]).append(row)
    e=np.geomspace(1,1e5,81); worst=0.; worst_h=0.; count=0
    for z in range(1,31):
        for q in range(z):
            for model in ('hybrid','subshell'):
                row=v96.get((z,z-q)) if model=='hybrid' else None
                ss=[]; hh=[]
                for E in e:
                    if row is not None and E<row.Emax:
                        s=pie.sigma_1996(E,row); h=s*max(E-row.Eth,0)*EV_ERG
                    else:
                        v=[(pie.sigma_1995(E,r),r.Eth) for r in v95[z,z-q]]
                        s=sum(x for x,_ in v); h=sum(x*max(E-t,0)*EV_ERG for x,t in v)
                    ss.append(s); hh.append(h)
                s,h=data.evaluate(z,q,e,model=model)
                worst=max(worst,maxerr(s,ss)); worst_h=max(worst_h,maxerr(h,hh)); count+=len(e)
    return dict(samples=count,ions=465,models=2,max_sigma_relative_error=worst,max_primary_relative_error=worst_h)

def quadrature_reference(data,layout,sed,order=24):
    """Gauss-Legendre in log E on atomic/SED breakpoints, no midpoint groups."""
    e=np.unique(np.r_[1.,100000.,data.thresholds(layout),sed.energy_eV]);e=e[(e>=1)&(e<=100000)]
    x,w=np.polynomial.legendre.leggauss(order); le=np.log(e); half=np.diff(le)/2; mid=(le[1:]+le[:-1])/2
    nodes=np.exp(mid[:,None]+half[:,None]*x).ravel(); weights=(half[:,None]*w).ravel()
    # dE=E*dlogE cancels the 1/E photon factor.
    phi=weights*sed.evaluate(nodes)/(EV_ERG*4*np.pi*PC_CM**2)
    rr=[]; hh=[]
    for z in layout.atomic_numbers:
        for q in range(z+1):
            s,h=data.evaluate(z,q,nodes)
            rr.append(float(np.sum(phi*s)));hh.append(float(np.sum(phi*h)))
    return np.asarray(rr),np.asarray(hh)

def evaluate_groups(data,layout,sed,grid,*,include_energy=False):
    k=data.kernels(layout,grid); field=rt.PointSource(sed).thin_field([[1,0,0]],grid,include_energy=include_energy)
    r,h=k.rates(field)
    return r[0],h[0]

def state_checks(data,layout,threads):
    g=rt.EnergyGrid.logarithmic(1,1e5,128,thresholds_eV=data.thresholds(layout));k=data.kernels(layout,g)
    rng=np.random.default_rng(12345); nc=512; nstage=layout.nstages; ng=len(g.edges_eV)-1
    a=np.r_[1.,10**rng.uniform(-6,-1,len(layout.atomic_numbers)-1)];nh=10**rng.uniform(-8,6,nc);nh[0]=0
    f=rng.random((nc,nstage))
    for e in range(len(a)):
        sl=slice(layout.offsets[e],layout.offsets[e+1]);f[:,sl]/=f[:,sl].sum(axis=1,keepdims=True)
    phi=10**rng.uniform(0,14,(nc,ng));phi[1]=0
    state=rt.PlasmaState(layout,np.full(nc,1e4),nh,a,f); field=rt.RadiationField(g.edges_eV,phi)
    den=nh[:,None]*a.repeat(np.diff(layout.offsets))*f
    op=k.opacity(state);r,h=k.rates(field);v,u=k.volume_rates(state,field)
    ref=[den@k.sigma_cm2,phi@k.sigma_cm2.T,phi@k.primary_excess_erg_cm2.T,np.sum(den*r,axis=1),np.sum(den*h,axis=1),np.sum(op*phi,axis=1)]
    err=max(maxerr(x,y) for x,y in zip([op,r,h,v,u,v],ref))
    parity=True; timings=[]
    for t in sorted(set((1,threads))):
        start=time.perf_counter();op2=k.opacity(state,threads=t);r2,h2=k.rates(field,threads=t);v2,u2=k.volume_rates(state,field,threads=t)
        timings.append({'threads':t,'wall_s':time.perf_counter()-start})
        parity=parity and all(np.array_equal(x,y) for x,y in zip([op,r,h,v,u],[op2,r2,h2,v2,u2]))
    return dict(cells=nc,stages=nstage,groups=ng,max_relative_error=err,thread_parity=parity,
                vacuum_zero=bool(not op[0].any() and v[0]==u[0]==0),dark_zero=bool(not r[1].any() and not h[1].any() and v[1]==u[1]==0),timings=timings)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--atomic-root',type=Path,default=ROOT/'atomic');p.add_argument('--sed-dir',type=Path,required=True);p.add_argument('--chianti-root',type=Path);p.add_argument('--threads',type=int,default=1);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    d=a.sed_dir; data=rt.PhotoCrossSections(a.atomic_root);layout=rt.IonLayout(PRIORITY)
    history=rt.SEDHistory.from_starburst99(d/'evolving/standard.spectrum1')
    spectra={'fixed':rt.SED.from_starburst99(d/'standard.spectrum1'),'agn_absolute':rt.SED.from_table(d/'pg1211_sed.dat',format='log_nu_log_nuLnu'),
       'agn_relative':rt.SED.from_shape(d/'pg1211_spectrum.dat',format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45),
       'age5':history.at_age(5.),'age10':history.at_age(10.)}
    edges=data.thresholds(layout); parity=point_parity(data,a.atomic_root);state=state_checks(data,layout,a.threads);frozen=verify_frozen_source()
    gates={'frozen_source':frozen['pass'],'all_bound_stage_coverage':len(data._partial)==465,'point_sigma_parity':parity['max_sigma_relative_error']<2e-13,'point_primary_parity':parity['max_primary_relative_error']<2e-13,
           'state_contractions':state['max_relative_error']<1e-12,'thread_parity':state['thread_parity'],'vacuum_zero':state['vacuum_zero'],'dark_zero':state['dark_zero']}
    hsig,hheat=data.evaluate(1,0,[13.59,13.6]);gates['hydrogen_threshold']=bool(hsig[0]==hheat[0]==hheat[1]==0 and abs(hsig[1]/6.34629636e-18-1)<1e-8)
    si_edge=data._total[14,3][1];si_s,_=data.evaluate(14,3,[np.nextafter(si_edge,0),si_edge]);gates['siiv_inner_edge']=bool(si_edge==146.6 and si_s[1]/si_s[0]>80)
    # One common source-independent grid for all spectra at each resolution.
    grids=[(n,rt.EnergyGrid.logarithmic(1,1e5,n,thresholds_eV=edges)) for n in (128,512,2048)]
    # Resolve SED breakpoints as well for the high-accuracy reference grouping.
    union=np.concatenate([s.energy_eV for s in spectra.values()]);fine=grids[-1][1].with_thresholds(union)
    rows=[]
    for name,sed in spectra.items():
        ref=quadrature_reference(data,layout,sed,24);ref2=quadrature_reference(data,layout,sed,48)
        quad_err=max(maxerr(x,y) for x,y in zip(ref,ref2));gates[name+'_reference_quadrature']=quad_err<1e-8
        results=[]
        for label,g in [*grids,('2048_plus_sed_nodes',fine)]:
            r,h=evaluate_groups(data,layout,sed,g)
            rm,hm=evaluate_groups(data,layout,sed,g,include_energy=True)
            results.append({'base_groups':label,'actual_groups':len(g.edges_eV)-1,'max_absorption_relative_error':maxerr(r,ref2[0]),'max_primary_relative_error_midpoint':maxerr(h,ref2[1]),'max_primary_relative_error_moment':maxerr(hm,ref2[1]),'absorption_moment_identical':bool(np.array_equal(r,rm))})
        final=results[-1];gates[name+'_resolved_groups']=max(final['max_absorption_relative_error'],final['max_primary_relative_error_moment'])<0.01 and all(x['absorption_moment_identical'] for x in results)
        rows.append({'name':name,'represented_band_eV':[1.,1e5],'total_sed_luminosity_erg_s':sed.bolometric_luminosity(),
          'represented_luminosity_erg_s':sed.ionizing_luminosity(1,1e5),'above_100keV_luminosity_erg_s':sed.ionizing_luminosity(1e5),
          'reference_quadrature_max_relative_error':quad_err,'groups':results,
          'selected_ions':[{'Z':z,'q':q,'absorption_s-1_at_1pc':float(ref2[0][layout.stage_index(z,q)]),'primary_erg_s-1_per_ion_at_1pc':float(ref2[1][layout.stage_index(z,q)])} for z,q in [(1,0),(2,0),(2,1),(8,2),(8,5),(14,3),(26,1),(26,16)]]})
        print(name,final,flush=True)
    inv=rt.inventory_chianti_rates(a.chianti_root) if a.chianti_root else None
    result={'schema':1,'version':ct.__version__,'scope':__doc__,'gates':{k:bool(v) for k,v in gates.items()},'frozen':frozen,'native':rt.native_rt_status(),'atomic_sha256':dict(data.source_sha256),'sed_sha256':{str(f.relative_to(d)):digest(f) for f in sorted(d.rglob('*')) if f.is_file()},
        'point_parity':parity,'state':state,'siiv_edge_eV':si_edge,'siiv_edge_ratio':float(si_s[1]/si_s[0]),'spectra':rows,'chianti_inventory':inv}
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n'); print(f'{sum(gates.values())}/{len(gates)} gates passed');return 0 if all(gates.values()) else 1
if __name__=='__main__': raise SystemExit(main())
