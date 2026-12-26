#!/usr/bin/env python3
"""Moving direct Voigt transfer qualification: independent slab quadrature and pinned CHIANTI smoke."""
import argparse,json,sys,unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'tests'))
from test_m12_10_5 import fixture,solve,reference,ATOMIC,LIB,L
from chianti_tools.rt.moving_absorption import select_ground_transition,ground_state_line,refined_grid,direct_voigt_spectrum,thermal_width
from chianti_tools.rt.amr_spectral import FixedIonicState,HC_EV_A,C_CM_S
from chianti_tools.rt.state import IonLayout,PlasmaState
from chianti_tools.rt.sed import SED
from chianti_tools.rt.energy import EnergyGrid

def dump(result,path):
    np.savez_compressed(path,**result)

def actual_smoke(root,atomic,lib,out):
    # Actual CHIANTI oscillator strengths/level weights/damping; prescribed ionic
    # populations isolate the transport and do not claim CIE/PIE abundances.
    result={}
    for name,Z,q,w,tol,N,T in [
        ('HI_Lya',1,0,1215.67,.1,1e16,1e4),
        ('FeXXVI_Lya',26,25,1.78,.02,1e18,1e8)]:
        t,gamma,prov=select_ground_transition(root,Z,q,w,tol)
        p,_,_,_,_=fixture(vel=(-4e6,7e6),mixed=True)
        m=p.mesh;layout=IonLayout((1,) if Z==1 else (1,Z))
        f=np.zeros((m.nleaf,layout.nstages));f[:,layout.stage_index(1,0 if Z==1 else 1)]=1
        ab=[1.] if Z==1 else [1.,3e-5]
        if Z!=1:f[:,layout.stage_index(Z,q)]=1
        s=FixedIonicState(m,PlasmaState(layout,np.full(m.nleaf,T),
                          np.full(m.nleaf,N/(L*ab[-1])),ab,f),m.ids)
        v=np.zeros((m.nleaf,3));v[:,0]=np.where(m.centers_cm[:,0]<L/2,-4e6,7e6)
        line=ground_state_line(s,t,gamma,prov,v,turbulent_b_cm_s=2e6)
        e0=HC_EV_A/t.wavelength_A
        base=EnergyGrid(np.linspace(e0*.98,e0*1.02,129))
        sed=SED.powerlaw(base.edges_eV[0]*.99,base.edges_eV[-1]*1.01,-1.)
        rr=[]
        for k in (16,32):
            grid=refined_grid(p,base,[line],samples_per_width=k)
            rr.append(direct_voigt_spectrum(p,s,atomic,sed,grid,[line],library=lib))
        r=rr[-1];err=abs(r['ew_eV']/rr[0]['ew_eV']-1)
        assert r['complete'] and r['ew_eV']>0 and err<.005
        assert max(np.max(abs(r[x+'_closure'])) for x in ('photon','energy'))<2e-12
        result[name]=dict(wavelength_A=t.wavelength_A,f_lu=t.f_lu,g_lower=t.g_lower,g_upper=t.g_upper,
             damping_s=gamma,provenance=t.provenance,damping_provenance=prov,
             population='prescribed ion columns; all ions in ground level',ew_A=r['ew_A'],ew_eV=r['ew_eV'],
             relative_grid_change=err,groups=len(r['energy_edges_eV'])-1)
        dump(r,out/(name+'.npz'))
    return result

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--atomic-root',type=Path,default=ATOMIC)
    a.add_argument('--chianti-root',type=Path)
    a.add_argument('--library',type=Path,default=LIB)
    a.add_argument('--out-dir',type=Path,required=True)
    a.add_argument('--formats',choices=('png','pdf'),nargs='+',default=['png'])
    a=a.parse_args()
    # Run focused tests under the requested library/atomic identities too.
    import test_m12_10_5 as test
    # Tests default to source package atomic data; manufactured fixture below
    # independently exercises explicitly supplied paths.
    suite=unittest.defaultTestLoader.loadTestsFromModule(test)
    test_result=unittest.TextTestRunner(verbosity=2).run(suite)
    if not test_result.wasSuccessful():raise SystemExit(1)
    a.out_dir.mkdir(parents=True,exist_ok=False)
    scenarios={'thin_static':fixture(1e9,gamma=0), 'saturated_static':fixture(1e20),
               'moving_AMR':fixture(1e17,(-4e6,7e6),mixed=True,turb=2e6),
               'moving_reversed':fixture(1e17,(-4e6,7e6),mixed=True,turb=2e6,sign=-1)}
    from chianti_tools.rt.amr_spectral import AbsorptionTransition
    scenarios['continuum_plus_line']=fixture(1e19,(-3e6,4e6),
         transition=AbsorptionTransition(200,.2,2,4,'manufactured EUV line',1,0,1,2))
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,3,figsize=(13,7),layout='constrained');axes=ax.ravel()
    results={}
    for i,(name,f) in enumerate(scenarios.items()):
        ref=reference(f);res=[solve(f,k,a.atomic_root,a.library) for k in (4,8,16,32)]
        errs=[abs(r['ew_eV']/ref-1) for r in res];r=res[-1]
        closure=max(float(np.max(abs(r[x+'_closure']))) for x in ('photon','energy'))
        change=abs(r['ew_eV']/res[-2]['ew_eV']-1)
        assert r['complete'] and errs[-1]<.002 and change<.005 and closure<2e-12
        results[name]=dict(groups=[len(z['energy_edges_eV'])-1 for z in res],samples=[4,8,16,32],
           relative_ew_errors=errs,relative_fine_pair_change=change,reference_ew_eV=ref,
           ew_eV=r['ew_eV'],ew_A=r['ew_A'],max_tau_bb=float(r['known_bb_tau'].max()),
           max_tau_bf=float(r['known_bf_tau'].max()),closure=closure,ray_segments=len(f[0].rows))
        dump(r,a.out_dir/(name+'.npz'))
        e=r['energy_edges_eV'];e0=HC_EV_A/f[2].line.transition.wavelength_A
        v=(np.sqrt(e[:-1]*e[1:])/e0-1)*C_CM_S/1e5
        axes[i].plot(v,r['continuum_relative_transmission'],label='relative to continuum')
        axes[i].plot(v,r['transmitted_energy']/r['incident_energy'],ls='--',label='total / incident')
        axes[i].set(xlim=(-400,400),ylim=(-.03,1.03),title=name.replace('_',' '),xlabel='Doppler velocity (km/s)',ylabel='Transmission')
        axes[i].legend(fontsize='small')
        axes[-1].loglog([4,8,16,32],np.maximum(errs,1e-16),'.-',label=name)
    axes[-1].set(xlabel='Samples per Doppler width',ylabel='Relative EW quadrature error',title='Frequency convergence')
    axes[-1].legend(fontsize='x-small')
    for fmt in a.formats:fig.savefig(a.out_dir/('profiles.'+fmt),dpi=160)
    plt.close(fig)
    smoke=actual_smoke(a.chianti_root,a.atomic_root,a.library,a.out_dir) if a.chianti_root else None
    report=dict(status='PASS',focused_tests=test_result.testsRun,scenarios=results,actual_chianti='PASS' if smoke else 'NOT_REQUESTED',
        actual_transitions=smoke,scope='fixed ions; explicit ground or supplied levels; direct beam only; first-order v and b <=0.01c; BF in lab frame; finite-window EW; no redistribution or angular total')
    (a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS M12.10.5: %d focused tests, five continuous-quadrature cases'%test_result.testsRun)
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
