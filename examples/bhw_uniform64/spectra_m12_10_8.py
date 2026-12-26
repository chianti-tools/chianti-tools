#!/usr/bin/env python3
"""Integrated direct continuum and selected moving absorption on shared M12.10.8 shield."""
import argparse,json,time
from pathlib import Path
import numpy as np
from chianti_tools.rt import LeafIndex,Ray
from chianti_tools.rt.amr_fused import NativeLeafIndex
from chianti_tools.rt.amr_spectral import FixedIonicState,HC_EV_A,C_CM_S
from chianti_tools.rt.state import PlasmaState,IonLayout
from chianti_tools.rt.bhw_adaptive_shielding import dyadic_mesh,angular_targets
from chianti_tools.rt.moving_absorption import select_ground_transition,ground_state_line,refined_grid,direct_voigt_spectrum
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from prepare_inputs import sha
ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/'frozen-references/v0.6.10-M12.10.4/m12_10_4-ten-element/REPORT.json'

def read(p):return json.loads(p.read_text())
def require(p,msg):
    if not p:raise ValueError(msg)

def main():
    start=time.monotonic()
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('inputs','bound-free-run','chianti-root','atomic-root','library','out-dir'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--rays',type=int,default=6,choices=range(1,49),metavar='1..48')
    p.add_argument('--turbulent-b-km-s',type=float,default=0.)
    p.add_argument('--formats',nargs='+',choices=('png','pdf'),default=['png']);a=p.parse_args()
    old=a.bound_free_run.resolve(strict=True);out=a.out_dir.resolve()
    require(not out.exists() and not any(out.is_relative_to(x.resolve()) or x.resolve().is_relative_to(out)
        for x in (a.inputs,old,a.chianti_root,a.atomic_root)),'independent fresh output')
    r=read(old/'REPORT.json');require(r['status']=='PASS_M12108_SHIELD' and r['identity']['seed_report_sha256']==sha(FROZEN) and r['identity']['library_sha256']==sha(a.library),'integrated ten-element report')
    for filename,k in [('final/state.npz','state_sha256'),('diagnostics.npz','diagnostics_sha256')]:
        require(sha(old/filename)==r[k],'accepted '+filename)
    identity=r['identity'];sedpath=ROOT/'examples/sed/pg1211_spectrum.dat'
    require(sha(sedpath)==identity['sed_sha256'],'accepted source SED')
    for file in ('prepared.json','illumination.json'):
        require(sha(a.inputs/file)==identity['input_manifest'][file],'accepted '+file)
    f=read(a.inputs/'prepared.json');g=read(a.inputs/'illumination.json')
    # Use exactly the original domain convention rather than reparse snapshots.
    from run import domain_from
    dom=domain_from(f,g)
    with np.load(old/'final/state.npz',allow_pickle=False) as z:
        ss,si,q,T,nh,fractions=[z[k] for k in ('side','ids','phase_moments','temperature_K','hydrogen_density_cm3','fractions')]
    with np.load(old/'diagnostics.npz',allow_pickle=False) as z:
        layout=IonLayout(tuple(z['atomic_numbers']));ab=z['abundance']
        for v,k in [(T,'temperature_K'),(nh,'hydrogen_density_cm3'),(fractions,'fractions')]:np.testing.assert_array_equal(v,z[k])
    require(len(si)>512,'independently refined shielding')
    mesh=dyadic_mesh(dom,ss,si);state=FixedIonicState(mesh,PlasmaState(layout,T,nh,ab,fractions),mesh.ids)
    m=q.sum(1);require(np.all(m[:,1]>0),'positive mass')
    vel=m[:,3:]/m[:,1,None]
    sed=SED.from_shape(sedpath,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)
    index=NativeLeafIndex(LeafIndex(mesh),library=a.library,threads=1);targets=angular_targets(dom.left,dom.right,dom.source,a.rays)
    paths=index.trace_many([Ray(dom.source,p-dom.source,np.linalg.norm(p-dom.source)) for p in targets])
    transitions=[('OVII_resonance',8,6,21.60,.03),('OVIII_Lya',8,7,18.97,.03),
                 ('FeXXVI_Lya',26,25,1.78,.02)]
    import matplotlib.pyplot as plt
    out.mkdir(parents=True);report={}
    # Full ionizing band, same angular quadrature as the shielding audit.
    with np.load(old/'diagnostics.npz',allow_pickle=False) as z:
        edges=z['energy_edges_eV'];tau=z['coupled_angular_tau']
    grouped=EnergyGrid(edges).bin(sed);trans=np.exp(-tau);absorbed=-np.expm1(-tau)
    require(np.max(abs(trans+absorbed-1))<2e-12,'continuum fractional closure')
    np.savez_compressed(out/'direct_continuum.npz',energy_edges_eV=edges,directions=(angular_targets(dom.left,dom.right,dom.source,len(tau))-dom.source)/np.linalg.norm(angular_targets(dom.left,dom.right,dom.source,len(tau))-dom.source,axis=1)[:,None],
        incident_energy_erg_s=grouped.luminosity_erg_s,incident_photon_s=grouped.photon_rate_s,transmitted_energy_erg_s=trans*grouped.luminosity_erg_s,transmitted_photon_s=trans*grouped.photon_rate_s,absorbed_energy_erg_s=absorbed*grouped.luminosity_erg_s,absorbed_photon_s=absorbed*grouped.photon_rate_s)
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained');mid=np.sqrt(edges[:-1]*edges[1:])
    ax.loglog(mid,grouped.luminosity_erg_s/np.diff(edges),label='Incident');ax.loglog(mid,trans.mean(0)*grouped.luminosity_erg_s/np.diff(edges),label='Equal-direction mean transmitted')
    ax.set(xlabel='Energy (eV)',ylabel='Direct isotropic-equivalent luminosity (erg/s/eV)');ax.legend()
    for fmt in a.formats:fig.savefig(out/('direct_continuum.'+fmt),dpi=150)
    plt.close(fig)

    for name,Z,q0,w,tol in transitions:
        tr,gamma,prov=select_ground_transition(a.chianti_root,Z,q0,w,tol)
        line=ground_state_line(state,tr,gamma,prov,vel,turbulent_b_cm_s=a.turbulent_b_km_s*1e5)
        e0=HC_EV_A/tr.wavelength_A;base=EnergyGrid(np.linspace(e0*.98,e0*1.02,129))
        fig,axs=plt.subplots(1,2,figsize=(11,4),layout='constrained');rows=[]
        for i,path in enumerate(paths):
            rr=[direct_voigt_spectrum(path,state,a.atomic_root,sed,
                 refined_grid(path,base,[line],samples_per_width=k),[line],library=a.library,transfer_backend='native',threads=1) for k in (16,32)]
            r=rr[-1];complete=r['complete']
            change=abs(r['ew_eV']-rr[-2]['ew_eV'])/max(r['ew_eV'],rr[-2]['ew_eV'],1e-12) if complete else None
            closure=max(float(np.max(abs(r[x+'_closure']))) for x in ('energy','photon')) if complete else None
            if complete:
                require(closure<2e-12,'direct energy and photon closure')
                e=r['energy_edges_eV'];v=(np.sqrt(e[1:]*e[:-1])/e0-1)*C_CM_S/1e5
                axs[0].plot(v,r['continuum_relative_transmission'],label=str(i))
                axs[1].plot(v,r['transmitted_energy']/r['incident_energy'],label=str(i))
            np.savez_compressed(out/f'{name}_ray{i:02d}.npz',**r,direction=path.ray.direction)
            rows.append(dict(ray=i,complete=complete,direction=path.ray.direction.tolist(),
                 missing_line_length_cm=r['missing_line_length_cm'],ew_A=r['ew_A'] if complete else None,
                 ew_eV=r['ew_eV'] if complete else None,fine_pair_change=change,closure=closure,
                 groups=len(r['energy_edges_eV'])-1,converged=bool(complete and change<=.005)))
        for ax,title in zip(axs,['Relative to transmitted continuum','Combined / incident']):
            ax.set(xlabel='Doppler velocity (km/s)',ylabel='Transmission',title=title)
            if any(x['complete'] for x in rows):ax.legend(title='Ray')
        fig.suptitle(name+' — adaptive shield, ground-level approximation')
        for fmt in a.formats:fig.savefig(out/(name+'.'+fmt),dpi=160)
        plt.close(fig)
        report[name]=dict(wavelength_A=tr.wavelength_A,f_lu=tr.f_lu,damping_s=gamma,provenance=tr.provenance,damping_provenance=prov,rays=rows)
    allrows=[x for y in report.values() for x in y['rays']]
    final=dict(status='PASS_M12108_SPECTRA' if all(x['converged'] for x in allrows) else 'PARTIAL_M12108_SPECTRA',
        source_report_sha256=sha(old/'REPORT.json'),source_state_sha256=sha(old/'final/state.npz'),
        line_results=report,complete=sum(x['complete'] for x in allrows),converged=sum(x['converged'] for x in allrows),total=len(allrows),
        wall_seconds=time.monotonic()-start,turbulent_b_km_s=a.turbulent_b_km_s,scope='adaptive ten-element fixed shield mean velocities; direct transmitted central continuum, selected ground-level absorption, finite ±2% windows; no diffuse gas continuum, scattering, or line emission in pencil beams')
    (out/'REPORT.json').write_text(json.dumps(final,indent=2,allow_nan=False)+'\n')
    print(final['status'],final['complete'],final['converged'],final['total'])
if __name__=='__main__':main()
