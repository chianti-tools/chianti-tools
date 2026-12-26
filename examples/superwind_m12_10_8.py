#!/usr/bin/env python3
"""Integrated superwind native-shell prefixes, exact pair gate and RT1D parity."""
import argparse,json,time,hashlib
from pathlib import Path
import numpy as np
from chianti_tools.rt.application_integration import classify_superwind,radial_parity
from chianti_tools.rt.amr_applications import LAYOUT,MODES,rate_table,prepare,radial_solve,spherical_line,rate_temperature_regime
from chianti_tools.rt.superwind_state import read_superwind_state
from chianti_tools.rt.superwind_audit import read_input,PC
from chianti_tools.rt.superwind_rt import archived_sed,shell_grid
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.radial_native import transport_moments_native
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from m12_9_6_applications import sha

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('prim','uov','input','abundance','sed','atomic-root','chianti-root','library','out-dir'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--pair',choices=('workstation','archive'),required=True)
    p.add_argument('--groups',type=int,choices=(64,128,256,512,1024),default=512)
    p.add_argument('--formats',nargs='+',choices=('png','pdf'),default=['png']);a=p.parse_args()
    start=time.monotonic();out=a.out_dir.resolve()
    files={k:getattr(a,k).resolve(strict=True) for k in ('prim','uov','input','abundance','sed')}
    if any(out.is_relative_to(x.resolve()) or x.resolve().is_relative_to(out) for x in (*files.values(),a.atomic_root,a.chianti_root,a.library)):raise ValueError('independent output required')
    prov={k:sha(v) for k,v in files.items()};pair=classify_superwind(prov,a.pair)
    sw=read_superwind_state(a.prim,a.uov,a.input,a.abundance);s=sw.plasma_state
    if dict(sw.provenance)!={k:v for k,v in prov.items() if k!='sed'}:raise ValueError('reader provenance mismatch')
    if len(sw.radius_pc)<128 or np.any(abs(sw.velocity_km_s[:128,1:])>1e-8):raise ValueError('need 128 actual radial shells')
    sed=archived_sed(read_input(a.input),a.sed);prep,src=prepare(a.atomic_root,sed,a.groups,(13.6,13600),a.library)
    ix=[s.layout.stage_index(z,q) for z in LAYOUT.atomic_numbers for q in range(z+1)]
    ab=np.array([s.abundance_per_H[s.layout.atomic_numbers.index(z)] for z in LAYOUT.atomic_numbers])
    out.mkdir(parents=True,exist_ok=False)
    # One causal solve on the full prefix; verify shorter independent solves.
    results={};arrays={}
    import matplotlib.pyplot as plt
    for n in (32,64,128):
        sl=slice(n);grid=shell_grid(sw.inner_pc[sl],sw.outer_pc[sl]);radius=sw.radius_pc[sl]*PC
        T=s.temperature_K[sl];nh=s.hydrogen_density_cm3[sl];v=sw.velocity_km_s[sl,0]
        archive=PlasmaState(LAYOUT,T,nh,ab,s.fractions[sl][:,ix])
        rates=rate_table(a.atomic_root,T,extended=True)
        states,arr,report=radial_solve(grid,radius,T,nh,ab,rates,prep,src,a.library,archive)
        parity={}
        for i,label in enumerate((*MODES,'archived_HHeO')):
            k=prep.energy.opacity.opacity(states[i],backend='numpy')
            native=transport_moments_native(grid,k,src.photon_rate_s,src.luminosity_erg_s,library=a.library)
            parity[label]=radial_parity(grid,k,src,native)
            np.testing.assert_array_equal(native.energy.face,arr['energy_faces_erg_s'][i])
        # All archived ions: fixed-state direct attenuation, independent reference;
        # not ten-element coupled radial PIE or a historical simulation reproduction.
        full=PlasmaState(s.layout,T,nh,s.abundance_per_H,s.fractions[sl])
        op=PreparedIonicOpacity(a.atomic_root,s.layout,src.grid,model='subshell',align_thresholds=True,library=a.library)
        fullsrc=op.grid.bin(sed);k=op.opacity(full,backend='numpy')
        native=transport_moments_native(grid,k,fullsrc.photon_rate_s,fullsrc.luminosity_erg_s,library=a.library)
        parity['archived_all_elements']=radial_parity(grid,k,fullsrc,native)
        line,lr=spherical_line(grid,states[2],arr['electron_density_cm3'][2],v,a.atomic_root,a.library,a.chianti_root)
        if report['max_residual']>1e-7 or report['energy_closure']>1e-10 or lr['max_shell_volume_error']>2e-3:raise ValueError('radial application gate')
        d=out/f'shells{n}';d.mkdir()
        arr.update(radius_cm=radius,faces_cm=grid.faces_cm,volume_cm3=grid.volumes_cm3,temperature_K=T,hydrogen_density_cm3=nh,velocity_kms=v,
            energy_edges_eV=src.grid.edges_eV,source_energy_erg_s=src.luminosity_erg_s,source_photon_s=src.photon_rate_s,
            atomic_numbers=LAYOUT.atomic_numbers,abundance_per_H=ab,electron_rate_regime=rate_temperature_regime(T,True),
            archived_full_atomic_numbers=s.layout.atomic_numbers,archived_full_fractions=full.fractions,
            archived_full_energy_edges_eV=fullsrc.grid.edges_eV,archived_full_energy_faces_erg_s=native.energy.face,archived_full_photon_faces_s=native.photon.face)
        arr.update({'archived_diagnostic_'+k:sw.diagnostics[k][sl] for k in ('rt_heat_scale','rt_luminosity_scale','tau_1ryd','rt_ionizing_flux') if k in sw.diagnostics})
        np.savez_compressed(d/'plasma_rt.npz',**arr);np.savez_compressed(d/'line.npz',**line)
        fig,axes=plt.subplots(2,2,figsize=(11,8),layout='constrained')
        for stage in (LAYOUT.stage_index(1,1),LAYOUT.stage_index(2,2),LAYOUT.stage_index(8,2),LAYOUT.stage_index(8,6)):
            z,q0=next((z,j) for z in LAYOUT.atomic_numbers for j in range(z+1) if LAYOUT.stage_index(z,j)==stage)
            axes[0,0].plot(radius/PC,states[2].fractions[:,stage],label=f'Z={z}, q={q0}')
            axes[0,0].plot(radius/PC,archive.fractions[:,stage],ls='--',color=axes[0,0].lines[-1].get_color())
        axes[0,0].set(xlabel='Radius (pc)',ylabel='Ion fraction',title='Coupled PIE (solid), archived (dashed)');axes[0,0].legend()
        axes[0,1].plot(radius/PC,np.where(line['supported'],line['power'],np.nan));axes[0,1].set(xlabel='Radius (pc)',ylabel='O III emissivity (erg/cm³/s)',yscale='log')
        axes[1,0].plot(grid.faces_cm/PC,arr['energy_faces_erg_s'][2].sum(1)/src.luminosity_erg_s.sum());axes[1,0].set(xlabel='Radius (pc)',ylabel='Direct energy transmission')
        e=src.grid.edges_eV;mid=np.sqrt(e[:-1]*e[1:]);axes[1,1].loglog(mid,src.luminosity_erg_s/np.diff(e),label='Incident');axes[1,1].loglog(mid,arr['energy_faces_erg_s'][2,-1]/np.diff(e),label='Escaped');axes[1,1].set(xlabel='Energy (eV)',ylabel='Luminosity (erg/s/eV)');axes[1,1].legend()
        for fmt in a.formats:fig.savefig(d/('radial_profiles.'+fmt),dpi=150)
        plt.close(fig)
        results[str(n)]=dict(**report,line=lr,rt1d_parity=parity,actual_groups=len(src.photon_rate_s),archived_full_groups=len(fullsrc.photon_rate_s),radius_range_pc=[float(sw.inner_pc[0]),float(sw.outer_pc[n-1])])
        arrays[n]=arr
        print(f'PASS M12.10.8 superwind {n} shells',flush=True)
    # The prefixes share actual native cells, not a fixed-domain resolution study.
    comparisons={}
    for n in (32,64):
        a0=arrays[n];b=arrays[128]
        f=float(np.max(abs(a0['fractions']-b['fractions'][:,:n])))
        scale=np.where(src.luminosity_erg_s>0,src.luminosity_erg_s,1.)
        l=float(np.max(abs(a0['energy_faces_erg_s']-b['energy_faces_erg_s'][:,:n+1])/scale))
        if f>1e-6 or l>1e-6:raise ValueError('causal prefix consistency gate')
        comparisons[str(n)]=dict(max_fraction_absolute=f,max_energy_incident_normalized=l)
    report=dict(status='PASS_M12108_SUPERWIND',pair=pair,provenance=prov,matched_selected_bytes=True,
        same_as_previous_workstation_pair=pair=='workstation',same_as_uploaded_benchmark_pair=pair=='archive',
        time_Myr=sw.time_Myr,cycles=sw.cycles,archived_shells=len(sw.radius_pc),ionization_mode=sw.ionization_mode,
        prefixes=results,prefix_consistency=comparisons,library_sha256=sha(a.library),wall_seconds=time.monotonic()-start,
        scope='native radial prefixes with different outer radii; HHeO fixed T branch-only coupled PIE; full archived fixed-ion BF; isolated O III emission; direct RT1D parity on matched state/opacity, not historical NEI replay or same-domain spatial convergence; no diffuse feedback')
    (out/'REPORT.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('PASS M12.10.8 superwind integrated',flush=True)
if __name__=='__main__':main()
