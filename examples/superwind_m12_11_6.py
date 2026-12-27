#!/usr/bin/env python3
"""One bounded native superwind domain and a split-shell transport comparison."""
import argparse,json,time
from pathlib import Path
import numpy as np
from chianti_tools.rt.application_integration import classify_superwind,radial_parity,WORKSTATION_PAIR,ARCHIVE_PAIR
from chianti_tools.rt.production_integration import refine_radial_faces,restrict_shells,shell_volume
from chianti_tools.rt.amr_applications import LAYOUT,rate_table,prepare,radial_solve,spherical_line
from chianti_tools.rt.superwind_state import read_superwind_state
from chianti_tools.rt.superwind_audit import read_input,PC
from chianti_tools.rt.superwind_rt import archived_sed,shell_grid
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.radial_native import transport_moments_native
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.amr_ownership import sha256_file as sha

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('prim','uov','input','abundance','sed','atomic-root','chianti-root','library','out-dir'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--pair',choices=('workstation','archive'),required=True);a=p.parse_args()
    start=time.monotonic();out=a.out_dir.resolve()
    files={k:getattr(a,k).resolve(strict=True) for k in ('prim','uov','input','abundance','sed')}
    if any(out.is_relative_to(x.resolve()) or x.resolve().is_relative_to(out) for x in (*files.values(),a.atomic_root,a.chianti_root,a.library)):raise ValueError('independent output')
    prov={k:sha(v) for k,v in files.items()};pair=classify_superwind(prov,a.pair)
    sw=read_superwind_state(a.prim,a.uov,a.input,a.abundance);s=sw.plasma_state
    if dict(sw.provenance)!={k:v for k,v in prov.items() if k!='sed'}:raise ValueError('reader provenance')
    if len(sw.radius_pc)<128 or np.any(abs(sw.velocity_km_s[:128,1:])>1e-8):raise ValueError('128 actual radial shells required')
    sed=archived_sed(read_input(a.input),a.sed);prep,src=prepare(a.atomic_root,sed,512,(13.6,13600),a.library)
    coarse=shell_grid(sw.inner_pc[:128],sw.outer_pc[:128]);fine,owner=refine_radial_faces(coarse.faces_cm)
    from chianti_tools.rt.radial_transport import SphericalShellGrid
    fg=SphericalShellGrid(fine)
    ix=[s.layout.stage_index(z,q) for z in LAYOUT.atomic_numbers for q in range(z+1)]
    ab=np.array([s.abundance_per_H[s.layout.atomic_numbers.index(z)] for z in LAYOUT.atomic_numbers])
    rows=np.arange(128);T=s.temperature_K[:128];nh=s.hydrogen_density_cm3[:128]
    out.mkdir(parents=True,exist_ok=False);report={};states={};arrs={};lines={}
    for label,grid,radius,m in [('native128',coarse,sw.radius_pc[:128]*PC,rows),('split256',fg,(fine[:-1]+fine[1:])*.5,owner)]:
        temp,den=T[m],nh[m];vel=sw.velocity_km_s[m,0];arch=PlasmaState(LAYOUT,temp,den,ab,s.fractions[m][:,ix])
        rates=rate_table(a.atomic_root,temp,extended=True)
        st,arr,r=radial_solve(grid,radius,temp,den,ab,rates,prep,src,a.library,arch)
        parity={}
        for j,name in enumerate(('cie','thin','coupled','archived_HHeO')):
            k=prep.energy.opacity.opacity(st[j],backend='numpy');native=transport_moments_native(grid,k,src.photon_rate_s,src.luminosity_erg_s,library=a.library)
            parity[name]=radial_parity(grid,k,src,native);np.testing.assert_array_equal(arr['energy_faces_erg_s'][j],native.energy.face)
        full=PlasmaState(s.layout,temp,den,s.abundance_per_H,s.fractions[m])
        op=PreparedIonicOpacity(a.atomic_root,s.layout,src.grid,model='subshell',align_thresholds=True,library=a.library);fs=op.grid.bin(sed)
        k=op.opacity(full,backend='numpy');native=transport_moments_native(grid,k,fs.photon_rate_s,fs.luminosity_erg_s,library=a.library)
        parity['archived_all_elements']=radial_parity(grid,k,fs,native)
        line,lr=spherical_line(grid,st[2],arr['electron_density_cm3'][2],vel,a.atomic_root,a.library,a.chianti_root)
        if r['max_residual']>1e-7 or r['energy_closure']>1e-10 or lr['max_shell_volume_error']>2e-3:raise ValueError('radial scientific gate')
        arr.update(faces_cm=grid.faces_cm,radius_cm=radius,volume_cm3=grid.volumes_cm3,temperature_K=temp,hydrogen_density_cm3=den,velocity_kms=vel,energy_edges_eV=src.grid.edges_eV,source_energy_erg_s=src.luminosity_erg_s,source_photon_s=src.photon_rate_s,archived_full_energy_edges_eV=fs.grid.edges_eV,archived_full_energy_faces_erg_s=native.energy.face,archived_full_photon_faces_s=native.photon.face)
        np.savez_compressed(out/(label+'.npz'),**arr);np.savez_compressed(out/(label+'-line.npz'),**line)
        report[label]=dict(**r,rt1d_parity=parity,line=lr,rows=len(m));states[label]=st;arrs[label]=arr;lines[label]=line
    a0=arrs['native128'];b=arrs['split256'];np.testing.assert_array_equal(a0['faces_cm'],b['faces_cm'][::2])
    np.testing.assert_allclose(restrict_shells(a0['faces_cm'],b['faces_cm'],b['hydrogen_density_cm3']),a0['hydrogen_density_cm3'],rtol=2e-12)
    # Fixed archived ionic columns should be invariant to splitting the same shell.
    fixed={}
    for k,inc in [('energy_faces_erg_s','source_energy_erg_s'),('photon_faces_s','source_photon_s')]:
        ref=a0[k][3];got=b[k][3,::2];scale=np.where(a0[inc]>0,a0[inc],1.)
        fixed[k]=float(np.max(abs(got-ref)/scale))
        if fixed[k]>2e-12:raise ValueError('fixed state split transport parity')
    for k in ('archived_full_energy_faces_erg_s','archived_full_photon_faces_s'):
        ref=a0[k];got=b[k][::2];scale=np.where(ref[0]>0,ref[0],1.)
        fixed[k]=float(np.max(abs(got-ref)/scale))
        if fixed[k]>2e-12:raise ValueError('fixed all-element split transport parity')
    restricted=restrict_shells(a0['faces_cm'],b['faces_cm'],b['fractions'][2])
    frac=float(np.max(abs(restricted-a0['fractions'][2])))
    esc=float(np.max(abs(b['energy_faces_erg_s'][2,-1]-a0['energy_faces_erg_s'][2,-1])/np.where(src.luminosity_erg_s>0,src.luminosity_erg_s,1.)))
    power={k:float(np.sum(np.where(lines[k]['supported'],lines[k]['power'],0)*arrs[k]['volume_cm3'])) for k in lines}
    result=dict(status='PASS_M12116_SUPERWIND',pair=pair,provenance=prov,known_distinct_pair_identities={'workstation':WORKSTATION_PAIR,'archive':ARCHIVE_PAIR},
       radius_range_pc=[float(coarse.faces_cm[0]/PC),float(coarse.faces_cm[-1]/PC)],library_sha256=sha(a.library),same_domain=True,
       runs=report,fixed_split_incident_normalized=fixed,coupled_fraction_absolute=frac,coupled_escaped_energy_incident_normalized=esc,
       coupled_oiii_intrinsic_erg_s=power,wall_seconds=time.monotonic()-start,
       files={p.name:sha(p) for p in out.glob('*.npz')},
       scope='128 native shells and 256 constant-hydro child shells of identical radial domain; fixed-state split parity and independent RT1D; HHeO branch-only fixed T coupled comparison descriptive, not hydro or convergence qualification; full archived ions fixed-state only')
    (out/'REPORT.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result['status'])
if __name__=='__main__':main()
