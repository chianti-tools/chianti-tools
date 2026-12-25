#!/usr/bin/env python3
"""Bounded fixed-temperature H/He/O BHW or spherical superwind RT pilot."""
import argparse
import json
import hashlib
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from chianti_tools.rt.amr_applications import (LAYOUT, MODES, coarsen_chunks,rate_table,prepare,bhw_solve,radial_solve,bhw_line,spherical_line)
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.sed import SED
from chianti_tools.rt.superwind_audit import PC
ROOT=Path(__file__).resolve().parents[1]

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024**2),b''):h.update(b)
    return h.hexdigest()

def fixture_bhw(n):
    m=LeafMesh.uniform([-1e19]*3,[1e19]*3,[2*n]*3)
    k=np.arange(m.nleaf);mass_per_H=2.3e-24
    c=SimpleNamespace(position_cm=m.centers_cm.T,width_cm=m.widths_cm.T,
        velocity_cm_s=m.centers_cm.T/1e19*1e7,cell_volume=m.volume_cm3,
        mass_density=mass_per_H*(1+.1*(k%5)),temperature=1e4+1000*(k%7),pressure=np.full(m.nleaf,1e-12))
    return coarsen_chunks([c],m.domain_left_cm,m.domain_right_cm,np.zeros(3),n,mass_per_H)

def plot(out,kind,a,line,formats):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    if kind=='bhw':
        fig,ax=plt.subplots(1,3,figsize=(13,4),layout='constrained')
        n=int(round(len(a['temperature_K'])**(1/3)))
        h=a['fractions'][:,:,1].reshape(-1,n,n,n)
        for i in range(3):
            im=ax[i].imshow(h[i,n//2].T,origin='lower',vmin=0,vmax=1);ax[i].set_title(MODES[i])
        fig.colorbar(im,ax=ax,label='H II fraction')
    else:
        fig,ax=plt.subplots(1,2,figsize=(11,4),layout='constrained')
        for i,label in enumerate(MODES+('archived',)):
            if i<len(a['fractions']):ax[0].plot(a['radius_cm']/PC,a['fractions'][i,:,1],label=label)
        ax[0].set(xlabel='Radius (pc)',ylabel='H II fraction');ax[0].legend()
        ax[1].plot(a['radius_cm']/PC,a['force_absorption_dyn_cm3']);ax[1].set(xlabel='Radius (pc)',ylabel='Direct absorption force (dyn cm$^{-3}$)',yscale='symlog',ylim=(0,None))
    for f in formats:fig.savefig(out/('ionization.'+f),dpi=150)
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(11,4),layout='constrained')
    v=line['velocity_edges_kms'];ax[0].stairs(line['profile']/np.diff(v),v);ax[0].set(xlabel='Recession velocity (km/s)',ylabel='Directional line power per km/s')
    if kind=='bhw':
        im=ax[1].pcolormesh(v,line['h_edges_cm']/PC,line['pv_horizontal'],shading='auto');ax[1].set(xlabel='Recession velocity (km/s)',ylabel='Sky position (pc)')
    else:
        im=ax[1].pcolormesh(v,line['impact_edges_cm']/PC,line['emergent'][:,::-1]/np.diff(v),shading='auto');ax[1].set(xlabel='Recession velocity (km/s)',ylabel='Impact parameter (pc)')
    fig.colorbar(im,ax=ax[1]); 
    for f in formats:fig.savefig(out/('line_profile_pv.'+f),dpi=150)
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(11,4),layout='constrained')
    e=a['energy_edges_eV'];mid=np.sqrt(e[:-1]*e[1:])
    src=a['source_energy_erg_s']
    if kind=='bhw':
        f=np.linalg.norm(a['force_absorption_dyn_cm3'],axis=1).reshape(n,n,n)
        im=ax[0].imshow(f[n//2].T,origin='lower');fig.colorbar(im,ax=ax[0],label='dyn cm$^{-3}$')
        ax[0].set_title('Direct absorption force')
        transmitted=a['escaped_energy_erg_s'].sum(axis=0) if a['escaped_energy_erg_s'].ndim>1 else a['escaped_energy_erg_s']
    else:
        ax[0].plot(a['radius_cm']/PC,a['force_absorption_dyn_cm3'],label='Absorption')
        ax[0].plot(a['radius_cm']/PC,a['force_thomson_supported_band_dyn_cm3'],label='Thomson partial band')
        ax[0].legend();ax[0].set(xlabel='Radius (pc)',ylabel='Force (dyn cm$^{-3}$)')
        transmitted=a['energy_faces_erg_s'][2,-1]
    ax[1].loglog(mid,src/np.diff(e),label='Incident');ax[1].loglog(mid,transmitted/np.diff(e),label='Direct escaped')
    ax[1].set(xlabel='Energy (eV)',ylabel='Luminosity (erg/s/eV)');ax[1].legend()
    for f in formats:fig.savefig(out/('continuum_force.'+f),dpi=150)
    plt.close(fig)
    if kind=='bhw':
        fig,ax=plt.subplots(1,3,figsize=(12,4),layout='constrained')
        for k,label,a0 in zip(('moment0','moment1','moment2'),('Integrated power','Centroid (km/s)','Dispersion (km/s)'),ax):
            im=a0.imshow(line[k],origin='lower');a0.set_title(label);fig.colorbar(im,ax=a0)
        for f in formats:fig.savefig(out/('line_moments.'+f),dpi=150)
        plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--application',choices=['bhw','superwind'],required=True);p.add_argument('--fixture',action='store_true')
    p.add_argument('--snapshot',type=Path);p.add_argument('--prim',type=Path);p.add_argument('--uov',type=Path)
    p.add_argument('--input',type=Path);p.add_argument('--abundance',type=Path);p.add_argument('--sed',type=Path)
    p.add_argument('--ionizing-luminosity',type=float,default=1.567e45)
    p.add_argument('--atomic-root',type=Path,default=ROOT/'atomic');p.add_argument('--chianti-root',type=Path)
    p.add_argument('--library',required=True,type=Path);p.add_argument('--electron-table',type=Path)
    p.add_argument('--allow-legacy-outside',action='store_true');p.add_argument('--extended-rates',action='store_true',help='explicit approximate D5e6e/f extension; preserve hydro T');p.add_argument('--n',type=int,default=8)
    p.add_argument('--shells',type=int,default=32,help='contiguous inner prefix; 0 all shells')
    p.add_argument('--groups',type=int,default=64);p.add_argument('--band-eV',type=float,nargs=2,default=(13.6,13600))
    p.add_argument('--mpi',action='store_true');p.add_argument('--out-dir',type=Path,required=True)
    p.add_argument('--formats',nargs='+',choices=['png','pdf'],default=['png'])
    a=p.parse_args()
    if a.mpi:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD
    else:comm=None
    rank=0 if comm is None else comm.rank
    if a.application=='superwind' and a.mpi:p.error('spherical pilot uses serial causal transport')
    if not a.fixture and not a.chianti_root:p.error('actual application requires --chianti-root')
    if not a.fixture and a.application=='bhw' and a.snapshot is None:p.error('--snapshot required')
    if not a.fixture and a.application=='superwind' and any(x is None for x in (a.prim,a.uov,a.input,a.abundance,a.sed)):p.error('superwind requires --prim --uov --input --abundance --sed')
    if a.shells<0:p.error('--shells must be nonnegative')
    if a.out_dir.exists():p.error('fresh output directory required')
    if a.groups<8 or a.groups>1024:p.error('groups must be 8..1024')
    meta={}; ab=np.array([1.,.082,.00049]);origin=np.zeros(3);archived=None
    try:
        if a.application=='bhw':
            if a.fixture:mesh,hydro=fixture_bhw(a.n)
            elif rank==0:
                from chianti_tools.synth.readers.blackholeweather import blackholeweather_metadata,iter_blackholeweather
                from chianti_tools.synth.model import Composition
                md=blackholeweather_metadata(a.snapshot);left=np.array(md['left_edge_cm'])
                right=left+np.array(md['shape_xyz'])*md['pixel_size_cm'];origin=np.array(md['radial_origin_cm'])
                comp=Composition({int(k):v for k,v in json.loads((ROOT/'examples/bhw_uniform64/reference_inputs.json').read_text())['physical_input_metadata']['composition_abundance_per_H'].items()})
                ab=np.array([comp.abundances[z] for z in LAYOUT.atomic_numbers])
                mesh,hydro=coarsen_chunks(iter_blackholeweather(a.snapshot,chunk_size=65536),left,right,origin,a.n,comp.mass_per_hydrogen)
                meta=dict(snapshot_sha256=sha(a.snapshot),native_cells=int(hydro['native_count'].sum()),composition=dict(comp.abundances))
            else:mesh=hydro=None
            if comm is not None and not a.fixture:
                # broadcast after collective error handling below
                pass
            sedpath=a.sed or ROOT/'examples/sed/pg1211_spectrum.dat'
            sed=SED.powerlaw(13.6,13600,-1.4,luminosity_erg_s=1e38) if a.fixture else SED.from_shape(sedpath,format='nu_nuFnu',ionizing_luminosity_erg_s=a.ionizing_luminosity)
            if not a.fixture:meta['sed_sha256']=sha(sedpath)
        else:
            if a.fixture:
                n=a.shells or 16;grid=SphericalShellGrid(np.linspace(1e18,1e19,n+1));radius=(grid.faces_cm[:-1]+grid.faces_cm[1:])/2
                hydro=dict(temperature_K=np.linspace(1e4,2e4,n),hydrogen_density_cm3=np.linspace(3,1,n),velocity_kms=np.linspace(100,400,n))
                sed=SED.powerlaw(13.6,13600,-1.4,luminosity_erg_s=1e36)
            else:
                from chianti_tools.rt.superwind_state import read_superwind_state
                from chianti_tools.rt.superwind_audit import read_input
                from chianti_tools.rt.superwind_rt import archived_sed,shell_grid
                sw=read_superwind_state(a.prim,a.uov,a.input,a.abundance);s=sw.plasma_state
                n=len(sw.radius_pc) if a.shells==0 else min(a.shells,len(sw.radius_pc))
                if n<1:raise ValueError('positive shell prefix required')
                if np.any(abs(sw.velocity_km_s[:n,1:])>1e-8):raise ValueError('nonradial superwind velocity')
                grid=shell_grid(sw.inner_pc[:n],sw.outer_pc[:n]);radius=sw.radius_pc[:n]*PC
                ab=np.array([s.abundance_per_H[s.layout.atomic_numbers.index(z)] for z in LAYOUT.atomic_numbers])
                f=s.fractions[:n,[s.layout.stage_index(z,q) for z in LAYOUT.atomic_numbers for q in range(z+1)]]
                hydro=dict(temperature_K=s.temperature_K[:n],hydrogen_density_cm3=s.hydrogen_density_cm3[:n],velocity_kms=sw.velocity_km_s[:n,0])
                archived=PlasmaState(LAYOUT,hydro['temperature_K'],hydro['hydrogen_density_cm3'],ab,f)
                sed=archived_sed(read_input(a.input),a.sed);meta=dict(provenance=dict(sw.provenance),sed_sha256=sha(a.sed),archived_shells=len(sw.radius_pc),selected_shells=n)
        error=None
    except Exception as exc:error=f'{type(exc).__name__}: {exc}'
    errors=[error] if comm is None else comm.allgather(error)
    if any(errors):raise RuntimeError(str(errors))
    if a.application=='bhw' and comm is not None and not a.fixture:
        mesh,hydro,origin,ab,meta=comm.bcast((mesh,hydro,origin,ab,meta) if rank==0 else None,root=0)
    T=hydro['temperature_K'];nh=hydro['hydrogen_density_cm3'];vel=hydro['velocity_kms']
    if rank==0:
        print(f'{a.application}: {len(T)} cells/shells, T={T.min():.8g}..{T.max():.8g} K; outside legacy pilot={np.count_nonzero((T<1e4)|(T>1e8))}',flush=True)
    try:
        rates=rate_table(a.atomic_root,T,a.electron_table,a.allow_legacy_outside,extended=a.extended_rates)
        prep,src=prepare(a.atomic_root,sed,a.groups,a.band_eV,a.library);error=None
    except Exception as exc:error=f'{type(exc).__name__}: {exc}'
    errors=[error] if comm is None else comm.allgather(error)
    if any(errors):raise RuntimeError(str(errors))
    print(f'{a.application}: {len(T)} cells/shells, T={T.min():.5g}..{T.max():.5g} K',flush=True)
    if a.application=='bhw':states,arr,report=bhw_solve(mesh,T,nh,ab,rates,prep,src,origin,a.library,comm)
    else:states,arr,report=radial_solve(grid,radius,T,nh,ab,rates,prep,src,a.library,archived)
    if rank==0:
        if a.application=='bhw':
            line,lr=bhw_line(mesh,states[2],arr['electron_density_cm3'][2],vel,a.atomic_root,a.library,a.chianti_root)
            arr.update(ids=mesh.ids,center_cm=mesh.centers_cm,volume_cm3=mesh.volume_cm3)
        else:
            line,lr=spherical_line(grid,states[2],arr['electron_density_cm3'][2],vel,a.atomic_root,a.library,a.chianti_root)
            arr.update(radius_cm=radius,faces_cm=grid.faces_cm,volume_cm3=grid.volumes_cm3)
        from chianti_tools.rt.amr_applications import rate_temperature_regime
        regimes=rate_temperature_regime(T,a.extended_rates)
        arr['electron_rate_regime']=regimes
        report['electron_rate_regime_counts']={str(i):int(np.count_nonzero(regimes==i)) for i in range(5)}
        report['electron_rate_regime_labels']=['legacy pilot or externally selected policy','cold legacy approximation','hot legacy DI/RR/HDR bridge','D5e6e analytical approximation','D5e6e endpoint rate approximation']
        report['extended_rates']=a.extended_rates
        arr.update(hydro,atomic_numbers=np.array(LAYOUT.atomic_numbers),abundance_per_H=ab,energy_edges_eV=src.grid.edges_eV,
                   source_energy_erg_s=src.luminosity_erg_s,source_photon_s=src.photon_rate_s)
        if report['max_residual']>1e-7 or report.get('energy_closure',report.get('angular_energy_closure',0.))>1e-10:
            raise RuntimeError('application conservation or stationarity gate')
        if lr.get('max_shell_volume_error',0.)>2e-3:raise RuntimeError('spherical projection volume quadrature gate')
        report.update(meta,application=a.application,status='PASS',fixture=a.fixture,line=lr,temperature_range_K=[float(T.min()),float(T.max())],
            mode_names=list(MODES)+(['archived'] if archived is not None else []),allow_legacy_outside=a.allow_legacy_outside,
            scope='H/He/O fixed T branch-only; direct continuum absorption; partial Thomson diagnostic; no diffuse scattering feedback',
            prior_campaigns_repeated=False,atomic_root=str(a.atomic_root),electron_table_sha256=sha(a.electron_table) if a.electron_table else None)
        a.out_dir.mkdir(parents=True,exist_ok=False)
        np.savez_compressed(a.out_dir/'plasma_rt.npz',**arr);np.savez_compressed(a.out_dir/'line.npz',**line)
        plot(a.out_dir,a.application,arr,line,a.formats)
        report['source_sha256']={f:sha(ROOT/f) for f in ('src/chianti_tools/rt/amr_applications.py','examples/m12_9_6_applications.py')}
        report['artifact_sha256']={f.name:sha(f) for f in sorted(a.out_dir.iterdir()) if f.is_file()}
        (a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
        print('PASS M12.9.6 application:',a.application,flush=True)
if __name__=='__main__':main()
