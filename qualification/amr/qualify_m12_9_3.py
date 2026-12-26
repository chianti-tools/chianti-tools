#!/usr/bin/env python3
"""Focused direct 3D PIE qualification; serial baseline or MPI parity/restart."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[2]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',required=True,type=Path)
    p.add_argument('--out-dir',required=True,type=Path)
    p.add_argument('--mpi',action='store_true',help='use MPI.COMM_WORLD')
    p.add_argument('--reference',type=Path,help='serial result.npz for parity')
    p.add_argument('--restart-from',type=Path,help='copy serial restart_seed.npz into fresh output')
    p.add_argument('--chianti-root',type=Path,help='optional actual CHIANTI fixed-temperature rate-provider smoke (serial)')
    a=p.parse_args()
    if a.mpi:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD
    else:comm=None
    rank=0 if comm is None else comm.rank
    size=1 if comm is None else comm.size
    if size>1 and (a.reference is None or a.chianti_root is not None):
        p.error('MPI requires --reference; run CHIANTI provider smoke serially')
    os.environ['CHIANTI_M1293_LIBRARY']=str(a.library.resolve())
    sys.path.insert(0,str(ROOT/'tests'))
    from test_m12_9_3 import fixture,solve,L,ATOMIC,ORIGIN,LIB
    from chianti_tools.rt.amr_geometry import LeafMesh
    from chianti_tools.rt.amr_pie import solve_amr_pie,PIEConvergenceError,audit_angular_escape
    from chianti_tools.rt.radial_coupled import solve_hydrogen_radial
    from chianti_tools.rt.radial_transport import SphericalShellGrid
    from chianti_tools.rt.charge_exchange import ChargeExchangeFits
    from chianti_tools.rt.native import native_rt_status
    from chianti_tools.rt.electron_rates import ChiantiElectronRates
    def root_action(fn):
        if rank==0:
            try: v=fn();e=None
            except Exception as exc:v=None;e=f'{type(exc).__name__}: {exc}'
        else:v=e=None
        if comm is not None:e=comm.bcast(e,root=0)
        if e:raise RuntimeError(e)
        return v
    root_action(lambda:a.out_dir.mkdir(parents=True,exist_ok=False))
    start=time.perf_counter();ntests=None;radial=[];frequency=[];chianti={'status':'NOT_REQUESTED'}
    if size==1:
        proc=subprocess.run([sys.executable,'-m','unittest','discover','-s','tests','-p','test_m12_9_3.py','-v'],
            cwd=ROOT,env=dict(os.environ,PYTHONPATH=str(ROOT/'src')),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        (a.out_dir/'focused-tests.log').write_text(proc.stdout)
        match=re.search(r'Ran (\d+) tests?',proc.stdout)
        if proc.returncode or not match:raise RuntimeError('focused tests failed')
        ntests=int(match[1])
        # Same H provider and cross sections; compare center-ray approximation
        # with accepted volume-averaged shell solution across an ionization front.
        for n in (16,32,64):
            m=LeafMesh.uniform([1e17,-1,-1],[1e19,1,1],[n,1,1])
            args=fixture(m,density=3.,luminosity=1e35);r=solve(args);_,s,t,op,src,_=args
            c,alpha=t.evaluate_balance(s.plasma.temperature_K)
            ref=solve_hydrogen_radial(SphericalShellGrid(np.linspace(1e17,1e19,n+1)),src,s.plasma.temperature_K,
                s.plasma.hydrogen_density_cm3,op.sigma_cm2[0],c[:,0],alpha[:,1],threshold_eV=13.6,library=LIB)
            x=r.fixed_state.plasma.fractions[:,1];y=ref.fractions[:,1]
            assert np.all(np.diff(x)<0) and x[0]>.5>x[-1]
            front=float(np.interp(.5,x[::-1],m.centers_cm[::-1,0]))
            ref_front=float(np.interp(.5,y[::-1],m.centers_cm[::-1,0]))
            radial.append(dict(cells=n,max_fraction_error=float(np.max(abs(x-y))),front_cm=front,
                radial_front_cm=ref_front,front_relative_error=abs(front/ref_front-1)))
        if not (radial[-1]['max_fraction_error']<.002 and radial[-1]['front_relative_error']<.002 and
            radial[2]['max_fraction_error']<radial[1]['max_fraction_error']<radial[0]['max_fraction_error']):
            raise RuntimeError('radial spatial convergence failed')
        # Fixed geometry, energy group convergence to a 1024-node reference.
        from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
        from chianti_tools.rt.energy import EnergyGrid
        from chianti_tools.rt.sed import SED
        m=LeafMesh.uniform([1e17,-1,-1],[1e19,1,1],[32,1,1])
        _,s,t,_,_,o=fixture(m,density=3.,luminosity=1e35)
        solutions=[]
        for ng in (16,64,256,1024):
            op=PreparedIonicOpacity(ATOMIC,s.plasma.layout,EnergyGrid.logarithmic(13.6,300.,ng),
                                    align_thresholds=True,library=LIB)
            src=op.grid.bin(SED.powerlaw(13.6,300.,-1.4,luminosity_erg_s=1e35))
            sol=solve((m,s,t,op,src,o)).fixed_state.plasma.fractions[:,1]
            solutions.append(sol)
        for ng,sol in zip((16,64,256,1024),solutions):
            frequency.append(dict(requested_groups=ng,max_fraction_error=float(np.max(abs(sol-solutions[-1])))))
        if not frequency[2]['max_fraction_error']<1e-5 or not frequency[2]['max_fraction_error']<frequency[1]['max_fraction_error']<frequency[0]['max_fraction_error']:
            raise RuntimeError('frequency convergence failed')
        if a.chianti_root is not None:
            args=fixture()
            c=ChiantiElectronRates(a.chianti_root).prepare_table(args[1].plasma.layout,[8000.,10000.,20000.],
                temperature_scope='nonrelativistic')
            r=solve((args[0],args[1],c,*args[3:]))
            chianti=dict(status='PASS',provider=c.provenance,iterations=len(r.history),max_reaction_residual=float(r.reaction_residual.max()))
    # Inhomogeneous real legacy rates+Verner+Auger+FS10+CHXDAT, manufactured
    # 3D input; no inferred hydro fields or accepted BHW population overwrite.
    mesh=LeafMesh.uniform([-L]*3,[L]*3,[2,2,2])
    args=fixture(mesh,density=np.linspace(.1,.4,mesh.nleaf),atomic=(1,2,8),branched=True,luminosity=1e36,emax=3000.)
    cx=ChargeExchangeFits(ATOMIC/'cx/CHXDAT.txt')
    options=dict(enable_secondary=True,charge_exchange=cx,cx_outside='zero',cx_invalid='zero',library=LIB,comm=comm,batch_size=8)
    if a.restart_from is not None:
        cp=a.out_dir/'restart_seed.npz'
        root_action(lambda:shutil.copyfile(a.restart_from,cp))
        if comm is not None:comm.Barrier()
        r=solve_amr_pie(*args,**options,checkpoint=cp,resume=True)
    else:
        r=solve_amr_pie(*args,**options)
        if size==1:
            try:solve_amr_pie(*args,**options,checkpoint=a.out_dir/'restart_seed.npz',max_iterations=3)
            except PIEConvergenceError:pass
            else:raise RuntimeError('checkpoint fixture converged too early')
    dirs=np.r_[np.eye(3),-np.eye(3)]
    angular=audit_angular_escape(mesh,r.fixed_state,args[3],args[4],ORIGIN,dirs,np.full(6,1/6),comm=comm)
    if comm is not None:
        # Deliberate different valid source position on one rank exercises
        # collective identity refusal (must not deadlock or return a solution).
        bad=list(args);bad[-1]=ORIGIN.copy();bad[-1][0]=1e16 if rank==0 else 0.
        try:solve_amr_pie(*bad,**options)
        except ValueError as exc:
            if 'rank input identities differ' not in str(exc):raise
        else:raise RuntimeError('rank input mismatch not rejected')
    history=np.array([[v.step,v.max_fraction_change,v.max_reaction_residual,v.max_ray_photon_closure,v.max_ray_energy_closure] for v in r.history])
    def write():
        arrays=dict(fractions=r.fixed_state.plasma.fractions,electron_density_cm3=r.electron_density_cm3,
            photon_flux=r.field.photon_intensity_cm2_s,energy_flux=r.field.energy_intensity_erg_cm2_s,
            optical_depth=r.optical_depth,reaction_residual=r.reaction_residual,history=history,
            escaped_photon_s=angular.escaped_photon_s,escaped_energy_erg_s=angular.escaped_energy_erg_s,
            input_sha256=np.array(r.input_sha256))
        parity={}
        if a.reference:
            with np.load(a.reference,allow_pickle=False) as ref:
                if str(ref['input_sha256'])!=r.input_sha256:raise RuntimeError('reference identity mismatch')
                for k,v in arrays.items():
                    if k=='input_sha256':continue
                    prev=ref[k]
                    if v.shape!=prev.shape:raise RuntimeError('reference shape mismatch '+k)
                    err=float(np.max(abs(v-prev)/np.maximum(np.maximum(abs(v),abs(prev)),1e-14),initial=0.))
                    # tiny closure residuals can differ by last-bit noise
                    if k in ('history','reaction_residual'):
                        if not np.allclose(v,prev,rtol=1e-6,atol=1e-12):raise RuntimeError('diagnostic parity '+k)
                    elif err>2e-12:raise RuntimeError('rank parity '+k)
                    parity[k]=err
        np.savez_compressed(a.out_dir/'result.npz',**arrays)
        files=['src/chianti_tools/rt/amr_pie.py','tests/test_m12_9_3.py','qualification/amr/qualify_m12_9_3.py',
               'src/chianti_tools/rt/equilibrium.py','src/chianti_tools/rt/coupled.py','src/chianti_tools/rt/amr_rays.py',
               'src/chianti_tools/rt/amr_spectral.py']
        report=dict(milestone='M12.9.3',status='PASS',scope=r.scope,rank_count=size,rank_owned_cells=r.rank_owned_cells,
          total_ray_segments=r.total_ray_segments,focused_tests=ntests,iterations=len(r.history),
          max_fraction_change=r.history[-1].max_fraction_change,max_reaction_residual=float(r.reaction_residual.max()),
          max_ray_photon_closure=max(v.max_ray_photon_closure for v in r.history),
          max_ray_energy_closure=max(v.max_ray_energy_closure for v in r.history),
          angular_photon_closure=float(abs(angular.photon_closure).max()),angular_energy_closure=float(abs(angular.energy_closure).max()),
          radial_spatial_convergence=radial,frequency_convergence=frequency,mpi_reference_parity=parity,cross_rank_restart=bool(a.restart_from and size>1),
          physics=r.physics,chianti_provider_smoke=chianti,input_sha256=r.input_sha256,native_library=native_rt_status(LIB),
          python=sys.version,numpy=np.__version__,prior_campaigns_repeated=False,wall_s=time.perf_counter()-start,
          source_sha256={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in files})
        (a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
        print(f'PASS M12.9.3: {size} ranks, {len(r.history)} coupled iterations, residual {r.reaction_residual.max():.3e}',flush=True)
    root_action(write)


if __name__=='__main__':main()
