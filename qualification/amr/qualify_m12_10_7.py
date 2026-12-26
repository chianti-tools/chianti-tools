#!/usr/bin/env python3
"""Coupled mixed-level ten-element native parity and rank-independent restart."""
import argparse,json,sys
from pathlib import Path
import numpy as np
from mpi4py import MPI
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'tests'))
from test_m12_10_7 import mixed_mesh
from test_m12_10_4 import manufactured_rates,AB
from chianti_tools.rt.bhw_bound_free import PreparedBoundFreeBranches,fixed_population,chemistry
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.amr_pie import solve_amr_pie,PIEConvergenceError

def main(comm):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,required=True);p.add_argument('--atomic-root',type=Path,default=ROOT/'atomic')
    p.add_argument('--out-dir',type=Path,required=True);p.add_argument('--threads',type=int,default=1)
    p.add_argument('--checkpoint',type=Path);p.add_argument('--stop-after',type=int);p.add_argument('--restart',action='store_true')
    p.add_argument('--reference',type=Path);a=p.parse_args()
    if a.restart and (a.stop_after or not a.checkpoint):raise ValueError('restart controls')
    if a.stop_after is not None and (a.stop_after<1 or not a.checkpoint):raise ValueError('stop requires checkpoint')
    mesh=mixed_mesh();origin=np.zeros(3)
    prep=PreparedBoundFreeBranches(a.atomic_root,WARM_LAYOUT,EnergyGrid.logarithmic(13.6,13600,64),library=a.library,allow_missing_auger_single=True)
    src=prep.grid.bin(SED(np.array([13.6,100.,13600.]),np.array([1e36,1e36,1e32])))
    T=np.full(mesh.nleaf,1e5);nh=np.linspace(1.,30.,mesh.nleaf);rt=manufactured_rates()
    fixed=fixed_population(mesh,T,nh,AB,rt,prep,src,np.zeros((mesh.nleaf,len(src.photon_rate_s))),origin,library=a.library)
    args=(mesh,fixed,rt,prep,src,origin)
    if not comm.rank:a.out_dir.mkdir(parents=True,exist_ok=False)
    comm.Barrier()
    kw=dict(library=a.library,comm=comm,ray_backend='native_dyadic',threads=a.threads,checkpoint=a.checkpoint,resume=a.restart)
    if a.stop_after:
        try:solve_amr_pie(*args,**kw,max_iterations=a.stop_after)
        except PIEConvergenceError:
            if not comm.rank:
                (a.out_dir/'REPORT.json').write_text(json.dumps(dict(status='PASS_CHECKPOINT_STOP',ranks=comm.size,steps=a.stop_after),indent=2)+'\n')
                print('PASS native checkpoint stop',a.stop_after,flush=True)
            return
        raise ValueError('fixture unexpectedly converged before checkpoint')
    result=solve_amr_pie(*args,**kw,max_iterations=512)
    ref=solve_amr_pie(*args,library=a.library,comm=comm,max_iterations=512)
    arrays=dict(fractions=result.fixed_state.plasma.fractions,tau=result.optical_depth,ne=result.electron_density_cm3,
                photons=result.field.photon_intensity_cm2_s,energy=result.field.energy_intensity_erg_cm2_s,
                history=np.array([[x.step,x.max_fraction_change,x.max_reaction_residual,x.max_ray_photon_closure,x.max_ray_energy_closure] for x in result.history]))
    for k,v in [('fractions',ref.fixed_state.plasma.fractions),('tau',ref.optical_depth),('ne',ref.electron_density_cm3),
                ('photons',ref.field.photon_intensity_cm2_s),('energy',ref.field.energy_intensity_erg_cm2_s)]:
        np.testing.assert_allclose(arrays[k],v,rtol=2e-10,atol=1e-14)
    if a.reference:
        with np.load(a.reference,allow_pickle=False) as z:
            for k,v in arrays.items():
                # Independent rank grouping can alter solver stopping at
                # roundoff; verify numerical parity rather than asserting
                # bitwise identity for the existing coupled solver.
                if k=='history':
                    if len(v)!=len(z[k]):raise ValueError('restart iteration count')
                    np.testing.assert_allclose(v,z[k],rtol=2e-5,atol=1e-12)
                else:np.testing.assert_allclose(v,z[k],rtol=2e-10,atol=1e-14)
    ch,_=chemistry(result.fixed_state.plasma,result.electron_density_cm3)
    if not comm.rank:
        np.savez_compressed(a.out_dir/'result.npz',**arrays)
        report=dict(status='PASS_NATIVE_COUPLED',ranks=comm.size,threads=a.threads,iterations=len(result.history),
            residual=float(result.reaction_residual.max()),max_tau=float(result.optical_depth.max()),**ch,
            restart=a.restart,reference_parity=bool(a.reference),scope='mixed-level manufactured ten-element rates; existing fixed-T direct PIE; no atomic requalification')
        (a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2)+'\n')
        print('PASS M12.10.7 coupled native parity',comm.size,a.threads,json.dumps(report),flush=True)
if __name__=='__main__':
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)
