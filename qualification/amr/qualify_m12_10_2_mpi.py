#!/usr/bin/env python3
"""New mixed-level H/He/O direct transfer and independent ray parity smoke.
Manufactured gas with restored atomic data; not a previous qualification replay."""
import argparse,json
from pathlib import Path
import numpy as np
from chianti_tools.rt.bhw_coarsen import Domain
from chianti_tools.rt.bhw_adaptive_shielding import dyadic_mesh,row_locator,ray_tau,angular_targets
from chianti_tools.rt.amr_applications import LAYOUT,rate_table,controls
from chianti_tools.rt.amr_pie import solve_amr_pie,PIEConvergenceError
from chianti_tools.rt.amr_spectral import FixedIonicState
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_branches import PreparedBranchRadial
from chianti_tools.rt.sed import SED

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--library",type=Path,required=True);p.add_argument("--atomic-root",type=Path,required=True)
    p.add_argument("--out-dir",type=Path,required=True);p.add_argument("--mpi",action="store_true")
    p.add_argument("--reference",type=Path);p.add_argument("--restart",action="store_true")
    a=p.parse_args()
    if a.mpi:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD;rank=comm.rank;size=comm.size
    else:comm=None;rank=0;size=1
    if rank==0:a.out_dir.mkdir(parents=True,exist_ok=False)
    if comm:comm.Barrier()
    L=1e18;dom=Domain(np.full(3,-L),np.full(3,L),np.zeros(3),1e15,1.,5/3)
    # Refine one octant; preserve coarse and fine neighbors.
    side=np.r_[np.full(7,2),np.full(8,4)]
    ids=np.r_[np.arange(1,8),np.ravel_multi_index(np.array(list(np.ndindex(2,2,2))).T,(4,)*3)]
    mesh=dyadic_mesh(dom,side,ids,base=2)
    loc=row_locator(side,ids,4);T=np.full(mesh.nleaf,1e4);nh=np.linspace(.3,3.,mesh.nleaf);ab=np.array([1.,.082,.00049])
    rates=rate_table(a.atomic_root,T,extended=True)
    en=PreparedRadialEnergy(a.atomic_root,LAYOUT,EnergyGrid.logarithmic(13.6,3000.,32),mode="fs10",library=a.library)
    prep=PreparedBranchRadial(a.atomic_root,en,allow_missing_auger_single=True)
    src=prep.grid.bin(SED.powerlaw(13.6,3000.,-1.4,luminosity_erg_s=1e36))
    _,thin=controls(T,nh,ab,rates,prep,src,np.linalg.norm(mesh.centers_cm,axis=1),a.library)
    args=(mesh,FixedIonicState(mesh,thin.state,mesh.ids),rates,prep,src,dom.source)
    checkpoint=a.out_dir/"restart.npz"
    options=dict(comm=comm,library=a.library,enable_secondary=False)
    if a.restart:
        try:solve_amr_pie(*args,**options,checkpoint=checkpoint,max_iterations=2)
        except PIEConvergenceError:pass
        else:raise RuntimeError("fixture converged unexpectedly at restart seed")
    r=solve_amr_pie(*args,**options,checkpoint=checkpoint if a.restart else None,resume=a.restart)
    targets=np.r_[mesh.centers_cm,angular_targets(dom.left,dom.right,dom.source,48)]
    ix=np.arange(rank,len(targets),size);tau,err=ray_tau(loc,mesh,dom.source,targets[ix],r.fixed_state.plasma,prep.energy.opacity)
    gather=[(ix,tau,err)] if comm is None else comm.gather((ix,tau,err),root=0)
    if rank==0:
        all_tau=np.empty((len(targets),len(src.photon_rate_s)))
        for ix,t,er in gather:all_tau[ix]=t
        np.testing.assert_allclose(all_tau[:mesh.nleaf],r.optical_depth,rtol=2e-12,atol=1e-14)
        trans=np.exp(-all_tau[mesh.nleaf:]);absorb=-np.expm1(-all_tau[mesh.nleaf:])
        closure=float(np.max(np.abs(trans+absorb-1)))
        result=dict(fractions=r.fixed_state.plasma.fractions,tau=all_tau,solver_tau=r.optical_depth)
        if a.reference:
            with np.load(a.reference,allow_pickle=False) as z:
                for k,v in result.items():np.testing.assert_allclose(v,z[k],rtol=2e-12,atol=1e-14)
        np.savez_compressed(a.out_dir/"result.npz",**result)
        report=dict(status="PASS",ranks=size,leaves=mesh.nleaf,iterations=len(r.history),max_reaction_residual=float(r.reaction_residual.max()),
            center_tau_error=float(np.max(abs(all_tau[:mesh.nleaf]-r.optical_depth)/np.maximum(1,r.optical_depth))),angular_closure=closure,ray_length_error=max(x[2] for x in gather),restart=a.restart,reference_parity=bool(a.reference))
        (a.out_dir/"REPORT.json").write_text(json.dumps(report,indent=2)+"\n")
        print(json.dumps(report),flush=True)
if __name__=="__main__":main()
