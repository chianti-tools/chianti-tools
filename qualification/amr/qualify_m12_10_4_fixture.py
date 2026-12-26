#!/usr/bin/env python3
"""Manufactured ten-element metal-enhanced thick direct-field fixture."""
import argparse,json,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'tests'))
from test_m12_10_4 import fixture,LIB,ATOMIC
from chianti_tools.rt.bhw_bound_free import element_tau
from chianti_tools.rt.bhw_adaptive_shielding import ion_density
from chianti_tools.rt.amr_geometry import LeafIndex
from chianti_tools.rt.amr_rays import trace_ray,Ray

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--library',type=Path,default=LIB);a.add_argument('--atomic-root',type=Path,default=ATOMIC)
    a.add_argument('--out-dir',required=True,type=Path);a.add_argument('--mpi',action='store_true');a.add_argument('--reference',type=Path)
    a=a.parse_args();comm=None
    if a.mpi:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD
    p,src,mesh,origin,fixed,sol,ch=fixture(a.library,a.atomic_root,comm)
    if comm and comm.rank:return
    st=sol.fixed_state.plasma;idx=LeafIndex(mesh);d=ion_density(st);cols=[]
    for pt in mesh.centers_cm:
        v=pt-origin;ray=trace_ray(idx,Ray(origin,v,np.linalg.norm(v)))
        cols.append(ray.length_cm@d[ray.rows])
    tau,parts=element_tau(np.asarray(cols),p)
    np.testing.assert_allclose(tau,sol.optical_depth,rtol=2e-12,atol=1e-14)
    x=np.exp(-tau);y=-np.expm1(-tau);closure=float(np.max(abs(x+y-1)))
    assert closure<=2e-12
    ih=[p.layout.atomic_numbers.index(z) for z in (1,2,8)]
    metal=float(np.max(parts[:,[i for i in range(10) if i not in ih]].sum(1)))
    assert metal>0
    arrays=dict(fractions=st.fractions,tau=tau,electron_density=sol.electron_density_cm3,element_tau=parts)
    if a.reference:
        with np.load(a.reference) as z:
            for k,v in arrays.items():np.testing.assert_allclose(v,z[k],rtol=2e-10,atol=1e-14)
    a.out_dir.mkdir(parents=True,exist_ok=False);np.savez_compressed(a.out_dir/'result.npz',**arrays)
    r=dict(status='PASS',ranks=sol.rank_count,iterations=len(sol.history),closure=closure,**ch,max_residual=float(sol.reaction_residual.max()),
        max_tau=float(tau.max()),max_metal_tau=metal,max_fraction_change=float(np.max(abs(st.fractions-fixed.plasma.fractions))),
        scope='actual ten-element Verner/Auger data; manufactured positive electron rates and metal-enhanced abundances; independent ray/chemistry/feedback numerical fixture, not astrophysical rate validation')
    (a.out_dir/'REPORT.json').write_text(json.dumps(r,indent=2)+'\n');print('PASS M12.10.4 fixture',json.dumps(r),flush=True)
if __name__=='__main__':main()
