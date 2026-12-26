#!/usr/bin/env python3
"""MPI cross-owner shielding fixture: compare distributed and serial H PIE."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import numpy as np
from mpi4py import MPI

ROOT=Path(__file__).resolve().parents[2]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,required=True)
    p.add_argument('--out-dir',type=Path,required=True)
    a=p.parse_args()
    comm=MPI.COMM_WORLD
    if comm.size<2:p.error('launch with at least two MPI ranks')
    os.environ['CHIANTI_M1293_LIBRARY']=str(a.library.resolve())
    sys.path.insert(0,str(ROOT/'tests'))
    from test_m12_9_3 import fixture, L
    from chianti_tools.rt.amr_geometry import LeafMesh,LeafIndex
    from chianti_tools.rt.amr_rays import Ray,trace_ray
    from chianti_tools.rt.amr_pie import solve_amr_pie
    m=LeafMesh.uniform([-L]*3,[L]*3,[4,3,3])
    args=fixture(m,density=np.linspace(1.,5.,m.nleaf),luminosity=1e35)
    opts=dict(library=a.library.resolve())
    dist=solve_amr_pie(*args,comm=comm,**opts)
    error=None
    if comm.rank==0:
        try:
            a.out_dir.mkdir(parents=True,exist_ok=False)
            ref=solve_amr_pie(*args,**opts)
            idx=LeafIndex(m);remote=0
            for i,c in enumerate(m.centers_cm):
                ray=trace_ray(idx,Ray(args[-1],c-args[-1],np.linalg.norm(c-args[-1])))
                remote+=int(np.any(ray.rows%comm.size!=i%comm.size))
            if remote==0:raise RuntimeError('no cross-owner ray intersections')
            fields={'fractions':(dist.fixed_state.plasma.fractions,ref.fixed_state.plasma.fractions),
                'optical_depth':(dist.optical_depth,ref.optical_depth),
                'photon_flux':(dist.field.photon_intensity_cm2_s,ref.field.photon_intensity_cm2_s)}
            parity={}
            for k,(x,y) in fields.items():
                d=float(np.max(abs(x-y)/np.maximum(np.maximum(abs(x),abs(y)),1e-14)))
                if d>2e-12:raise RuntimeError('cross-owner parity '+k)
                parity[k]=d
            report=dict(status='PASS',milestone='M12.9.3',scope='cross-owner shielding with manufactured nonuniform H state',
                rank_count=comm.size,rank_owned_cells=dist.rank_owned_cells,remote_dependency_rays=remote,
                total_ray_segments=dist.total_ray_segments,leaf_count=m.nleaf,iterations=len(dist.history),parity=parity,
                max_reaction_residual=float(dist.reaction_residual.max()),input_sha256=dist.input_sha256,
                source_sha256={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in
                    ['src/chianti_tools/rt/amr_pie.py','tests/test_m12_9_3.py','qualification/amr/qualify_m12_9_3_mpi_shielding.py']})
            (a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
            print(f'PASS cross-owner shielding: {remote}/{m.nleaf} rays cross ownership',flush=True)
        except Exception as exc:error=f'{type(exc).__name__}: {exc}'
    error=comm.bcast(error,root=0)
    if error:raise RuntimeError(error)
if __name__=='__main__':main()
