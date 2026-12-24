#!/usr/bin/env python3
"""Eight-rank synthetic product test. NOT a BHW physical qualification."""
import argparse
from pathlib import Path
import run
import numpy as np
from mpi4py import MPI

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-dir",required=True,type=Path)
    a=p.parse_args()
    comm=MPI.COMM_WORLD
    run.require(comm.size==8,"eight ranks required")
    out=a.out_dir
    if comm.rank==0:
        out.mkdir(parents=True,exist_ok=False)
        for d in ("maps","cubes","moments","profiles","figures"): (out/d).mkdir()
    comm.Barrier()
    names=list(run.DEFAULT_LINES[i][0] for i in range(8))
    edges=run.velocity.velocity_edges()
    spatial=np.tile(np.arange(3)*1e21,(3,1))
    vol=1e63
    data={}
    for ip,phase in enumerate(run.PHASES):
        ids=np.array([0,1,3,7])
        v=np.array([[10.,20.,30.],[-2.,3.,5.],[30000.,0.,0.],[0.,0.,0.]])
        power=np.tile(np.array([1.,0.,3.,4.])[:,None],(1,8))*(ip+1)
        known=np.tile(np.array([True,False,True,True])[:,None],(1,8))
        for k,x in dict(ids=ids,t=np.full(4,1e5 if ip==0 else 2e8),
                        vol=np.full(4,.25*vol),vel=v,power=power,known=known).items():
            data[f"{phase}_{k}"]=x
    j=comm.rank
    run.line_products(out,data,names[j],j,16.,spatial,edges,"synthetic",n=2)
    # Repeat with frozen output receipts; no overwrite.
    run.line_products(out,data,names[j],j,16.,spatial,edges,"synthetic",n=2)
    p=out/"profiles"/(names[j]+".npz")
    z=run.load_checkpoint(p,"synthetic","emitter_index")
    np.testing.assert_allclose(z["baseline"],[8,16])
    np.testing.assert_allclose(z["excluded"],[3,6])
    for los in "xyz":
        path=out/"cubes"/(names[j]+"_"+los+".npz")
        q=run.ppv.load_cube(path)
        run.require(q.shape==(2,2,len(edges)-1),"cube geometry")
    comm.Barrier()
    if comm.rank==0:
        run.require(len(list((out/"cubes").glob("*.npz")))==24,"exact MPI task coverage")
        ref=dict(wavelength_A=np.array([x[2] for x in run.DEFAULT_LINES[:8]]),approximate_unprofiled_erg_s=np.zeros(8))
        run.finalize_profiles(out,names,[8]*8,ref,"synthetic","emitter_index")
        run.integrated_spectrum(out,names,ref,"synthetic","emitter_index",("png",))
        run.require((out/"figures/selected_line_spectrum.png").is_file(),"selected-line spectral figure")
        print("PASS: eight MPI ranks / 8 synthetic lines / 24 cubes / resume / power and coverage closure / spectrum",flush=True)

if __name__=="__main__":
    try:main()
    except (Exception, KeyboardInterrupt):
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)
