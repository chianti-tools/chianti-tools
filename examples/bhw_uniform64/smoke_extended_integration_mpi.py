"""Manufactured eight-rank PPV integration with actual strict receipts."""
import tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import run as d
from mpi4py import MPI
from extended_ppv import RankEmitters,generate
from chianti_tools.synth.model import _WEIGHTS

comm=MPI.COMM_WORLD
assert comm.size==8
tmp=tempfile.TemporaryDirectory() if comm.rank==0 else None
base=Path(comm.bcast(tmp.name if tmp else None,root=0))
strict=base/"strict";out=base/"extended";staging=out/"staging"
n=2;names=[f"test{i}" for i in range(8)]
run="manufactured-run";emitter_sha="manufactured-emitter"
if comm.rank==0:
    for folder in ("cubes","moments","maps","profiles"):(strict/folder).mkdir(parents=True)
    staging.mkdir(parents=True);(out/"maps").mkdir()
    # cell 0 strict, cells 1..7 approximate, rank 0 has no additions.
    emit={}
    for phase,idx,has in (("warm_PIE",0,True),("hot_CIE",1,False)):
        for k,v in dict(ids=np.array([idx]),t=np.array([1e6]),vol=np.ones(1),
                        vel=np.zeros((1,3)),power=np.full((1,8),float(has)),
                        known=np.full((1,8),has,bool)).items():emit[phase+"_"+k]=v
    for j,name in enumerate(names):
        d.line_products(strict,emit,name,j,_WEIGHTS[1],np.tile(np.arange(3,dtype=float),(3,1)),
                        d.velocity.velocity_edges(),run,n=n,emitter_sha=emitter_sha)
        np.savez(out/"maps"/(name+".npz"),strict_power_erg_s=np.r_[1.,np.zeros(7)],
                 approximate_power_erg_s=np.r_[0.,np.full(7,2.)],approximate_volume_cm3=np.r_[0.,np.ones(7)])
comm.Barrier()
staged=RankEmitters(True)
if comm.rank:
    staged.add(np.array([comm.rank]),np.array([1e6]),np.zeros((1,3)),np.ones(1),
               np.full((1,8),2.),np.ones((1,8),bool))
staged.write(staging,comm.rank,8)
comm.Barrier()
hashes=generate(comm,d,strict,out,staging,SimpleNamespace(names=names,z=[1]*8),
                run,{"emitter_index_sha256":emitter_sha},n)
if comm.rank==0:
    assert len(hashes)==33
    with np.load(out/"extended_velocity_profiles.npz") as z:
        np.testing.assert_allclose(z["combined_bin_power_erg_s"].sum(-1)+
            z["combined_tails_erg_s"].sum(-1)+z["unprofiled_power_erg_s"][:,:,1,None],15.)
    print("PASS eight-rank integrated PPV: 24 cubes, 8 line profiles, marginal closure",flush=True)
    d.up.write_json(out/"REPORT.json",dict(ppv_regenerated=True,extended_ppv_sha256=hashes,
                    lines=[dict(line=x,strict_power_erg_s=1.,approximate_power_erg_s=14.) for x in names]))
comm.Barrier()
from plot_extended_ppv import plot_run
plot_run(out,formats=("png",),dpi=35,rank=comm.rank,ranks=comm.size)
comm.Barrier()
if comm.rank==0:
    assert len(list((out/"figures"/"kinematics").rglob("*.png")))==32
    print("PASS eight-rank kinematic rendering: 32 figures",flush=True)
if tmp:tmp.cleanup()
