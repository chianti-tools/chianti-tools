#!/usr/bin/env python3
"""Manufactured eight-rank extended coverage reduction; not physical data."""
import run
import numpy as np
from mpi4py import MPI
from extended_coverage import nearest_nodes, missing_only, accumulate

comm=MPI.COMM_WORLD
assert comm.size==8
i=comm.rank
# All eight rank-owned cells are disjoint. Four are strict-covered,
# four require endpoint continuation above the classical ceiling.
known=np.array([[i<4]])
q=nearest_nodes(np.array([1e12]),[1e4,1e8],[2.,3.])
p,ok=missing_only(known,q[:,None],np.ones((1,1),bool))
power=np.zeros((8,1));volume=power.copy()
accumulate(power,volume,np.array([i]),np.ones(1),p,ok)
for a in (power,volume):
    if i==0:comm.Reduce(MPI.IN_PLACE,a,op=MPI.SUM,root=0)
    else:comm.Reduce(a,None,op=MPI.SUM,root=0)
if i==0:
    np.testing.assert_array_equal(power[:,0],[0,0,0,0,3,3,3,3])
    np.testing.assert_array_equal(volume[:,0],[0,0,0,0,1,1,1,1])
    strict=np.array([1.,1.,1.,1.,0,0,0,0])
    z=run.maps(strict+power[:,0],strict+volume[:,0],
               np.tile(np.arange(3,dtype=float),(3,1)),0)
    for d in z.values():
        assert np.isfinite(d['slice_value']).all()
        np.testing.assert_allclose(d['known_geometric_fraction'],1.)
    print("PASS eight-rank extended reduction, disjoint power, full manufactured coverage")
