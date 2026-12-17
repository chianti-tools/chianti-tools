"""Ideal low-density Case B recycling and exact-node SH95 reference access.

Case A uses the C4 cascade as-is. Case B omits direct ground capture,
suppresses n>=3 Lyman escape (conditional branching among remaining
channels), and treats 2p->1s as a trapped Ly-alpha production reservoir.
It is not a radiative-transfer solution or a density-dependent atom.
"""
import math
import numpy as np
from . import hydrogenic_cascade as c
from .hydrogenic_data import require,read_sh95

def case_b_graph(graph):
    """Transform accepted A graph without mutating it.
    2p is a terminal production tag; higher Lyman photons are locally
    reabsorbed until a non-ground decay. Metastable 2s sinks unchanged.
    """
    edges=[]
    for i,(ids,lines,p) in enumerate(graph.edges):
        if graph.shells[i]>=3:
            keep=ids!=0
            ids,lines,p=ids[keep],lines[keep],p[keep]
            require(len(p)>0 and p.sum()>0,"no conversion channel")
            p=p/p.sum()
        edges.append((ids.copy(),lines.copy(),p.copy()))
    return c.Cascade(graph.z,graph.nmax,tuple(edges),graph.shells.copy())

def solve_b(graph,capture):
    """Return escape-only E1, two-photon events, M1 photons, terminal arrivals,
    trapped Ly-alpha production. Input graph must be unmodified Case A.
    Direct ground capture is excluded; no prediction of Ly-alpha escape.
    """
    a=np.asarray(capture,dtype=float)
    require(a.ndim>=1 and a.shape[-1]==len(graph.edges) and np.all(np.isfinite(a)) and np.all(a>=0),"capture vector")
    a=a.copy();a[...,0]=0.
    b=case_b_graph(graph)
    ph,two,m1,ground=c.solve(b,a)
    trapped=ph[...,2,1].copy();ph[...,2,1]=0.
    return ph,two,m1,ground,trapped

def exact_sh95(path,z,case,T,ne,nu,nl):
    """Read exact table node, no interpolation, clamping or extrapolation."""
    t,n,keys,data,_=read_sh95(path,z,case)
    i=np.flatnonzero(t==T);j=np.flatnonzero(n==ne)
    require(len(i)==len(j)==1 and (nu,nl) in keys,"SH95 node/transition unavailable")
    return float(data[i[0],j[0],keys.index((nu,nl))])
