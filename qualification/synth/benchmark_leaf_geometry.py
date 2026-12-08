#!/usr/bin/env python3
"""Synthetic nested hierarchy at the BlackHoleWeather reference scale."""
import argparse
import json
import time
from pathlib import Path
import numpy as np
from chianti_tools import synth


def nested_chunks(root=128, max_level=10, chunk_size=65536):
    if root<4 or root%4 or max_level<0 or chunk_size<1:
        raise ValueError("root must be divisible by four; nonnegative depth; positive chunk")
    # Each level refines the central half in each direction; finest fills
    # its complete local region. Non-power-of-two root also supported.
    length=3.085677580962325e23
    lo=(-length/2,)*3
    hi=(length/2,)*3
    offset=0
    for level in range(max_level+1):
        step=length/root/2**level
        start=(root*2**level-root)//2
        for a in range(0,root**3,chunk_size):
            keys=np.arange(a,min(a+chunk_size,root**3),dtype=np.int64)
            x=keys%root; y=keys//root%root; z=keys//root**2
            if level<max_level:
                mask=~((x>=root//4)&(x<3*root//4)&(y>=root//4)&(y<3*root//4)&(z>=root//4)&(z<3*root//4))
                x,y,z=x[mask],y[mask],z[mask]
            n=x.size
            if not n: continue
            pos=tuple(lo[i]+(q+start+.5)*step for i,q in enumerate((x,y,z)))
            w=np.full(n,step)
            zeros=np.zeros(n)
            mesh=synth.MeshInfo(np.full(n,level,dtype=np.int32),np.full(n,level,dtype=np.int32),
                np.arange(offset,offset+n,dtype=np.int64),"synthetic nested","leaf",lo,hi,None)
            offset+=n
            yield synth.HydroCells(pos,(w,)*3,(zeros,)*3,np.full(n,1e-24),
                        np.ones(n),np.ones(n),np.full(n,step**3),0.,"synthetic",.61,mesh=mesh)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=int,default=128)
    p.add_argument("--max-level",type=int,default=10)
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--out",type=Path,default=Path("leaf_benchmark.json"))
    a=p.parse_args()
    count=(a.root**3-(a.root//2)**3)*a.max_level+a.root**3
    start=time.perf_counter()
    r=synth.validate_leaf_geometry(nested_chunks(a.root,a.max_level,a.chunk_size),
        expected_cell_count=count,expected_mass_g=(3.085677580962325e23)**3*1e-24)
    r["seconds"]=time.perf_counter()-start
    r["synthetic"]=True
    print(json.dumps(r,indent=2))
    a.out.write_text(json.dumps(r,indent=2)+"\n")
    return int(r["status"]!="PASS")


if __name__=="__main__": raise SystemExit(main())
