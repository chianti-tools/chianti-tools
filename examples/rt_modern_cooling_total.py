#!/usr/bin/env python3
"""Reusable prepared cooling for supplied manufactured plasma states.

Example:
    python examples/rt_modern_cooling_total.py \
        m12_5k3-cache/modern_cooling_chianti11.0.2_warm_801.npz \
        --chianti-root ./chianti --cells 2048 --threads 8

No equilibrium or hydrodynamical solve is performed.
"""
import argparse
import numpy as np
from chianti_tools import rt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache');p.add_argument('--chianti-root',required=True)
    p.add_argument('--cells',type=int,default=2048);p.add_argument('--threads',type=int,default=1)
    a=p.parse_args()
    if a.cells<=0:p.error('--cells must be positive')
    nodes=rt.load_modern_cooling_cache(a.cache,chianti_root=a.chianti_root)
    layout=nodes.layout;f=np.zeros((a.cells,layout.nstages));f[:,np.array(layout.offsets[1:])-1]=1
    abundance=np.array([1.,.098,.000251,7.94e-5,.000319,.000123,1.26e-5,3.16e-6,3.24e-5,6.31e-7])
    t=np.geomspace(1e4,1e8,a.cells)
    with rt.prepare_modern_cooling_total(nodes) as table:
        print('Owned native bytes:',table.owned_native_bytes)
        # Reuse the handle for different supplied density states.
        for density in (100.,200.):
            plasma=rt.PlasmaState(layout,t,np.full(a.cells,density),abundance,f)
            r=table.evaluate(plasma,threads=a.threads)
            print('nH, cooling range [erg cm^-3 s^-1]:',density,r.total_cooling.min(),r.total_cooling.max())


if __name__=='__main__':main()
