#!/usr/bin/env python3
"""Evaluate a manufactured supplied plasma using the accepted cooling cache.

Example:
    python examples/rt_modern_cooling_table.py \
        m12_5k3-cache/modern_cooling_chianti11.0.2_warm_801.npz \
        --chianti-root ./chianti --cells 2048 --chunk-size 1024

The example specifies populations, rather than solving CIE/PIE/NEI.
"""
import argparse
import numpy as np
from chianti_tools import rt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache'); p.add_argument('--chianti-root',required=True)
    p.add_argument('--cells',type=int,default=2048);p.add_argument('--chunk-size',type=int,default=1024)
    a=p.parse_args()
    if a.cells<=0: p.error('--cells must be positive')
    nodes=rt.load_modern_cooling_cache(a.cache,chianti_root=a.chianti_root)
    layout=nodes.layout
    f=np.zeros((a.cells,layout.nstages))
    # Manufactured fully stripped populations, not an equilibrium prediction.
    f[:,np.array(layout.offsets[1:])-1]=1
    abundance=np.array([1.,.098,.000251,7.94e-5,.000319,.000123,1.26e-5,3.16e-6,3.24e-5,6.31e-7])
    plasma=rt.PlasmaState(layout,np.geomspace(1e4,1e8,a.cells),np.full(a.cells,100.),abundance,f)
    r=rt.evaluate_modern_cooling_table(nodes,plasma,chunk_size=a.chunk_size,return_dynamic_masks=False)
    print('Processes:',r.processes)
    print('Cells:',len(r.total_cooling))
    print('Cooling range [erg cm^-3 s^-1]:',r.total_cooling.min(),r.total_cooling.max())
    print('Electron density [cm^-3]:',r.electron_density_cm3[0])


if __name__=='__main__':main()
