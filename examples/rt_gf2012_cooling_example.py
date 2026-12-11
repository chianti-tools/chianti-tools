#!/usr/bin/env python3
"""Supplied-state GF2012 cooling; not a solved equilibrium or net heat.

python examples/rt_gf2012_cooling_example.py --cooling-root atomic/cooling
"""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools import rt


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cooling-root',type=Path,default=Path('atomic/cooling'));a=p.parse_args()
    layout=rt.IonLayout((1,2,8)); T=np.array([1e4,1e5,1e6,1e7,1e8]);f=np.zeros((len(T),layout.nstages))
    # Illustrative H II, He III, O III; not a CIE/PIE fraction calculation.
    for z,q in [(1,1),(2,2),(8,2)]:f[:,layout.stage_index(z,q)]=1
    state=rt.PlasmaState(layout,T,np.full(len(T),100.),[1.,.0833,4.57e-4],f)
    table=rt.GnatFerlandCooling(a.cooling_root).prepare_table(layout);r=table.volume_rates(state)
    print('Prescribed populations only; no equilibrium or thermal solution.')
    print('T[K] ne[cm^-3] H He O total [erg cm^-3 s^-1]')
    for t,n,e,total in zip(T,r.electron_density_cm3,r.element_power,r.total_power):print(f'{t:.5e} {n:.7e} '+ ' '.join(f'{v:.7e}' for v in e)+f' {total:.7e}')

if __name__=='__main__':main()
