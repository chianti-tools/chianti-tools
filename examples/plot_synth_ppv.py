#!/usr/bin/env python3
"""Replot a saved synthesis PPV diagnostics NPZ, without rerunning the simulation."""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools.synth.plotting import plot_ppv_arrays

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path); p.add_argument('--out',required=True)
    p.add_argument('--cmap',default='inferno'); p.add_argument('--decades',type=float,default=3.)
    p.add_argument('--moment-min-fraction',type=float,default=1e-3)
    p.add_argument('--moment-min-power',type=float,default=0.)
    p.add_argument('--zero-color',default='black'); p.add_argument('--invalid-color',default='lightgray')
    p.add_argument('--ion-labels',choices=['pretty','internal'],default='pretty')
    p.add_argument('--dpi',type=int,default=300); p.add_argument('--formats',nargs='+',choices=['png','pdf','eps'],default=['png','pdf','eps'])
    a=p.parse_args()
    if any(Path(a.out+s+'.'+e).exists() for s in ('','_channels') for e in a.formats): p.error('Plot output exists')
    if not np.isfinite([a.decades,a.moment_min_fraction,a.moment_min_power]).all() or a.decades<=0 or not 0<=a.moment_min_fraction<=1 or a.moment_min_power<0 or a.dpi<1: p.error('Invalid plotting limits')
    with np.load(a.source,allow_pickle=False) as data:
        if 'blue_channel' not in data: print('Historical NPZ: displaying the central saved channel instead of the unsaved integrated blue channel.')
        plot_ppv_arrays(data,a.out,cmap=a.cmap,decades=a.decades,moment_min_fraction=a.moment_min_fraction,moment_min_power=a.moment_min_power,zero_color=a.zero_color,invalid_color=a.invalid_color,ion_labels=a.ion_labels,dpi=a.dpi,formats=a.formats)
if __name__=='__main__': main()
