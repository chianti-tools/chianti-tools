#!/usr/bin/env python3
"""Plot M11.10 phase diagrams and k-plots from a saved NPZ (no simulation I/O)."""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools.synth.kinematics_plot import plot_kinematics


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path); p.add_argument('--out',required=True)
    p.add_argument('--weight-indices',type=int,nargs='+',help='0 volume, 1 mass, 2+ stored lines; default mass and all lines')
    p.add_argument('--scope',choices=['source','aperture'],default='source',help='Phase-diagram scope; k-plots always use the aperture')
    p.add_argument('--dispersion',choices=['bulk','line'],default='bulk'); p.add_argument('--kplot-weighting',choices=['pixels','weight'],default='pixels')
    p.add_argument('--min-pixel-fraction',type=float,default=0.,help='Display-only per shell/phase relative pixel-weight threshold')
    p.add_argument('--contour-probabilities',nargs='+',type=float,default=[.85,.92,.97]); p.add_argument('--kplot-limits',nargs=2,type=float)
    p.add_argument('--products',nargs='+',choices=['phase','kplot'],default=['phase','kplot']); p.add_argument('--ratio',type=int,nargs=2,help='Optional ratio of two zero-based emission line indices in T-density bins')
    p.add_argument('--normalization',choices=['fraction','integrated'],default='fraction'); p.add_argument('--cmap',default='inferno'); p.add_argument('--decades',type=float,default=5)
    p.add_argument('--common-scale',action='store_true',help='Shared color scale for normalized fraction panels'); p.add_argument('--zero-color',default='black'); p.add_argument('--invalid-color',default='lightgray'); p.add_argument('--ion-labels',choices=['pretty','internal'],default='pretty')
    p.add_argument('--dpi',type=int,default=300); p.add_argument('--formats',nargs='+',choices=['png','pdf','eps'],default=['png','pdf','eps'])
    a=p.parse_args()
    with np.load(a.source,allow_pickle=False) as data:
        plot_kinematics(data,a.out,weight_indices=a.weight_indices,scope=a.scope,dispersion=a.dispersion,kplot_weighting=a.kplot_weighting,min_pixel_fraction=a.min_pixel_fraction,
            probabilities=a.contour_probabilities,kplot_limits=a.kplot_limits,products=a.products,ratio=a.ratio,normalization=a.normalization,cmap=a.cmap,decades=a.decades,common_scale=a.common_scale,
            zero_color=a.zero_color,invalid_color=a.invalid_color,ion_labels=a.ion_labels,dpi=a.dpi,formats=a.formats)


if __name__=='__main__': main()
