#!/usr/bin/env python3
"""Plot saved multi-line scientific NPZ maps without atomic data or simulation I/O."""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools.synth.plotting import pretty_line_label, log_layer, positive_peak, save_publication

PC=3.0856775814913673e18


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path); p.add_argument('--out',required=True)
    p.add_argument('--cmap',default='inferno'); p.add_argument('--decades',type=float,default=5.)
    p.add_argument('--spatial-unit',choices=['pc','kpc'],default='kpc'); p.add_argument('--common-scale',action='store_true')
    p.add_argument('--dpi',type=int,default=300)
    p.add_argument('--formats',nargs='+',choices=['png','pdf','eps'],default=['png','pdf','eps'])
    p.add_argument('--zero-color',default='black'); p.add_argument('--invalid-color',default='lightgray')
    p.add_argument('--ion-labels',choices=['pretty','internal'],default='pretty')
    a=p.parse_args()
    if not np.isfinite(a.decades) or a.decades<=0: p.error('Positive decades required')
    if any(Path(a.out+e).exists() for e in tuple('.'+x for x in a.formats)): p.error('Plot output exists')
    with np.load(a.source,allow_pickle=False) as f:
        maps=f['surface_brightness_arcsec2']; ions=f['ions']; wave=f['wavelengths_A']; h=f['horizontal_edges_cm']; v=f['vertical_edges_cm']; axis=str(f['los_axis'])
        ha=str(f['horizontal_axis']); va=str(f['vertical_axis'])
    import matplotlib.pyplot as plt
    scale=PC*(1000 if a.spatial_unit=='kpc' else 1)
    n=len(maps); cols=min(3,n); rows=(n+cols-1)//cols
    fig,axs=plt.subplots(rows,cols,figsize=(4.3*cols,4*rows),squeeze=False,layout='constrained')
    fig.suptitle(f'Selected CIE contribution — LOS {axis} (unsupported power unknown)')
    common=positive_peak(maps) if a.common_scale else None
    for i,ax in enumerate(axs.flat):
        if i>=n: ax.set_visible(False); continue
        data=maps[i]; peak=positive_peak(data) if common is None else common
        im=log_layer(ax,h/scale,v/scale,data,cmap=a.cmap,decades=a.decades,peak=peak,zero_color=a.zero_color,invalid_color=a.invalid_color)
        ax.set(title=pretty_line_label(ions[i],wave[i]) if a.ion_labels=='pretty' else f'{ions[i]} {wave[i]:g} Å',aspect='equal',xlabel=f'{ha} ({a.spatial_unit})',ylabel=f'{va} ({a.spatial_unit})')
        fig.colorbar(im,ax=ax,label=r'erg cm$^{-2}$ s$^{-1}$ arcsec$^{-2}$')
    save_publication(fig,a.out,dpi=a.dpi,formats=a.formats); plt.close(fig)


if __name__=='__main__': main()
