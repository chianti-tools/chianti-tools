"""Plot native density and temperature cell slices at multiple scales."""
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import MaxNLocator
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from chianti_tools.synth.readers.blackholeweather import _slice_mask

KPC = 1000*PC

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("filename")
    p.add_argument("--axis", choices=list("xyz"), default="y")
    p.add_argument("--plane", type=float, default=0.)
    p.add_argument("--fov", type=float, nargs="+", default=[100,20,2,.2])
    p.add_argument("--rho-min", type=float, default=1e-29)
    p.add_argument("--rho-max", type=float, default=1e-21)
    p.add_argument("--temp-min", type=float, default=1e2)
    p.add_argument("--temp-max", type=float, default=1e9)
    p.add_argument("--chunk-size", type=int)
    p.add_argument("--out", default="bhw_slices.png")
    a = p.parse_args()
    if (not np.all(np.isfinite(a.fov)) or min(a.fov)<=0 or not np.isfinite(a.plane)
        or not 0<a.rho_min<a.rho_max or not 0<a.temp_min<a.temp_max):
        p.error("invalid FOV, plane or positive color bounds")
    los,u,v = {"x":(0,1,2),"y":(1,0,2),"z":(2,0,1)}[a.axis]
    names="xyz"
    batches=[]
    for cells in synth.iter_blackholeweather(a.filename,chunk_size=a.chunk_size):
        rows=cells.members
        center=rows["source_center_cm"][:,los]
        mask=_slice_mask(center,rows["source_width_cm"][:,los],a.plane*KPC,cells.metadata)
        if np.any(mask):
            batches.append(rows[mask])
        time=cells.time_myr
    if not batches:
        raise ValueError("No cells intersect plane")
    rows=np.concatenate(batches)
    del batches
    print("Cells intersecting plane:",len(rows))
    cen=rows["source_center_cm"]/KPC
    wid=rows["source_width_cm"]/KPC
    u0,u1=cen[:,u]-.5*wid[:,u],cen[:,u]+.5*wid[:,u]
    v0,v1=cen[:,v]-.5*wid[:,v],cen[:,v]+.5*wid[:,v]
    fig,axs=plt.subplots(len(a.fov),2,figsize=(12,5*len(a.fov)),
                         constrained_layout=True,squeeze=False)
    specs=[("density_g_cm3","Density","viridis",LogNorm(a.rho_min,a.rho_max),
            r"Mass density (g cm$^{-3}$)"),
           ("temperature_K","Temperature","inferno",LogNorm(a.temp_min,a.temp_max),"Temperature (K)")]
    for j,(field,title,cmap,norm,label) in enumerate(specs):
        for i,fov in enumerate(a.fov):
            ax=axs[i,j]
            h=fov/2
            m=(u1>-h)&(u0<h)&(v1>-h)&(v0<h)
            verts=np.stack([np.column_stack((u0[m],v0[m])),
                            np.column_stack((u1[m],v0[m])),
                            np.column_stack((u1[m],v1[m])),
                            np.column_stack((u0[m],v1[m]))],axis=1)
            ax.add_collection(PolyCollection(verts,array=rows[field][m],cmap=cmap,
                              norm=norm,edgecolors="none",antialiased=False,rasterized=True))
            ax.set(xlim=(-h,h),ylim=(-h,h),aspect="equal",
                   xlabel=f"{names[u]} (kpc)",ylabel=f"{names[v]} (kpc)",
                   title=f"{title} — {fov:g} kpc")
            ax.xaxis.set_major_locator(MaxNLocator(5))
            ax.yaxis.set_major_locator(MaxNLocator(5))
        fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),ax=axs[:,j].tolist(),
                     label=label,extend="both",shrink=.9)
    fig.suptitle(f"BlackHoleWeather — t = {time:.2f} Myr\n{a.axis} = {a.plane:g} kpc")
    fig.savefig(a.out,dpi=200,bbox_inches="tight")
    plt.close(fig)
    print("Saved:",a.out)

if __name__=="__main__":
    main()
