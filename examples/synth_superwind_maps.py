"""Reproduce the three-code, three-line comparison from M10.4 NPZ maps."""
import argparse
from pathlib import Path
import numpy as np

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("maps_dir",type=Path,help="Directory from qualify_projection.py --maps-dir")
    p.add_argument("--axis",choices=list("xyz"),default="z")
    p.add_argument("--time-myr",type=float,default=.1)
    p.add_argument("--decades",type=float,default=5.)
    p.add_argument("--out",default="superwind_maps.png")
    a=p.parse_args()
    if not np.isfinite(a.decades) or a.decades<=0:
        p.error("--decades must be finite and positive")
    import matplotlib.pyplot as plt
    from chianti_tools.synth.readers._common import PC
    from chianti_tools.synth.projection import _ARCSEC_PER_RAD
    codes=(("athenapp","Athena++"),("athenak","AthenaK"),("athenapk","AthenaPK"))
    lines=(("o_3",5008.24,"[O III]"),("o_6",1031.93,"O VI"),("o_7",21.602,"O VII"))
    fig,axs=plt.subplots(3,3,figsize=(10,10),layout="constrained")
    cmap=plt.get_cmap("magma").copy(); cmap.set_bad("black")
    for i,(ion,wave,label) in enumerate(lines):
        items=[]
        for code,_ in codes:
            with np.load(a.maps_dir/f"{code}_{ion}_{wave:g}_{a.axis}.npz") as d:
                sb=d["surface_brightness_erg_cm2_s_sr"]/_ARCSEC_PER_RAD**2
                log=np.full(sb.shape,np.nan); mask=sb>0
                log[mask]=np.log10(sb[mask])
                items.append((log,d["horizontal_edges_cm"]/PC,d["vertical_edges_cm"]/PC,
                              str(d["horizontal_axis"]),str(d["vertical_axis"])))
        peak=max(np.nanmax(x[0]) for x in items)
        if not np.isfinite(peak): raise ValueError(f"No positive brightness for {ion}")
        for j,(log,h,v,ha,va) in enumerate(items):
            ax=axs[i,j]
            im=ax.pcolormesh(h,v,log,cmap=cmap,vmin=peak-a.decades,vmax=peak,shading="flat")
            ax.set_aspect("equal")
            if i==0: ax.set_title(codes[j][1])
            if i==2: ax.set_xlabel(f"{ha} (pc)")
            if j==0: ax.set_ylabel(f"{label} {wave:g} Å\n{va} (pc)")
        fig.colorbar(im,ax=axs[i,:],label="log surface brightness\n(erg cm$^{-2}$ s$^{-1}$ arcsec$^{-2}$)")
    fig.suptitle(f"Superwind CIE emission maps — LOS {a.axis}, t = {a.time_myr:g} Myr\n"
                 f"Common color scale per line; {a.decades:g}-decade display range")
    fig.savefig(a.out,dpi=150)
if __name__=="__main__":
    main()
