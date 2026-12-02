"""Velocity channel mosaic and aperture profiles from an existing PPV NPZ."""
import argparse
from types import SimpleNamespace
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

def plot_aperture_profiles(ax, edges, field, slit):
    """Compare shapes, separately peak-normalized; annotate actual slit fraction."""
    widths=np.diff(edges)
    f=np.asarray(field)/widths
    s=np.asarray(slit)/widths
    ax.stairs(f/f.max() if f.max()>0 else f,edges,color="tab:blue",label="Full IFU field")
    ax.stairs(s/s.max() if s.max()>0 else s,edges,color="tab:orange",ls="--",label="Slit (PV integral)")
    ratio=100*sum(slit)/sum(field) if sum(field)>0 else 0.
    ax.set(xlabel="LOS velocity (km/s)",ylabel="Peak-normalized luminosity density",
           title=f"Aperture profiles (slit: {ratio:.2f}% of total)",ylim=(0,1.07))
    ax.legend(loc="best",fontsize="small")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("npz",help="NPZ from synth_view.py or synth_velocity.py")
    p.add_argument("--vmin",type=float,default=-120)
    p.add_argument("--vmax",type=float,default=120)
    p.add_argument("--dv",type=float,default=20,help="Channel width (km/s)")
    p.add_argument("--columns",type=int,default=4)
    p.add_argument("--cmap",default="inferno")
    p.add_argument("--decades",type=float,default=3)
    p.add_argument("--sky-limit",type=float,help="Symmetric plot-only sky limit in pc")
    p.add_argument("--no-contour",action="store_true")
    p.add_argument("--profile-out",help="Optional PNG comparing full IFU and saved slit spectra")
    p.add_argument("--out",default="velocity_channels.png")
    p.add_argument("--maps-out",help="Optional NPZ of integrated velocity channel maps")
    a=p.parse_args()
    if not np.all(np.isfinite([a.vmin,a.vmax,a.dv,a.decades])) or a.dv<=0 or a.vmax<=a.vmin or a.decades<=0 or a.columns<1:
        p.error("Invalid velocity interval, channel width, contrast or columns")
    if a.sky_limit is not None and (not np.isfinite(a.sky_limit) or a.sky_limit<=0): p.error("Invalid sky limit")
    n=(a.vmax-a.vmin)/a.dv
    if not np.isclose(n,round(n),rtol=0,atol=1e-8) or not 1<=round(n)<=100:
        p.error("Velocity span must be an integer number of channels (1–100)")
    bins=np.linspace(a.vmin,a.vmax,round(n)+1)
    with np.load(a.npz,allow_pickle=False) as d:
        cube=d["luminosity_cube_erg_s"]; e=d["velocity_edges_kms"]
        h=d["horizontal_edges_pc"] if "horizontal_edges_pc" in d else d["horizontal_edges_cm"]/PC
        v=d["vertical_edges_pc"] if "vertical_edges_pc" in d else d["vertical_edges_cm"]/PC
        ion=str(d["ion"]); wavelength=float(d["wavelength_A"])
        sl=d["slit_luminosity"].sum(axis=1) if "slit_luminosity" in d else None
        ha=str(d["horizontal_axis"]) if "horizontal_axis" in d else "u"
        va=str(d["vertical_axis"]) if "vertical_axis" in d else "v"
    if bins[0]<e[0] or bins[-1]>e[-1]: p.error("Requested interval outside PPV velocity coverage")
    if cube.shape!=(len(e)-1,len(v)-1,len(h)-1): p.error("PPV and edge dimensions disagree")
    q=SimpleNamespace(luminosity_cube=cube,velocity_edges_kms=e)
    maps=np.stack([synth.channel_map(q,lo,hi).luminosity_map for lo,hi in zip(bins[:-1],bins[1:])])
    ref=synth.channel_map(q,bins[0],bins[-1]).luminosity_map
    np.testing.assert_allclose(maps.sum(axis=0),ref,rtol=1e-12,atol=0)
    if a.maps_out:
        np.savez_compressed(a.maps_out,channel_maps_erg_s=maps,channel_edges_kms=bins,
            horizontal_edges_pc=h,vertical_edges_pc=v,ion=ion,wavelength_A=wavelength)
    import matplotlib.pyplot as plt
    import math
    rows=math.ceil(len(maps)/a.columns)
    fig,axs=plt.subplots(rows,a.columns,figsize=(2.8*a.columns,2.8*rows+0.5),
                         squeeze=False,layout="constrained",sharex=True,sharey=True)
    cmap=plt.get_cmap(a.cmap).copy(); cmap.set_bad(cmap(0.))
    peak=maps.max()
    if peak<=0: p.error("No positive luminosity in requested velocity channels")
    m0=cube.sum(axis=0); hc=(h[:-1]+h[1:])/2; vc=(v[:-1]+v[1:])/2
    for k,ax in enumerate(axs.flat):
        if k>=len(maps): ax.set_visible(False); continue
        x=maps[k]
        img=np.full(x.shape,np.nan); mask=(x>0)&(x>=peak*10.**(-a.decades))
        img[mask]=np.log10(x[mask]/peak)
        im=ax.pcolormesh(h,v,img,shading="flat",cmap=cmap,vmin=-a.decades,vmax=0,rasterized=True)
        ax.set_facecolor(cmap(0.)); ax.set_aspect("equal")
        if not a.no_contour and m0.max()>0:
            ax.contour(hc,vc,m0,levels=[.1*m0.max()],colors=["#888888"],linewidths=.7)
        ax.set_title(f"{(bins[k]+bins[k+1])/2:+g} km/s",fontsize=11)
        if k%a.columns==0: ax.set_ylabel(f"{va} (pc)")
        if k//a.columns==rows-1: ax.set_xlabel(f"{ha} (pc)")
        if a.sky_limit: ax.set(xlim=(-a.sky_limit,a.sky_limit),ylim=(-a.sky_limit,a.sky_limit))
    fig.colorbar(im,ax=[ax for ax in axs.flat if ax.get_visible()],
                 label="log10(channel luminosity / common peak)",shrink=.82)
    el,stage=ion.split("_")
    roman=""; num=int(stage)
    for val,sym in [(10,"X"),(9,"IX"),(5,"V"),(4,"IV"),(1,"I")]:
        count,num=divmod(num,val); roman+=sym*count
    fig.suptitle(f"{el.capitalize()} {roman} {wavelength:g} Å — velocity channels (Δv = {a.dv:g} km/s)\n"
                 +"Shared logarithmic scale"+("; contour: 10% of integrated-map peak" if not a.no_contour else ""))
    fig.savefig(a.out,dpi=180); plt.close(fig)
    if a.profile_out:
        if sl is None: p.error("No stored slit luminosity in NPZ; use synth_view.py to export a slit")
        fig,ax=plt.subplots(figsize=(7,4.5),layout="constrained")
        plot_aperture_profiles(ax,e,cube.sum(axis=(1,2)),sl)
        ax.set_xlim(a.vmin,a.vmax)
        fig.savefig(a.profile_out,dpi=180);plt.close(fig)
    print(f"Channel partition luminosity: {maps.sum():.7e} erg/s; full cube: {cube.sum():.7e} erg/s")

if __name__=="__main__": main()
