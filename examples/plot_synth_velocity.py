"""Plot a saved PPV cube without rerunning CHIANTI or reading a simulation."""
import argparse
import numpy as np
from chianti_tools.synth import PPVCube

def add_plot_options(parser):
    parser.add_argument("--cmap",default="inferno",help="Matplotlib colormap")
    parser.add_argument("--decades",type=float,default=3.,help="Log display range below PV peak")
    parser.add_argument("--plot-vmax",type=float,help="Symmetric displayed velocity limit (km/s); default auto")
    parser.add_argument("--absolute",action="store_true",help="Display absolute log luminosity instead of log relative to peak")

def _ion_label(ion):
    element,stage=ion.split("_")
    number=int(stage)
    roman=""
    for n,symbol in ((10,"X"),(9,"IX"),(5,"V"),(4,"IV"),(1,"I")):
        count,number=divmod(number,n)
        roman+=symbol*count
    return f"{element.capitalize()} {roman}"

def plot_velocity(q, slit, output, *, cmap="inferno", decades=3., plot_vmax=None, absolute=False):
    """Plot a profile and PV spectrum; masking affects display only."""
    import matplotlib.pyplot as plt
    if not np.isfinite(decades) or decades<=0:
        raise ValueError("decades must be finite and positive")
    if plot_vmax is not None and (not np.isfinite(plot_vmax) or plot_vmax<=0):
        raise ValueError("plot_vmax must be finite and positive")
    profile=q.profile()
    edges=q.velocity_edges_kms
    data=slit.luminosity/np.diff(edges)[:,None]
    peak=float(data.max())
    mask=(data>0)&(data>=peak*10.**(-decades))
    log=np.full(data.shape,np.nan)
    if peak>0:
        log[mask]=np.log10(data[mask])-np.log10(peak)
    offset=np.log10(peak) if absolute and peak>0 else 0.
    log+=offset
    if plot_vmax is None:
        # Include visible PV emission and significant integrated-profile channels.
        significant=np.any(mask,axis=1)
        pd=profile.luminosity_density
        significant|=(pd>0)&(pd>=pd.max()*10.**(-decades))
        if significant.any() and edges[0]<0<edges[-1]:
            ii=np.flatnonzero(significant)
            extent=max(abs(edges[ii[0]]),abs(edges[ii[-1]+1]))
            plot_vmax=min(max(abs(edges[0]),abs(edges[-1])),1.2*extent)
    fig,ax=plt.subplots(1,2,figsize=(11,4.8),layout="constrained",gridspec_kw={"width_ratios":[1,1.35]})
    ax[0].stairs(profile.luminosity_density,edges,color="#285e8b",linewidth=1.3)
    ax[0].set(xlabel="LOS velocity (km/s)",ylabel="Luminosity (erg/s per km/s)",title="Integrated line profile")
    ax[0].set_ylim(bottom=0)
    palette=plt.get_cmap(cmap).copy(); palette.set_bad(palette(0.))
    im=ax[1].pcolormesh(slit.position_edges_pc,edges,log,shading="flat",cmap=palette,
                       vmin=offset-decades,vmax=offset,rasterized=True)
    ax[1].set(xlabel=f"{slit.position_axis} (pc)",ylabel="LOS velocity (km/s)",title="Position–velocity diagram")
    ax[1].set_facecolor(palette(0.))
    ax[1].axhline(0,color="white" if sum(palette(0.)[:3])<1.5 else "black",
                  lw=.6,ls=":",alpha=.55)
    if plot_vmax is not None:
        ax[0].set_xlim(-plot_vmax,plot_vmax)
        ax[1].set_ylim(-plot_vmax,plot_vmax)
    else:
        ax[0].set_xlim(edges[0],edges[-1]); ax[1].set_ylim(edges[0],edges[-1])
    label="log10 luminosity (erg/s per km/s per position bin)" if absolute else r"$\log_{10}(L_v/L_{v,\mathrm{peak}})$"
    fig.colorbar(im,ax=ax[1],label=label)
    slit_text="full width" if slit.slit_width_pc is None else f"{slit.slit_width_pc:g} pc slit, center {slit.slit_center_pc:g} pc"
    fig.suptitle(f"{_ion_label(q.ion)}  {q.wavelength:g} Å  |  LOS {q.los_axis}, {slit_text}")
    fig.savefig(output,dpi=180)
    plt.close(fig)

def load_cube(path):
    with np.load(path,allow_pickle=False) as d:
        h=d["horizontal_edges_cm"]; v=d["vertical_edges_cm"]
        return PPVCube(str(d["ion"]),float(d["wavelength_A"]),str(d["los_axis"]),
            str(d["horizontal_axis"]),str(d["vertical_axis"]),h,v,d["velocity_edges_kms"],
            float((h[1]-h[0])*(v[1]-v[0])),d["luminosity_cube_erg_s"],
            float(d["input_luminosity"]),int(d["los_sign"]),bool(d["thermal"]),
            float(d["instrumental_fwhm_kms"]))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("npz")
    p.add_argument("--along",choices=list("xyz"))
    p.add_argument("--slit-center",type=float,default=0.)
    p.add_argument("--slit-width",type=float,default=2.)
    p.add_argument("--out",default="velocity_plot.png")
    add_plot_options(p)
    a=p.parse_args()
    q=load_cube(a.npz)
    slit=q.pv(along=a.along,slit_center_pc=a.slit_center,slit_width_pc=a.slit_width)
    plot_velocity(q,slit,a.out,cmap=a.cmap,decades=a.decades,plot_vmax=a.plot_vmax,absolute=a.absolute)

if __name__=="__main__":
    main()
