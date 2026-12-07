#!/usr/bin/env python3
"""Native-leaf PPV, PV, moment and velocity-channel maps; disk-backed PPV."""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--proxy",action="store_true",help="Mass-weighted kinematics; not CIE")
    g.add_argument("--emission-store",action="store_true",help="M11.5 HDF5 intrinsic emissivity store")
    p.add_argument("--ion"); p.add_argument("--wavelength",type=float)
    p.add_argument("--axis",choices=list("xyz"),default="y")
    p.add_argument("--los-sign",type=int,choices=[-1,1],default=1)
    p.add_argument("--fov-kpc",type=float,default=20)
    p.add_argument("--depth-kpc",type=float)
    p.add_argument("--bins",type=int,default=256)
    p.add_argument("--vmax",type=float,default=1000)
    p.add_argument("--channels",type=int,default=100)
    p.add_argument("--thermal",action="store_true")
    p.add_argument("--fwhm",type=float,default=0)
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--allow-eager",action="store_true")
    p.add_argument("--slit-width-kpc",type=float,default=1)
    p.add_argument("--plot-vmax",type=float)
    p.add_argument("--cmap",default="inferno")
    p.add_argument("--decades",type=float,default=3)
    p.add_argument("--fits",action="store_true")
    p.add_argument("--spectral-axis",choices=["velocity","wavelength","energy"],default="velocity")
    p.add_argument("--out",required=True)
    a=p.parse_args()
    if min(a.fov_kpc,a.bins,a.vmax,a.channels,a.slit_width_kpc,a.decades)<=0 or (a.depth_kpc is not None and a.depth_kpc<=0):
        p.error("Positive FOV, depth, bins, velocities, channels, slit width and decades required")
    plotv=a.vmax if a.plot_vmax is None else a.plot_vmax
    if not 0<plotv<=a.vmax: p.error("plot-vmax must be in (0,vmax]")
    if a.proxy:
        if a.thermal or a.fits: p.error("Mass proxy is not a spectral line: no thermal broadening or line FITS")
        source=synth.iter_snapshot(a.source,chunk_size=a.chunk_size,allow_eager=a.allow_eager)
        evaluator=lambda c:c.mass_density
        ion,wave="mass proxy",1.
        label="Mass-weighted kinematics (not CIE)"
    else:
        if a.ion is None or a.wavelength is None: p.error("Supply actual ion and matched rest wavelength")
        source=synth.iter_emission_store(a.source,chunk_size=a.chunk_size)
        evaluator=None; ion,wave=a.ion,a.wavelength
        label=f"{ion} {wave:g} A"
    he=np.linspace(-a.fov_kpc/2,a.fov_kpc/2,a.bins+1)*1000*PC
    depth=None if a.depth_kpc is None else np.array([-1,1])*a.depth_kpc/2*1000*PC
    vel=np.linspace(-a.vmax,a.vmax,a.channels+1)
    q=synth.ppv_amr(source,vel,evaluator,ion=ion,wavelength=wave,axis=a.axis,
        horizontal_edges_cm=he,vertical_edges_cm=he,depth_cm=depth,los_sign=a.los_sign,
        thermal=a.thermal,instrumental_fwhm_kms=a.fwhm,chunk_size=a.chunk_size,output_dir=a.out+"_ppv")
    mm=synth.moment_maps(q)
    pv=q.pv(slit_center_pc=0,slit_width_pc=a.slit_width_kpc*1000)
    profile=q.profile()
    slit_profile=pv.luminosity.sum(axis=1)/np.diff(vel)
    print(f"Input={q.input_luminosity:.8e}, retained={q.total_luminosity:.8e}, spatial loss={q.spatial_lost_luminosity:.8e}, spectral loss={q.spectral_lost_luminosity:.8e}")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    def norm(data,peak=None):
        peak=float(np.max(data)) if peak is None else peak
        return LogNorm(vmin=peak*10**(-a.decades),vmax=peak) if peak>0 else None
    def logimage(ax,x,y,z,peak=None):
        return ax.pcolormesh(x,y,np.ma.masked_less_equal(z,0),cmap=a.cmap,norm=norm(z,peak),shading="flat")
    kpc=he/(1000*PC)
    fig,axs=plt.subplots(2,3,figsize=(13,8),layout="constrained")
    fig.suptitle(label+f" — LOS {a.axis}")
    for ax,z,name in zip(axs[0],[mm.moment0,mm.moment1,mm.moment2],["Moment 0","Moment 1 (km/s)","Moment 2 (km/s)"]):
        im=logimage(ax,kpc,kpc,z) if name=="Moment 0" else ax.pcolormesh(kpc,kpc,z,cmap="RdBu_r" if name.startswith("Moment 1") else "viridis")
        ax.set(title=name,xlabel=q.horizontal_axis+" (kpc)",ylabel=q.vertical_axis+" (kpc)",aspect="equal")
        fig.colorbar(im,ax=ax)
    z=synth.channel_map(q,-plotv,0).luminosity_map
    im=logimage(axs[1,0],kpc,kpc,z); fig.colorbar(im,ax=axs[1,0])
    axs[1,0].set(title=f"Channel {-plotv:g} to 0 km/s",xlabel=q.horizontal_axis+" (kpc)",ylabel=q.vertical_axis+" (kpc)",aspect="equal")
    im=logimage(axs[1,1],pv.position_edges_pc/1000,vel,pv.luminosity/np.diff(vel)[:,None])
    axs[1,1].set(title=f"PV slit width {a.slit_width_kpc:g} kpc",xlabel="Slit position (kpc)",ylabel="LOS velocity (km/s)",ylim=(-plotv,plotv))
    fig.colorbar(im,ax=axs[1,1])
    for arr,name in ((profile.luminosity_density,"Full IFU"),(slit_profile,"Slit")):
        axs[1,2].stairs(arr/arr.max() if arr.max()>0 else arr,vel,label=name)
    axs[1,2].set(title="Aperture profiles",xlabel="LOS velocity (km/s)",ylabel="Peak-normalized density",xlim=(-plotv,plotv)); axs[1,2].legend()
    fig.savefig(a.out+".png",dpi=180); plt.close(fig)
    edges=np.linspace(-plotv,plotv,10)
    maps=[synth.channel_map(q,x,y).luminosity_map for x,y in zip(edges[:-1],edges[1:])]
    peak=max(float(z.max()) for z in maps)
    fig,axs=plt.subplots(3,3,figsize=(10,10),layout="constrained")
    fig.suptitle(label+" — velocity channels")
    for ax,z,x,y in zip(axs.flat,maps,edges[:-1],edges[1:]):
        im=logimage(ax,kpc,kpc,z,peak)
        ax.set(title=f"{x:g} to {y:g} km/s",xlabel=q.horizontal_axis+" (kpc)",ylabel=q.vertical_axis+" (kpc)",aspect="equal")
    fig.colorbar(im,ax=axs.ravel().tolist(),label="Integrated mass (g)" if a.proxy else "Luminosity (erg/s)")
    fig.savefig(a.out+"_channels.png",dpi=180); plt.close(fig)
    if a.fits: synth.write_fits(q,a.out+"_IFU.fits",spectral_axis=a.spectral_axis)
if __name__=="__main__": main()
