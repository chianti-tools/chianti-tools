"""Oblique IFU moments, channel maps and finite rotated long-slit PV."""
import argparse
import numpy as np
from chianti_tools import synth
from plot_synth_channels import plot_aperture_profiles

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot")
    p.add_argument("--ion",default="O III"); p.add_argument("--wavelength",type=float,default=5008.24)
    p.add_argument("--nlevels",type=int,default=5); p.add_argument("--root")
    p.add_argument("--inclination",type=float,default=45); p.add_argument("--azimuth",type=float,default=30)
    p.add_argument("--roll",type=float,default=0); p.add_argument("--pixel-size",type=float)
    p.add_argument("--pa",type=float,default=37); p.add_argument("--slit-center",type=float,nargs=2,default=(0,0))
    p.add_argument("--slit-width",type=float,default=2); p.add_argument("--slit-length",type=float,default=40)
    p.add_argument("--slit-bins",type=int,default=100)
    p.add_argument("--vmax",type=float,default=1000); p.add_argument("--channels",type=int,default=200)
    p.add_argument("--thermal",action="store_true"); p.add_argument("--fwhm",type=float,default=0)
    p.add_argument("--cmap",default="inferno"); p.add_argument("--decades",type=float,default=3)
    p.add_argument("--plot-vmax",type=float,default=150); p.add_argument("--out",default="view")
    a=p.parse_args()
    if a.decades<=0 or a.plot_vmax<=0 or a.slit_length<=0 or a.slit_bins<1: p.error("Invalid plotting or slit limits")
    import matplotlib.pyplot as plt
    cells=synth.read_snapshot(a.snapshot)
    state=synth.plasma_state(cells,synth.Composition({"H":1,"He":.1,"O":4.9e-4}),root=a.root)
    line=synth.cie_model(state,root=a.root).line_emissivity(a.ion,a.wavelength,nlevels=a.nlevels)
    view=synth.ViewingGeometry(a.inclination,a.azimuth,a.roll)
    q=synth.view_ppv(line,np.linspace(-a.vmax,a.vmax,a.channels+1),viewing=view,pixel_size_pc=a.pixel_size,
                     thermal=a.thermal,instrumental_fwhm_kms=a.fwhm)
    m=synth.moment_maps(q,min_luminosity=q.luminosity_map.max()*10**-a.decades)
    slit=synth.slit_pv(q,np.linspace(-a.slit_length/2,a.slit_length/2,a.slit_bins+1),
                       pa_deg=a.pa,center_pc=a.slit_center,width_pc=a.slit_width)
    ch=synth.channel_map(q,-a.plot_vmax,0)
    np.savez_compressed(a.out+".npz",luminosity_cube_erg_s=q.luminosity_cube,view_basis=view.basis,
        origin_pc=view.origin_pc,horizontal_edges_pc=q.horizontal_edges_pc,vertical_edges_pc=q.vertical_edges_pc,
        velocity_edges_kms=q.velocity_edges_kms,moment0=m.moment0,moment1=m.moment1,moment2=m.moment2,
        slit_luminosity=slit.luminosity,slit_position_edges_pc=slit.position_edges_pc,
        slit_pa_deg=a.pa,slit_center_pc=a.slit_center,slit_width_pc=a.slit_width,
        channel_map=ch.luminosity_map,channel_interval_kms=[-a.plot_vmax,0],ion=q.ion,wavelength_A=q.wavelength,
        input_luminosity=q.input_luminosity,sky_luminosity=q.sky_luminosity,los_sign=q.los_sign,
        thermal=q.thermal,instrumental_fwhm_kms=q.instrumental_fwhm_kms)
    cmap=plt.get_cmap(a.cmap).copy(); cmap.set_bad(cmap(0.))
    def logrel(x):
        peak=x.max(); out=np.full(x.shape,np.nan)
        good=(x>0)&(x>=peak*10**-a.decades)
        if peak>0: out[good]=np.log10(x[good]/peak)
        return out
    fig,axs=plt.subplots(2,3,figsize=(12,8),layout="constrained")
    h,v=q.horizontal_edges_pc,q.vertical_edges_pc
    for ax,data,title,cm,kw,label in [
        (axs[0,0],logrel(m.moment0),"Moment 0",cmap,dict(vmin=-a.decades,vmax=0),"log relative luminosity"),
        (axs[0,1],m.moment1,"Moment 1","RdBu_r",{},"km/s"),
        (axs[0,2],m.moment2,"Moment 2","viridis",{},"km/s"),
        (axs[1,0],logrel(ch.luminosity_map),f"Channel −{a.plot_vmax:g} to 0 km/s",cmap,dict(vmin=-a.decades,vmax=0),"log relative luminosity")]:
        im=ax.pcolormesh(h,v,data,cmap=cm,shading="flat",**kw)
        ax.set(aspect="equal",xlabel="u (pc)",ylabel="v (pc)",title=title)
        fig.colorbar(im,ax=ax,label=label)
    th=np.deg2rad(a.pa); s=np.array([np.sin(th),np.cos(th)]); t=np.array([np.cos(th),-np.sin(th)])
    corners=np.array([a.slit_center+x*s+y*t for x,y in [(-a.slit_length/2,-a.slit_width/2),(a.slit_length/2,-a.slit_width/2),(a.slit_length/2,a.slit_width/2),(-a.slit_length/2,a.slit_width/2),(-a.slit_length/2,-a.slit_width/2)]])
    axs[0,0].plot(*corners.T,color="cyan",lw=1)
    ax=axs[1,1]; im=ax.pcolormesh(slit.position_edges_pc,q.velocity_edges_kms,logrel(slit.luminosity/np.diff(q.velocity_edges_kms)[:,None]),
                     cmap=cmap,vmin=-a.decades,vmax=0,shading="flat")
    ax.set(xlabel="Slit offset (pc)",ylabel="LOS velocity (km/s)",ylim=(-a.plot_vmax,a.plot_vmax),title=f"PV (PA {a.pa:g}°)")
    fig.colorbar(im,ax=ax,label="log relative luminosity density")
    ax=axs[1,2]; plot_aperture_profiles(ax,q.velocity_edges_kms,q.profile().luminosity,slit.luminosity.sum(axis=1))
    ax.set_xlim(-a.plot_vmax,a.plot_vmax)
    fig.suptitle(f"{a.ion} {q.wavelength:g} Å — inclination {a.inclination:g}°, azimuth {a.azimuth:g}°, roll {a.roll:g}°")
    fig.savefig(a.out+".png",dpi=150)
    print(f"L={q.total_luminosity:.7e}; spatial loss={q.spatial_lost_luminosity:.7e}; spectral loss={q.spectral_lost_luminosity:.7e} erg/s")

if __name__=="__main__": main()
