#!/usr/bin/env python3
"""Native-leaf PPV, PV, moment and velocity-channel maps; disk-backed PPV."""
import argparse
import json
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
    g.add_argument("--selected-emission-store",action="store_true",help="M11.7 selected CIE contribution; unknown power omitted, not assumed zero")
    g.add_argument("--multiline-emission-store",action="store_true",help="M11.8 shared HDF5 selected CIE store")
    p.add_argument("--line-index",type=int,help="Zero-based line in multi-line store")
    p.add_argument("--npz-cube",action="store_true",help="Also embed PPV cube in NPZ (large output; NPY remains default)")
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
    selected_meta=None
    if a.multiline_emission_store != (a.line_index is not None): p.error("--line-index is required only with --multiline-emission-store")
    if Path(a.out+".npz").exists(): p.error("NPZ output already exists")
    if a.proxy:
        if a.thermal or a.fits: p.error("Mass proxy is not a spectral line: no thermal broadening or line FITS")
        source=synth.iter_snapshot(a.source,chunk_size=a.chunk_size,allow_eager=a.allow_eager)
        evaluator=lambda c:c.mass_density
        ion,wave="mass proxy",1.
        label="Mass-weighted kinematics (not CIE)"
    elif a.selected_emission_store or a.multiline_emission_store:
        if a.multiline_emission_store:
            meta=synth.multiline_store_metadata(a.source)
            if not 0<=a.line_index<len(meta['line_provenance']): p.error('Invalid zero-based line index')
            selected_meta=dict(schema=meta['schema'],source=meta['source'],line_index=a.line_index,
                selection_provenance=meta['line_provenance'][a.line_index],selection_summary=meta['line_summaries'][a.line_index],power_semantics=meta['power_semantics'])
        else:
            selected_meta=synth.emission_store_metadata(a.source)
            if "selection_provenance" not in selected_meta: p.error("Expected M11.7 selected emission store")
        info=selected_meta["selection_provenance"]
        ion,wave=info["ion"],info["matched_wavelength_A"]
        from chianti_tools import cie
        if a.ion is not None and cie.ion_to_z_stage(a.ion)!=cie.ion_to_z_stage(ion): p.error("Ion conflicts with stored line")
        if a.wavelength is not None and not np.isclose(a.wavelength,wave,rtol=0,atol=1e-8): p.error("Use exact matched rest wavelength")
        summary=selected_meta["selection_summary"]
        if a.thermal and (summary["clipped_below"]["cells"] or summary["clipped_above"]["cells"]):
            p.error("Clipped atomic temperatures differ from hydro temperatures; thermal PPV is not qualified for clipped cells")
        if a.fits: p.error("Selected-store FITS provenance is not yet qualified; retain PPV and selection JSON")
        source=(synth.iter_multiline_contribution(a.source,a.line_index,chunk_size=a.chunk_size) if a.multiline_emission_store else synth.iter_emission_store(a.source,chunk_size=a.chunk_size,allow_selected=True))
        evaluator=None; label=f"{ion} {wave:g} A — selected CIE contribution ({info['bounds']})"
        if Path(a.out+"_selection.json").exists(): p.error("Selection metadata output already exists")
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
    if selected_meta is not None:
        with Path(a.out+"_selection.json").open("x") as f:
            json.dump(selected_meta,f,indent=2,allow_nan=False); f.write("\n")
        with (Path(a.out+"_ppv")/"selection.json").open("x") as f:
            json.dump(selected_meta,f,indent=2,allow_nan=False); f.write("\n")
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
    # Numeric products are independent of the rendered figures. Preserve the
    # native disk cube; only duplicate it into compressed NPZ on explicit request.
    from chianti_tools.synth.multiline_products import _save_npz
    unit='g' if a.proxy else 'erg s^-1'
    extra={'luminosity_cube':q.luminosity_cube} if a.npz_cube else {}
    _save_npz(a.out+".npz",label=label,ion=ion,wavelength_A=wave,los_axis=q.los_axis,los_sign=q.los_sign,
        horizontal_edges_cm=q.horizontal_edges_cm,vertical_edges_cm=q.vertical_edges_cm,velocity_edges_kms=q.velocity_edges_kms,
        moment0=mm.moment0,moment1_kms=mm.moment1,moment2_kms=mm.moment2,
        channel_edges_kms=edges,channel_maps=np.stack(maps),pv_position_edges_cm=pv.position_edges_cm,pv_luminosity=pv.luminosity,
        profile_luminosity=profile.luminosity,profile_density=profile.luminosity_density,slit_profile_density=slit_profile,
        input_luminosity=q.input_luminosity,total_luminosity=q.total_luminosity,spatial_lost_luminosity=q.spatial_lost_luminosity,
        spectral_lost_luminosity=q.spectral_lost_luminosity,power_unit=unit,profile_density_unit=unit+' (km s^-1)^-1',
        metadata_json=json.dumps(dict(label=label,power_unit=unit,selection=selected_meta,thermal=q.thermal,instrumental_fwhm_kms=q.instrumental_fwhm_kms,
            slit_width_pc=a.slit_width_kpc*1000,ppv_directory=Path(a.out+"_ppv").name),allow_nan=False),**extra)
    if a.fits: synth.write_fits(q,a.out+"_IFU.fits",spectral_axis=a.spectral_axis)
if __name__=="__main__": main()
