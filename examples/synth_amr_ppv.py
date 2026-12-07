#!/usr/bin/env python3
"""Native-leaf PPV, PV, moment and velocity-channel maps; disk-backed PPV."""
import argparse
import json
from pathlib import Path
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from chianti_tools.synth.plotting import plot_ppv_arrays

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
    p.add_argument('--backend',choices=['python','cpp'],default='python'); p.add_argument('--threads',type=int,default=1)
    p.add_argument('--moment-min-fraction',type=float,default=1e-3,help='Display-only fraction of peak Moment 0; zero disables relative cut')
    p.add_argument('--moment-min-power',type=float,default=0.,help='Display-only absolute Moment 0 threshold in g (proxy) or erg/s')
    p.add_argument('--zero-color',default='black'); p.add_argument('--invalid-color',default='lightgray')
    p.add_argument('--ion-labels',choices=['pretty','internal'],default='pretty')
    p.add_argument('--dpi',type=int,default=300); p.add_argument('--formats',nargs='+',choices=['png','pdf','eps'],default=['png'])
    p.add_argument("--fits",action="store_true")
    p.add_argument("--spectral-axis",choices=["velocity","wavelength","energy"],default="velocity")
    p.add_argument("--out",required=True)
    a=p.parse_args()
    if min(a.fov_kpc,a.bins,a.vmax,a.channels,a.slit_width_kpc,a.decades)<=0 or (a.depth_kpc is not None and a.depth_kpc<=0):
        p.error("Positive FOV, depth, bins, velocities, channels, slit width and decades required")
    plotv=a.vmax if a.plot_vmax is None else a.plot_vmax
    if not 0<plotv<=a.vmax: p.error("plot-vmax must be in (0,vmax]")
    if not np.isfinite([a.moment_min_fraction,a.moment_min_power]).all() or not 0<=a.moment_min_fraction<=1 or a.moment_min_power<0: p.error('Invalid moment threshold')
    if a.dpi<1: p.error('dpi must be positive')
    if any(Path(a.out+suffix+'.'+fmt).exists() for suffix in ('','_channels') for fmt in a.formats): p.error('Plot output already exists')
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
        thermal=a.thermal,instrumental_fwhm_kms=a.fwhm,chunk_size=a.chunk_size,output_dir=a.out+"_ppv",backend=a.backend,threads=a.threads)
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
    edges=np.linspace(-plotv,plotv,10)
    maps=[synth.channel_map(q,x,y).luminosity_map for x,y in zip(edges[:-1],edges[1:])]
    blue=synth.channel_map(q,-plotv,0).luminosity_map
    # Numeric products are independent of the rendered figures. Preserve the
    # native disk cube; only duplicate it into compressed NPZ on explicit request.
    from chianti_tools.synth.multiline_products import _save_npz
    unit='g' if a.proxy else 'erg s^-1'
    extra={'luminosity_cube':q.luminosity_cube} if a.npz_cube else {}
    _save_npz(a.out+".npz",label=label,ion=ion,wavelength_A=wave,los_axis=q.los_axis,los_sign=q.los_sign,
        horizontal_edges_cm=q.horizontal_edges_cm,vertical_edges_cm=q.vertical_edges_cm,velocity_edges_kms=q.velocity_edges_kms,
        moment0=mm.moment0,moment1_kms=mm.moment1,moment2_kms=mm.moment2,
        channel_edges_kms=edges,channel_maps=np.stack(maps),blue_channel=blue,blue_channel_bounds_kms=np.array([-plotv,0.]),pv_position_edges_cm=pv.position_edges_cm,pv_luminosity=pv.luminosity,
        profile_luminosity=profile.luminosity,profile_density=profile.luminosity_density,slit_profile_density=slit_profile,
        input_luminosity=q.input_luminosity,total_luminosity=q.total_luminosity,spatial_lost_luminosity=q.spatial_lost_luminosity,
        spectral_lost_luminosity=q.spectral_lost_luminosity,power_unit=unit,profile_density_unit=unit+' (km s^-1)^-1',
        metadata_json=json.dumps(dict(label=label,power_unit=unit,selection=selected_meta,thermal=q.thermal,instrumental_fwhm_kms=q.instrumental_fwhm_kms,
            slit_width_pc=a.slit_width_kpc*1000,ppv_directory=Path(a.out+"_ppv").name,deposition=q.deposition,
            display=dict(moment_min_fraction=a.moment_min_fraction,moment_min_power=a.moment_min_power,zero_color=a.zero_color,invalid_color=a.invalid_color,ion_labels=a.ion_labels,cmap=a.cmap,decades=a.decades,dpi=a.dpi)),allow_nan=False),**extra)
    with np.load(a.out+".npz",allow_pickle=False) as data:
        plot_ppv_arrays(data,a.out,cmap=a.cmap,decades=a.decades,moment_min_fraction=a.moment_min_fraction,moment_min_power=a.moment_min_power,zero_color=a.zero_color,invalid_color=a.invalid_color,ion_labels=a.ion_labels,dpi=a.dpi,formats=a.formats)
    if a.fits: synth.write_fits(q,a.out+"_IFU.fits",spectral_axis=a.spectral_axis)
if __name__=="__main__": main()
