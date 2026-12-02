"""Apply an instrumental response to a saved PPV NPZ; retain intrinsic input."""
import argparse
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("npz")
    p.add_argument("--distance-pc",type=float,required=True)
    p.add_argument("--psf-arcsec",type=float,default=0.)
    p.add_argument("--pixel-arcsec",type=float)
    lsf=p.add_mutually_exclusive_group()
    lsf.add_argument("--resolving-power",type=float)
    lsf.add_argument("--lsf-kms",type=float)
    p.add_argument("--allow-additional-lsf",action="store_true")
    p.add_argument("--vmax",type=float)
    p.add_argument("--channels",type=int,default=100)
    p.add_argument("--exposure",type=float)
    p.add_argument("--area-cm2",type=float,default=10000.)
    p.add_argument("--throughput",type=float,default=.3)
    p.add_argument("--background-e",type=float,default=0.)
    p.add_argument("--read-noise-e",type=float,default=0.)
    p.add_argument("--seed",type=int,default=42)
    p.add_argument("--cmap",default="inferno");p.add_argument("--decades",type=float,default=3.)
    p.add_argument("--plot-vmax",type=float,default=150.)
    p.add_argument("--out",default="instrument")
    a=p.parse_args()
    if a.channels<1 or a.decades<=0 or a.plot_vmax<=0 or (a.vmax is not None and a.vmax<=0): p.error("Invalid plot or velocity limits")
    with np.load(a.npz,allow_pickle=False) as z:
        h=z["horizontal_edges_pc"] if "horizontal_edges_pc" in z else z["horizontal_edges_cm"]/PC
        v=z["vertical_edges_pc"] if "vertical_edges_pc" in z else z["vertical_edges_cm"]/PC
        e=z["velocity_edges_kms"]; cube=z["luminosity_cube_erg_s"]
        meta={k:z[k] for k in ("view_basis","origin_pc") if k in z}
        axis=str(z["los_axis"]) if "los_axis" in z else "view"
        ha=str(z["horizontal_axis"]) if "horizontal_axis" in z else "u"
        va=str(z["vertical_axis"]) if "vertical_axis" in z else "v"
        q=synth.PPVCube(str(z["ion"]),float(z["wavelength_A"]),axis,ha,va,h*PC,v*PC,e,
            float((h[1]-h[0])*(v[1]-v[0])*PC**2),cube,float(z["input_luminosity"]),
            int(z["los_sign"]),bool(z["thermal"]),float(z["instrumental_fwhm_kms"]))
    o=synth.observe(q,distance_pc=a.distance_pc,psf_fwhm_arcsec=a.psf_arcsec,
        pixel_scale_arcsec=a.pixel_arcsec,resolving_power=a.resolving_power,lsf_fwhm_kms=a.lsf_kms,
        velocity_edges_kms=None if a.vmax is None else np.linspace(-a.vmax,a.vmax,a.channels+1),
        allow_additional_lsf=a.allow_additional_lsf)
    r=o.cube
    payload=dict(luminosity_cube_erg_s=r.luminosity_cube,horizontal_edges_pc=r.horizontal_edges_pc,
      vertical_edges_pc=r.vertical_edges_pc,velocity_edges_kms=r.velocity_edges_kms,ion=r.ion,
      wavelength_A=r.wavelength,los_axis=r.los_axis,horizontal_axis=r.horizontal_axis,vertical_axis=r.vertical_axis,
      input_luminosity=r.input_luminosity,los_sign=r.los_sign,thermal=r.thermal,
      instrumental_fwhm_kms=r.instrumental_fwhm_kms,source_instrumental_fwhm_kms=o.source_instrumental_fwhm_kms,
      distance_pc=a.distance_pc,psf_fwhm_pc=o.psf_fwhm_pc,lsf_fwhm_kms=o.lsf_fwhm_kms,
      spatial_lost_luminosity=o.spatial_lost_luminosity,spectral_lost_luminosity=o.spectral_lost_luminosity,
      angular_horizontal_edges_arcsec=o.horizontal_edges_arcsec,angular_vertical_edges_arcsec=o.vertical_edges_arcsec,
      **meta)
    if a.exposure is not None:
        counts=synth.detector_counts(o,exposure_s=a.exposure,collecting_area_cm2=a.area_cm2,
            throughput=a.throughput,background_e=a.background_e,read_noise_e=a.read_noise_e,sample=True,seed=a.seed)
        payload.update(expected_source_e=counts.expected_source,expected_background_e=counts.expected_background,
          detector_electrons=counts.electrons,exposure_s=a.exposure,collecting_area_cm2=a.area_cm2,
          throughput=a.throughput,read_noise_e=a.read_noise_e,seed=a.seed)
    np.savez_compressed(a.out+".npz",**payload)
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,3,figsize=(12,4),layout="constrained")
    cmap=plt.get_cmap(a.cmap).copy(); cmap.set_bad(cmap(0.))
    from chianti_tools.synth.projection import _ARCSEC_PER_RAD
    conv=_ARCSEC_PER_RAD/a.distance_pc
    # Compare surface brightness, not per-pixel luminosity on unequal grids.
    values=[x.luminosity_map/x.pixel_area_cm2/(4*np.pi) for x in (q,r)]
    peak=max(x.max() for x in values)
    for ax,x,data,title in zip(axs[:2],(q,r),values,("Input PPV","Instrument response")):
        img=np.full(data.shape,np.nan)
        good=(data>0)&(data>=peak*10**(-a.decades))
        if peak>0: img[good]=np.log10(data[good]/peak)
        im=ax.pcolormesh(x.horizontal_edges_pc*conv,x.vertical_edges_pc*conv,img,
                        cmap=cmap,vmin=-a.decades,vmax=0,shading="flat")
        ax.set(aspect="equal",xlabel="Sky offset (arcsec)",ylabel="Sky offset (arcsec)",title=title)
    fig.colorbar(im,ax=axs[:2],label="log10(surface brightness / common peak)")
    for x,label in ((q,"Input"),(r,"Observed")):
        axs[2].stairs(x.profile().luminosity_density,x.velocity_edges_kms,label=label)
    axs[2].set(xlabel="LOS velocity (km/s)",ylabel="erg/s per km/s",xlim=(-a.plot_vmax,a.plot_vmax),title="Integrated profile");axs[2].legend()
    fig.savefig(a.out+".png",dpi=180);plt.close(fig)
    print(f"Input {o.source_luminosity:.7e}; observed {r.total_luminosity:.7e}; spatial loss {o.spatial_lost_luminosity:.7e}; spectral loss {o.spectral_lost_luminosity:.7e} erg/s")
if __name__=="__main__":main()
