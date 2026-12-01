"""Create an integrated line profile, long-slit PV diagram and PPV NPZ."""
import argparse
import numpy as np
from chianti_tools import synth
from plot_synth_velocity import add_plot_options, plot_velocity

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot")
    p.add_argument("--ion",default="O III")
    p.add_argument("--wavelength",type=float,default=5008.24)
    p.add_argument("--nlevels",type=int,default=5)
    p.add_argument("--axis",choices=list("xyz"),default="z")
    p.add_argument("--vmax",type=float,default=1000.)
    p.add_argument("--channels",type=int,default=200)
    p.add_argument("--thermal",action="store_true")
    p.add_argument("--fwhm",type=float,default=0.)
    p.add_argument("--slit-center",type=float,default=0.)
    p.add_argument("--slit-width",type=float,default=2.)
    p.add_argument("--root")
    p.add_argument("--out",default="velocity")
    add_plot_options(p)
    a=p.parse_args()
    cells=synth.read_snapshot(a.snapshot)
    comp=synth.Composition({"H":1,"He":.1,"O":4.9e-4},source="Illustrative H/He/O mixture")
    state=synth.plasma_state(cells,comp,root=a.root)
    line=synth.cie_model(state,root=a.root).line_emissivity(a.ion,a.wavelength,nlevels=a.nlevels)
    q=synth.ppv(line,np.linspace(-a.vmax,a.vmax,a.channels+1),axis=a.axis,thermal=a.thermal,
                instrumental_fwhm_kms=a.fwhm)
    slit=q.pv(slit_center_pc=a.slit_center,slit_width_pc=a.slit_width)
    np.savez_compressed(a.out+".npz",luminosity_cube_erg_s=q.luminosity_cube,
                        velocity_edges_kms=q.velocity_edges_kms,horizontal_edges_cm=q.horizontal_edges_cm,
                        vertical_edges_cm=q.vertical_edges_cm,los_axis=q.los_axis,
                        horizontal_axis=q.horizontal_axis,vertical_axis=q.vertical_axis,
                        wavelength_A=q.wavelength,ion=q.ion,los_sign=q.los_sign,
                        thermal=q.thermal,instrumental_fwhm_kms=q.instrumental_fwhm_kms,
                        input_luminosity=q.input_luminosity,lost_luminosity=q.lost_luminosity)
    plot_velocity(q,slit,a.out+".png",cmap=a.cmap,decades=a.decades,
                  plot_vmax=a.plot_vmax,absolute=a.absolute)
    print(f"Input luminosity {q.input_luminosity:.7e}; in window {q.total_luminosity:.7e}; lost {q.lost_luminosity:.7e} erg/s")
if __name__=="__main__":
    main()
