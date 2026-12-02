"""Compare unfiltered, warm/cool or hot physical selection and PPV profiles."""
import argparse
import numpy as np
from chianti_tools import synth

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot"); p.add_argument("--temperature",type=float,nargs=2,default=(1e4,1e5))
    p.add_argument("--ne-min",type=float); p.add_argument("--speed-min",type=float)
    p.add_argument("--ion-fraction-min",type=float)
    p.add_argument("--shell",type=float,nargs=2,metavar=("INNER_PC","OUTER_PC"))
    p.add_argument("--subdivisions",type=int,default=4)
    p.add_argument("--ion",default="O III"); p.add_argument("--wavelength",type=float,default=5008.24)
    p.add_argument("--nlevels",type=int,default=5); p.add_argument("--root")
    p.add_argument("--axis",choices=("x","y","z"),default="z")
    p.add_argument("--vmax",type=float,default=150); p.add_argument("--channels",type=int,default=60)
    p.add_argument("--thermal",action="store_true"); p.add_argument("--cmap",default="inferno")
    p.add_argument("--decades",type=float,default=3); p.add_argument("--out",default="OIII_filtered")
    p.add_argument("--fits",action="store_true")
    a=p.parse_args()
    if a.vmax<=0 or a.channels<1 or a.decades<=0: p.error("Invalid plot range")
    cells=synth.read_snapshot(a.snapshot)
    state=synth.plasma_state(cells,synth.Composition({"H":1,"He":.1,"O":4.9e-4}),root=a.root)
    predicate=synth.field_range("temperature",*a.temperature)
    if a.ne_min is not None: predicate &= synth.field_range("electron_density",a.ne_min)
    if a.speed_min is not None: predicate &= synth.field_range("speed_kms",a.speed_min)
    if a.ion_fraction_min is not None: predicate &= synth.field_range("ion_fraction",a.ion_fraction_min,ion=a.ion)
    g=None if a.shell is None else synth.select_region(cells,synth.shell(inner_radius=a.shell[0],outer_radius=a.shell[1]),method="fractional",subdivisions=a.subdivisions)
    selection=synth.filter_plasma(state,predicate,geometry=g)
    full=synth.cie_model(state,root=a.root).line_emissivity(a.ion,a.wavelength,nlevels=a.nlevels)
    selected=selection.apply(full)
    baseline=full if g is None else g.apply(full)
    m=synth.project(baseline,axis=a.axis); s=synth.project(selected,axis=a.axis)
    edges=np.linspace(-a.vmax,a.vmax,a.channels+1)
    q=synth.ppv(baseline,edges,axis=a.axis,thermal=a.thermal)
    t=synth.ppv(selected,edges,axis=a.axis,thermal=a.thermal)
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    peak=m.luminosity_map.max()
    if peak<=0: raise ValueError("No emission in unfiltered comparison domain")
    fig,axs=plt.subplots(1,3,figsize=(12,4),layout="constrained")
    for ax,product,title in zip(axs[:2],(m,s),("Unfiltered"+(" shell" if g is not None else " domain"),"Physical filter")):
        im=ax.pcolormesh(product.horizontal_edges_pc,product.vertical_edges_pc,
            np.ma.masked_less_equal(product.luminosity_map,0),norm=LogNorm(peak*10**-a.decades,peak),cmap=a.cmap)
        ax.set(aspect="equal",xlabel=product.horizontal_axis+" (pc)",ylabel=product.vertical_axis+" (pc)",title=title)
    fig.colorbar(im,ax=axs[:2],label="Luminosity per pixel (erg/s)",shrink=.8)
    axs[2].stairs(q.profile().luminosity_density,edges,label="Unfiltered")
    axs[2].stairs(t.profile().luminosity_density,edges,label="Selected")
    axs[2].set(xlabel="LOS velocity (km/s)",ylabel="Luminosity density (erg/s per km/s)",title="Integrated profiles")
    axs[2].legend()
    fig.suptitle(f"{a.ion} {full.matched_wavelength:g} Å — {a.temperature[0]:g} ≤ T ≤ {a.temperature[1]:g} K")
    fig.savefig(a.out+".png",dpi=160); plt.close(fig)
    np.savez_compressed(a.out+".npz",predicate=repr(predicate),mask=selection.mask,
        weights=selection.weights,geometric_weights=np.ones_like(selection.weights) if g is None else g.weights,
        position_cm=np.asarray(cells.position_cm),effective_volume_pc3=selection.effective_volume_pc3,
        full_map=m.luminosity_map,selected_map=s.luminosity_map,velocity_edges_kms=edges,
        full_profile=q.profile().luminosity,selected_profile=t.profile().luminosity,
        selected_luminosity_cube=t.luminosity_cube,horizontal_edges_pc=t.horizontal_edges_pc,vertical_edges_pc=t.vertical_edges_pc)
    if a.fits:
        synth.write_fits(selected,a.out+"_emissivity.fits",overwrite=True)
        synth.write_fits(t,a.out+"_ppv.fits",overwrite=True)
    print(f"Physical matches={selection.matching_cells}; selected cells={selection.selected_cells}; volume={selection.effective_volume_pc3:.8g} pc^3")
    print(f"Unfiltered L={m.total_luminosity:.8e}; selected L={s.total_luminosity:.8e}; window loss={t.lost_luminosity:.8e} erg/s")
if __name__=="__main__":main()
