"""Compare full-domain and spatially selected emission maps and PPV profiles."""
import argparse
import numpy as np
from chianti_tools import synth

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot")
    p.add_argument("--region",choices=("box","sphere","shell","cylinder","cone","bicone","slab"),default="shell")
    p.add_argument("--center",type=float,nargs=3,default=(0,0,0))
    p.add_argument("--direction",type=float,nargs=3,default=(0,0,1))
    p.add_argument("--radius",type=float,default=15)
    p.add_argument("--inner-radius",type=float,default=10)
    p.add_argument("--height",type=float,default=20)
    p.add_argument("--angle",type=float,default=35)
    p.add_argument("--method",choices=("center","fractional"),default="fractional")
    p.add_argument("--subdivisions",type=int,default=4)
    p.add_argument("--axis",choices=("x","y","z"),default="z")
    p.add_argument("--ion",default="O III"); p.add_argument("--wavelength",type=float,default=5008.24)
    p.add_argument("--nlevels",type=int,default=5); p.add_argument("--root")
    p.add_argument("--vmax",type=float,default=150)
    p.add_argument("--channels",type=int,default=60)
    p.add_argument("--thermal",action="store_true"); p.add_argument("--cmap",default="inferno")
    p.add_argument("--decades",type=float,default=3); p.add_argument("--out",default="OIII_region")
    p.add_argument("--fits",action="store_true",help="Write selected emissivity and PPV FITS")
    a=p.parse_args()
    if a.vmax<=0 or a.channels<1 or a.decades<=0: p.error("Invalid plot range")
    c=a.center; r=a.radius
    factories={
        "box":lambda:synth.box(**{ax+"lim":(c[j]-r,c[j]+r) for j,ax in enumerate("xyz")}),
        "sphere":lambda:synth.sphere(center=c,radius=r),
        "shell":lambda:synth.shell(center=c,inner_radius=a.inner_radius,outer_radius=r),
        "cylinder":lambda:synth.cylinder(center=c,axis=a.direction,radius=r,height=a.height),
        "cone":lambda:synth.cone(center=c,axis=a.direction,half_opening_angle=a.angle,outer_radius=r),
        "bicone":lambda:synth.bicone(center=c,axis=a.direction,half_opening_angle=a.angle,outer_radius=r),
        "slab":lambda:synth.slab(center=c,axis=a.direction,thickness=a.height)}
    cells=synth.read_snapshot(a.snapshot)
    selection=synth.select_region(cells,factories[a.region](),method=a.method,subdivisions=a.subdivisions)
    state=synth.plasma_state(cells,synth.Composition({"H":1,"He":.1,"O":4.9e-4}),root=a.root)
    full=synth.cie_model(state,root=a.root).line_emissivity(a.ion,a.wavelength,nlevels=a.nlevels)
    selected=selection.apply(full)
    m=synth.project(full,axis=a.axis); s=synth.project(selected,axis=a.axis)
    edges=np.linspace(-a.vmax,a.vmax,a.channels+1)
    q=synth.ppv(full,edges,axis=a.axis,thermal=a.thermal)
    t=synth.ppv(selected,edges,axis=a.axis,thermal=a.thermal)
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    peak=m.luminosity_map.max()
    if peak<=0: raise ValueError("No line emission in parent domain")
    fig,axs=plt.subplots(1,3,figsize=(12,4),layout="constrained")
    for ax,product,title in zip(axs[:2],(m,s),("Full domain",f"{a.region} selection")):
        im=ax.pcolormesh(product.horizontal_edges_pc,product.vertical_edges_pc,
            np.ma.masked_less_equal(product.luminosity_map,0),norm=LogNorm(peak*10**-a.decades,peak),
            cmap=a.cmap,shading="flat")
        ax.set(aspect="equal",xlabel=product.horizontal_axis+" (pc)",ylabel=product.vertical_axis+" (pc)",title=title)
    fig.colorbar(im,ax=axs[:2],label="Luminosity per pixel (erg/s)",shrink=.8)
    axs[2].stairs(q.profile().luminosity_density,edges,label="Full domain")
    axs[2].stairs(t.profile().luminosity_density,edges,label="Selected")
    axs[2].set(xlabel="LOS velocity (km/s)",ylabel="Luminosity density (erg/s per km/s)",title="Integrated profiles")
    axs[2].legend()
    fig.suptitle(f"{a.ion} {full.matched_wavelength:g} Å — {a.method} region")
    fig.savefig(a.out+".png",dpi=160); plt.close(fig)
    np.savez_compressed(a.out+".npz",region=a.region,selection_method=a.method,subdivisions=a.subdivisions,
        weights=selection.weights,position_cm=np.asarray(cells.position_cm),effective_volume_pc3=selection.effective_volume_pc3,
        full_map=m.luminosity_map,selected_map=s.luminosity_map,velocity_edges_kms=edges,
        full_profile=q.profile().luminosity,selected_profile=t.profile().luminosity,
        selected_luminosity_cube=t.luminosity_cube,horizontal_edges_pc=t.horizontal_edges_pc,vertical_edges_pc=t.vertical_edges_pc)
    if a.fits:
        synth.write_fits(selected,a.out+"_emissivity.fits",overwrite=True)
        synth.write_fits(t,a.out+"_ppv.fits",overwrite=True)
    print(f"Volume={selection.effective_volume_pc3:.8g} pc^3; selected cells={selection.selected_cells}; partial={selection.partial_cells}")
    print(f"Full L={m.total_luminosity:.8e}; selected L={s.total_luminosity:.8e}; selected window loss={t.lost_luminosity:.8e} erg/s")
if __name__=="__main__": main()
