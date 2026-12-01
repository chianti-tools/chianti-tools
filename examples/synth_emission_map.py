"""Create one intrinsic optically thin surface-brightness map (PNG)."""
import argparse
import numpy as np
from chianti_tools import synth

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot")
    p.add_argument("--ion",default="O III")
    p.add_argument("--wavelength",type=float,default=5008.24,help="Atomic-file wavelength in Angstrom")
    p.add_argument("--nlevels",type=int,default=5)
    p.add_argument("--max-delta",type=float,default=1.)
    p.add_argument("--axis",choices=list("xyz"),default="z")
    p.add_argument("--root")
    p.add_argument("--abund-file")
    p.add_argument("--out",default="emission_map.png")
    args=p.parse_args()
    import matplotlib.pyplot as plt
    comp=synth.Composition.from_chianti(args.abund_file) if args.abund_file else synth.Composition(
        {"H":1,"He":.1,"O":4.9e-4},source="Illustrative H/He/O mixture")
    cells=synth.read_snapshot(args.snapshot)
    plasma=synth.plasma_state(cells,comp,root=args.root)
    line=synth.cie_model(plasma,root=args.root).line_emissivity(args.ion,args.wavelength,
                     nlevels=args.nlevels,max_delta=args.max_delta)
    m=synth.project(line,axis=args.axis)
    sb=m.surface_brightness_arcsec2
    positive=sb>0
    logsb=np.full(sb.shape,np.nan)
    logsb[positive]=np.log10(sb[positive])
    fig,ax=plt.subplots(figsize=(7,6),layout="constrained")
    im=ax.pcolormesh(m.horizontal_edges_pc,m.vertical_edges_pc,logsb,cmap="magma",shading="flat")
    ax.set_aspect("equal")
    ax.set(xlabel=f"{m.horizontal_axis} (pc)",ylabel=f"{m.vertical_axis} (pc)",
           title=f"{args.ion} {m.wavelength:g} Angstrom — LOS {m.los_axis}")
    fig.colorbar(im,ax=ax,label="log10 surface brightness (erg cm^-2 s^-1 arcsec^-2)")
    fig.savefig(args.out,dpi=180)
    print(f"Intrinsic luminosity = {m.total_luminosity:.7e} erg/s")
    print(f"Composition: {comp.source}")
if __name__=="__main__":
    main()
