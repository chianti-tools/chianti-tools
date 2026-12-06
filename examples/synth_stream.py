#!/usr/bin/env python3
"""Write and replay intrinsic emissivity without loading the full BHW snapshot."""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot",type=Path)
    p.add_argument("--store",type=Path,required=True)
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--allow-eager",action="store_true")
    p.add_argument("--axis",choices=list("xyz"),default="y")
    p.add_argument("--fov-kpc",type=float,default=20)
    p.add_argument("--bins",type=int,default=512)
    p.add_argument("--out",default="stream_map")
    p.add_argument("--ion")
    p.add_argument("--wavelength",type=float)
    p.add_argument("--nlevels",type=int)
    p.add_argument("--abund-file",type=Path)
    p.add_argument("--root",type=Path)
    p.add_argument("--ioneq",type=Path)
    a=p.parse_args()
    if a.fov_kpc<=0 or a.bins<1: p.error("Positive FOV and bins required")
    source=synth.iter_snapshot(a.snapshot,chunk_size=a.chunk_size,allow_eager=a.allow_eager)
    provenance={}
    if a.ion is not None:
        if a.wavelength is None or a.abund_file is None: p.error("CIE requires wavelength and abund-file")
        comp=synth.Composition.from_chianti(a.abund_file)
        def evaluate(c):
            plasma=synth.plasma_state(c,comp,root=a.root,ioneq_path=a.ioneq,bounds="raise")
            return synth.cie_model(plasma,root=a.root).line_emissivity(a.ion,a.wavelength,nlevels=a.nlevels)
        label=f"{a.ion} {a.wavelength:g} A CIE"
        provenance=dict(ion=a.ion,wavelength_A=a.wavelength,nlevels=a.nlevels,
            abundances=dict(comp.abundances),temperature_bounds="raise",
            root=str(a.root),ioneq=str(a.ioneq),abund_file=str(a.abund_file))
    else:
        label="mass proxy (1 erg/s/g; not CIE)"
        evaluate=lambda c:c.mass_density
    print(synth.write_emission_store(a.store,source,evaluate,label=label,
        chunk_size=a.chunk_size,compression="lzf",provenance=provenance))
    edges=np.linspace(-a.fov_kpc/2,a.fov_kpc/2,a.bins+1)*1000*PC
    m=synth.project_amr(synth.iter_emission_store(a.store,chunk_size=a.chunk_size),
        axis=a.axis,horizontal_edges_cm=edges,vertical_edges_cm=edges)
    np.savez_compressed(a.out+".npz",label=label,luminosity_map=m.luminosity_map,
        volume_map_cm3=m.volume_map_cm3,horizontal_edges_cm=edges,vertical_edges_cm=edges,
        surface_brightness=m.surface_brightness,los_axis=a.axis)
    print("Input luminosity:",m.input_luminosity,"window:",m.total_luminosity)
if __name__=="__main__": main()
