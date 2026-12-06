#!/usr/bin/env python3
"""Inspect native mesh levels without rasterizing the simulation."""
import argparse
import json
from collections import Counter
import numpy as np
from chianti_tools import synth


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot")
    p.add_argument("--format",choices=["athenapp","athenak","athenapk","blackholeweather"])
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--length-cm",type=float,default=synth.CodeUnits().length_cm)
    p.add_argument("--time-s",type=float,default=synth.CodeUnits().time_s)
    p.add_argument("--mass-g",type=float,default=synth.CodeUnits().mass_g)
    a=p.parse_args()
    units=synth.CodeUnits(a.length_cm,a.time_s,a.mass_g)
    is_bhw=a.format=="blackholeweather"
    if a.format is None and a.snapshot.lower().endswith(".rhdf"):
        import h5py
        with h5py.File(a.snapshot,"r") as f: is_bhw="members" in f
    chunks=(synth.iter_blackholeweather(a.snapshot,chunk_size=a.chunk_size) if is_bhw
            else [synth.read_snapshot(a.snapshot,format=a.format,units=units)])
    levels=Counter(); n=0; mass=volume=0.
    for c in chunks:
        mesh=c.mesh
        values,counts=np.unique(c.refinement_level,return_counts=True)
        levels.update(dict(zip(map(int,values),
                              map(int,counts))))
        n+=len(c.cell_volume)
        mass+=float(np.sum(c.mass_density*c.cell_volume))
        volume+=float(np.sum(c.cell_volume))
    print(json.dumps(dict(cells=n,level_counts=dict(sorted(levels.items())),
        mass_g=mass,volume_cm3=volume,root_dimensions=mesh.root_dimensions,
        domain_left_cm=mesh.domain_left_cm,domain_right_cm=mesh.domain_right_cm,
        provenance=mesh.provenance,leaf_policy=mesh.leaf_policy),indent=2))

if __name__=="__main__": main()
