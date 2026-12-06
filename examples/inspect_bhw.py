"""Print snapshot metadata and bounded-memory cell/phase summaries."""
import argparse
import json
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC, MSUN

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot")
    p.add_argument("--chunk-size", type=int)
    a = p.parse_args()
    meta = synth.blackholeweather_metadata(a.snapshot)
    print(json.dumps(meta, indent=2))
    counts = {}
    mass = volume = 0.
    tmin, tmax = np.inf, -np.inf
    rmin, rmax = np.inf, -np.inf
    wmin, wmax = np.inf, -np.inf
    vmax = 0.
    for cells in synth.iter_blackholeweather(a.snapshot, chunk_size=a.chunk_size):
        rows = cells.members
        levels, nums = np.unique(cells.refinement_level, return_counts=True)
        for l,n in zip(levels,nums):
            counts[int(l)] = counts.get(int(l),0)+int(n)
        mass += float(np.sum(cells.mass_density*cells.cell_volume))
        volume += float(np.sum(cells.cell_volume))
        tmin, tmax = min(tmin,np.min(cells.temperature)),max(tmax,np.max(cells.temperature))
        rmin, rmax = min(rmin,np.min(cells.mass_density)),max(rmax,np.max(cells.mass_density))
        wmin, wmax = min(wmin,np.min(rows["source_width_cm"])/PC),max(wmax,np.max(rows["source_width_cm"])/PC)
        vmax = max(vmax,np.max(np.linalg.norm(rows["velocity_km_s"],axis=1)))
    print("Level counts:", dict(sorted(counts.items())))
    print(f"Temperature: {tmin:g} to {tmax:g} K")
    print(f"Density: {rmin:g} to {rmax:g} g/cm^3")
    print(f"Cell width: {wmin:g} to {wmax:g} pc")
    print(f"Maximum speed: {vmax:g} km/s")
    print(f"Mass: {mass/MSUN:g} Msun")
    print(f"Volume: {volume/(1000*PC)**3:g} kpc^3")
    print("Mass conservation ratio:", mass/meta["source_mass_g"])
    print("Volume conservation ratio:", volume/np.prod(np.asarray(meta["shape_xyz"])*meta["pixel_size_cm"]))

if __name__ == "__main__":
    main()
