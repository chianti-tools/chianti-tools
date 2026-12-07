#!/usr/bin/env python3
"""Stream a BHW leaf snapshot into a conservative mass-column image."""
import argparse
import json
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot")
    p.add_argument("--axis",choices=list("xyz"),default="y")
    p.add_argument("--fov-kpc",type=float,default=100.,help="Centered square field width")
    p.add_argument("--depth-kpc",type=float,help="Centered LOS depth; default full")
    p.add_argument("--bins",type=int,default=512)
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--out",default="amr_column")
    p.add_argument("--backend",choices=["python","cpp"],default="python"); p.add_argument("--threads",type=int,default=1)
    a=p.parse_args()
    if a.fov_kpc<=0 or a.bins<1 or (a.depth_kpc is not None and a.depth_kpc<=0):
        p.error("Positive FOV, depth and bins required")
    edges=np.linspace(-a.fov_kpc/2,a.fov_kpc/2,a.bins+1)*1000*PC
    depth=None if a.depth_kpc is None else np.array([-1,1])*a.depth_kpc/2*1000*PC
    # Unit specific power (1 erg/s/g) makes this a mass column, NOT a CIE map.
    m=synth.project_amr(synth.iter_blackholeweather(a.snapshot,chunk_size=a.chunk_size),
        lambda c:c.mass_density,axis=a.axis,horizontal_edges_cm=edges,
        vertical_edges_cm=edges,depth_cm=depth,backend=a.backend,threads=a.threads)
    column=m.column_emissivity # numerically g/cm^2 for this test field
    np.savez_compressed(a.out+".npz",column_density_g_cm2=column,
        mass_map_g=m.luminosity_map,volume_map_cm3=m.volume_map_cm3,
        horizontal_edges_cm=edges,vertical_edges_cm=edges,los_axis=a.axis,metadata_json=json.dumps(dict(kind="mass column proxy; not CIE",deposition=m.deposition)))
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    fig,ax=plt.subplots(figsize=(7,6),layout="constrained")
    pos=column[column>0]
    kw={"norm":LogNorm(vmin=max(pos.min(),pos.max()*1e-5),vmax=pos.max())} if pos.size and pos.max()>pos.min() else {}
    kpc=edges/(1000*PC)
    im=ax.pcolormesh(kpc,kpc,np.ma.masked_less_equal(column,0),cmap="viridis",**kw)
    ax.set(xlabel=m.horizontal_axis+" (kpc)",ylabel=m.vertical_axis+" (kpc)",aspect="equal",
        title=f"Mass column — LOS {a.axis}")
    fig.colorbar(im,ax=ax,label=r"Mass column (g cm$^{-2}$)")
    fig.savefig(a.out+".png",dpi=180)
    print(f"Cells={m.cells}; input mass={m.input_luminosity:.8e} g; in window={m.total_luminosity:.8e} g")
if __name__=="__main__": main()
