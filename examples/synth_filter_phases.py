"""Show physical temperature phases in a central slice without atomic data."""
import argparse
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("snapshot")
    p.add_argument("--out",default="plasma_phases.png"); a=p.parse_args()
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm,ListedColormap
    c=synth.read_snapshot(a.snapshot)
    x,y,z=np.asarray(c.position_cm)/PC; y0=np.unique(y)[np.argmin(abs(np.unique(y)))]
    on=np.isclose(y,y0,atol=1e-8,rtol=0)
    xu,zu=np.unique(x[on]),np.unique(z[on]); ix=np.searchsorted(xu,x[on]); iz=np.searchsorted(zu,z[on])
    if len(xu)*len(zu)!=on.sum(): raise ValueError("Expected complete Cartesian slice")
    cool=synth.field_range("temperature",upper=1e5)
    hot=synth.field_range("temperature",lower=1e6)
    warm=~(cool|hot)
    outflow=synth.field_range("radial_velocity_kms",50,center_pc=(0,0,0))
    cases=[cool,warm,hot]
    mask=np.zeros(len(x),int)
    for i,f in enumerate(cases,1): mask[f.evaluate(c)]=i
    g=synth.select_region(c,synth.shell(inner_radius=7.5,outer_radius=15),method="fractional")
    s=synth.filter_cells(c,cool&outflow,geometry=g)
    h=np.asarray(c.width_cm)/PC
    extent=(xu[0]-h[0,0]/2,xu[-1]+h[0,0]/2,zu[0]-h[2,0]/2,zu[-1]+h[2,0]/2)
    def image(a):
        ret=np.zeros((len(zu),len(xu))); ret[iz,ix]=a[on]; return ret
    fig,axs=plt.subplots(1,3,figsize=(12,4),layout="constrained")
    im=axs[0].imshow(image(c.temperature),origin="lower",extent=extent,norm=LogNorm(),cmap="inferno")
    fig.colorbar(im,ax=axs[0],label="Temperature (K)")
    im=axs[1].imshow(image(mask),origin="lower",extent=extent,cmap=ListedColormap(["#3288bd","#fdae61","#d53e4f"]),vmin=.5,vmax=3.5)
    cb=fig.colorbar(im,ax=axs[1],ticks=[1,2,3]); cb.ax.set_yticklabels(["≤10⁵ K","10⁵ < T < 10⁶ K","≥10⁶ K"])
    im=axs[2].imshow(image(s.weights),origin="lower",extent=extent,cmap="viridis",vmin=0,vmax=1)
    fig.colorbar(im,ax=axs[2],label="Selected volume fraction")
    for ax,title in zip(axs,("Temperature","Physical phases","Cool outflow in shell")):
        ax.set(title=title,xlabel="x (pc)",ylabel="z (pc)",aspect="equal")
    fig.suptitle(f"Hydrodynamic filtering | y = {y0:.3f} pc | shell 7.5–15 pc, radial velocity ≥50 km/s")
    fig.savefig(a.out,dpi=170); plt.close(fig)
if __name__=="__main__":main()
