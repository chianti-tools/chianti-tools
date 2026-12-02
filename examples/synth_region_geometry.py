"""Visualize spatial selection weights in a Cartesian snapshot's central y slice."""
import argparse
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot"); p.add_argument("--subdivisions",type=int,default=4)
    p.add_argument("--out",default="region_geometry.png")
    a=p.parse_args()
    import matplotlib.pyplot as plt
    c=synth.read_snapshot(a.snapshot)
    p=np.column_stack(c.position_cm)/PC; w=np.column_stack(c.width_cm)/PC
    lo=(p-w/2).min(axis=0); hi=(p+w/2).max(axis=0)
    center=(lo+hi)/2; r=min(hi-lo)/4
    y=p[np.argmin(abs(p[:,1]-center[1])),1]
    mask=np.isclose(p[:,1],y,atol=1e-8,rtol=0)
    # Geometry only: no atomic data or plasma state required.
    x,z=p[mask,0],p[mask,2]; xu,zu=np.unique(x),np.unique(z)
    ix=np.searchsorted(xu,x); iz=np.searchsorted(zu,z)
    if len(xu)*len(zu)!=len(x): raise ValueError("Expected complete uniform slice")
    shell=synth.shell(center=center,inner_radius=.6*r,outer_radius=r)
    slab=synth.slab(center=center,axis=(1,0,2),thickness=.9*r)
    cases=[("Box",synth.box(**{j+"lim":(center[i]-.75*r,center[i]+.75*r) for i,j in enumerate("xyz")})),
           ("Sphere",synth.sphere(center=center,radius=r)),
           ("Shell",shell),
           ("Cylinder",synth.cylinder(center=center,axis=(1,0,2),radius=.55*r,height=1.7*r)),
           ("Cone",synth.cone(center=center,axis=(0,0,1),half_opening_angle=40,outer_radius=r)),
           ("Bicone",synth.bicone(center=center,axis=(1,0,2),half_opening_angle=40,outer_radius=r)),
           ("Slab",slab),("Shell ∩ slab",shell&slab)]
    fig,axs=plt.subplots(2,4,figsize=(11,5.8),layout="constrained",sharex=True,sharey=True)
    for ax,(name,region) in zip(axs.flat,cases):
        s=synth.select_region(c,region,method="fractional",subdivisions=a.subdivisions)
        arr=np.zeros((len(zu),len(xu))); arr[iz,ix]=s.weights[mask]
        im=ax.imshow(arr,extent=(lo[0],hi[0],lo[2],hi[2]),origin="lower",
                     cmap="viridis",vmin=0,vmax=1,interpolation="nearest")
        ax.set(title=name,aspect="equal")
        ax.text(.04,.04,f"{s.effective_volume_pc3:,.0f} pc³",transform=ax.transAxes,color="white",fontsize=9)
    for ax in axs[-1]: ax.set_xlabel("x (pc)")
    for ax in axs[:,0]: ax.set_ylabel("z (pc)")
    fig.colorbar(im,ax=axs,label="Selected cell-volume fraction",shrink=.83)
    fig.suptitle(f"Spatial region selection | y = {y:.3f} pc | {a.subdivisions} subdivisions per axis")
    fig.savefig(a.out,dpi=180); plt.close(fig)
if __name__=="__main__":main()
