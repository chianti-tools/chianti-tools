#!/usr/bin/env python3
"""Read-only plotting of completed extended BHW PPV products.

PV = retained sky coordinate vs LOS velocity, integrated over a full-width
or centered rectangular slit on the other transverse axis. Divide by the
actual nonuniform velocity and retained-position bin widths. The moment
figures use the archived full analytic moments, not a truncated velocity view.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from chianti_tools.rt.bhw_prepare import require
from chianti_tools.synth.line_labels import format_line_label
from chianti_tools.synth.plotting import log_layer, positive_peak, save_publication
from extended_ppv import load_cube

KPC=3.0856775814913673e21
KINDS=("bulk","thermal")
AXES=("x","y","z")


def digest(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
    return h.hexdigest()


def authenticated(root,relative,report):
    path=root/relative
    require(path.is_file() and digest(path)==report["extended_ppv_sha256"].get(relative),
            f"extended PPV product missing or checksum mismatch: {relative}")
    return path


def ordered_edges(a):
    a=np.asarray(a,float)
    require(a.ndim==1 and len(a)>=2 and np.all(np.isfinite(a)) and np.all(np.diff(a)>0),"invalid bin edges")
    return a


def slit_indices(n,width=0):
    """Full width (0), or contiguous centered width in cells."""
    require(isinstance(width,int) and 0<=width<=n,"slit width must be 0 or between 1 and number of transverse cells")
    k=width or n
    start=(n-k)//2
    return slice(start,start+k)


def pv_density(cube,spatial_kpc,velocity_edges,retain,width=0,coverage=None):
    """Return [retained-position,velocity] differential strip luminosity.

    Summing density times position and velocity bin width recovers exactly
    the selected strip's in-window luminosity. No tail redistribution.
    """
    cube=np.asarray(cube,float); e=ordered_edges(velocity_edges)
    require(cube.ndim==3 and retain in (0,1) and len(spatial_kpc)==2,"PV geometry")
    pos=[ordered_edges(a) for a in spatial_kpc]
    require(cube.shape==tuple(len(x)-1 for x in (*pos,e)) and np.all(np.isfinite(cube)&(cube>=0)),"PV cube power/shape")
    other=1-retain; sl=slit_indices(cube.shape[other],width)
    part=cube[sl,:,:] if other==0 else cube[:,sl,:]
    power=part.sum(axis=other)
    den=power/(np.diff(pos[retain])[:,None]*np.diff(e)[None,:])
    require(np.isclose(np.sum(den*np.diff(pos[retain])[:,None]*np.diff(e)[None,:]),
                       part.sum(),rtol=2e-12,atol=0),"PV strip luminosity closure")
    if coverage is not None:
        cv=np.asarray(coverage,float)
        require(cv.shape==cube.shape[:2] and np.all(np.isfinite(cv)&(cv>=0)&(cv<=1+2e-8)),"PV coverage shape")
        strip=(cv[sl,:] if other==0 else cv[:,sl]).sum(axis=other)
        require(not np.any((strip==0)&(power.sum(1)>0)),"PPV power outside kinematic coverage")
        den[strip==0]=np.nan
    return den,(float(pos[other][sl.start]),float(pos[other][sl.stop]))


def velocity_limit(edges,power,requested=None):
    """Common symmetric display limit across all views/kinds for a line.

    Auto uses the largest per-view 99.9% in-window power quantile, rounded
    up to 500 km/s (minimum 1000), never exceeding stored window. The
    underlying data and analytic moment maps are not truncated.
    """
    e=ordered_edges(edges); bound=float(max(abs(e[0]),abs(e[-1])))
    if requested is not None:
        require(np.isfinite(requested) and requested>0,"velocity limit must be positive")
        return min(float(requested),bound)
    a=np.asarray(power,float).reshape(-1,len(e)-1)
    mid=(e[:-1]+e[1:])/2
    order=np.argsort(abs(mid)); extent=0.
    for row in a:
        if row.sum()>0:
            i=min(np.searchsorted(np.cumsum(row[order]),.999*row.sum()),len(order)-1)
            j=order[i]; extent=max(extent,abs(e[j]),abs(e[j+1]))
    return min(bound,max(1000.,500.*np.ceil(extent/500.)))


def validate_profiles(z,report):
    names=list(map(str,z["line_names"])); edges=ordered_edges(z["velocity_edges_km_s"]); n=len(names)
    require(len(set(names))==n and tuple(map(str,z["axes"]))==AXES and tuple(map(str,z["kinds"]))==KINDS,
            "profile line/axis identity")
    shape=(n,3,2,len(edges)-1)
    for key,expected in (("combined_bin_power_erg_s",shape),("approximate_bin_power_erg_s",shape),
                         ("combined_tails_erg_s",(n,3,2,2)),("approximate_tails_erg_s",(n,3,2,2)),
                         ("unprofiled_power_erg_s",(n,3,2))):
        v=z[key];require(v.shape==expected and np.all(np.isfinite(v)&(v>=0)),f"profile shape/sign: {key}")
    rows=report["lines"];require(names==[r["line"] for r in rows],"profile/report line order")
    ap=np.array([r["approximate_power_erg_s"] for r in rows]); total=ap+np.array([r["strict_power_erg_s"] for r in rows])
    for role,j,L in (("approximate",0,ap),("combined",1,total)):
        b=z[role+"_bin_power_erg_s"];tail=z[role+"_tails_erg_s"];excluded=z["unprofiled_power_erg_s"][:,:,j]
        require(np.allclose(b.sum(-1)+tail.sum(-1)+excluded[:,:,None],L[:,None,None],rtol=2e-8,atol=0),
                "extended integrated profile luminosity closure")
    return names,edges


def read_axis(root,name,axis,report,profile,j,edges):
    key=f"extended_ppv/{name}_{axis}.npz";path=authenticated(root,key,report)
    with np.load(path,allow_pickle=False) as z:
        require(str(z["line"])==name and str(z["los_axis"])==axis and
                tuple(map(str,z["sky_axes"]))==tuple(a for a in AXES if a!=axis) and
                np.array_equal(z["velocity_edges_km_s"],edges),"cube identity/axes")
        spatial=np.asarray(z["spatial_edges_cm"],float)/KPC
        require(spatial.ndim==2 and spatial.shape[0]==2,"spatial axes")
        for pos in spatial:ordered_edges(pos)
        shape=tuple(len(a)-1 for a in spatial)
        mom=z["combined_analytic_moments"]
        m0=z["combined_analytic_surface_brightness_erg_s_cm2_sr"]
        cov=z["combined_kinematic_geometric_fraction"]
        require(mom.shape==(5,*shape) and m0.shape==shape and cov.shape==shape and
                np.all(np.isfinite(cov)&(cov>=0)&(cov<=1+2e-8)),"moment/coverage shapes")
        m0=np.where(cov>0,m0,np.nan)
        require(np.all(np.isfinite(m0[cov>0])&(m0[cov>0]>=0)),"invalid M0")
        positive=(m0>0)&(cov>0)
        require(np.all(np.isfinite(mom[1][positive])) and np.all(np.isfinite(mom[4][positive])&(mom[4][positive]>=0)),"invalid positive-power moments")
        m1=np.where(positive,mom[1],np.nan); m2=np.where(positive,mom[4],np.nan)
        # Verify the archived analytic M0 against integrated profile and tails.
        i=AXES.index(axis)
        L=profile["combined_bin_power_erg_s"][j,i].sum(-1)+profile["combined_tails_erg_s"][j,i].sum(-1)
        require(np.allclose(mom[0].sum(),L,rtol=2e-8,atol=0),"analytic moment/profile luminosity closure")
    cubes={}
    for k,kind in enumerate(KINDS):
        cube=load_cube(path,"combined",kind)
        require(cube.shape==(*shape,len(edges)-1) and np.allclose(cube.sum((0,1)),
                profile["combined_bin_power_erg_s"][j,i,k],rtol=2e-8,atol=0),"cube/profile marginal")
        cubes[kind]=cube
    return dict(axis=axis,sky=tuple(a for a in AXES if a!=axis),spatial=spatial,m0=m0,m1=m1,m2=m2,cov=cov,cubes=cubes)


def draw_moments(name,axes,stem,formats,dpi,decades):
    import matplotlib.pyplot as plt
    peak=max(positive_peak(a["m0"]) for a in axes)
    finite1=np.concatenate([a["m1"][np.isfinite(a["m1"])] for a in axes])
    finite2=np.concatenate([a["m2"][np.isfinite(a["m2"])] for a in axes])
    v1=max(float(np.max(np.abs(finite1),initial=0)),1.)
    v2=max(float(np.max(finite2,initial=0)),1.)
    fig,axs=plt.subplots(3,4,figsize=(15,10.5),layout="constrained")
    try:
        images=[]
        for i,a in enumerate(axes):
            x,y=a["spatial"]
            for k,key in enumerate(("m0","m1","m2","cov")):
                ax=axs[i,k]; arr=a[key]
                ax.set(xlabel=f"{a['sky'][0]} (kpc)",ylabel=f"{a['sky'][1]} (kpc)",aspect="equal")
                if k==0:
                    im=log_layer(ax,x,y,arr.T,cmap="magma",peak=peak,decades=decades)
                else:
                    cmap=plt.get_cmap("RdBu_r" if k==1 else ("viridis" if k==3 else "magma")).copy()
                    cmap.set_bad("#d0d0d0")
                    im=ax.pcolormesh(x,y,np.ma.masked_invalid(arr.T),shading="flat",cmap=cmap,
                        vmin=-v1 if k==1 else 0,vmax=v1 if k==1 else (v2 if k==2 else 1),rasterized=True)
                if i==0:images.append(im)
                ax.set_title(f"LOS +{a['axis']}  ·  "+("M0","M1","M2 σ","Coverage")[k])
        labels=("Surface brightness (erg s⁻¹ cm⁻² sr⁻¹)","Mean velocity (km/s)",
                "Bulk + thermal dispersion (km/s)","Kinematic volume / geometric volume")
        for k,im in enumerate(images):fig.colorbar(im,ax=axs[:,k].tolist(),label=labels[k],shrink=.85)
        fig.suptitle(f"{format_line_label(name)} — analytic LOS moments, strict + approximate")
        fig.supxlabel("M0–M2 use the full analytic kinematically eligible contribution; gray denotes unavailable or undefined velocity moments.",fontsize=9)
        save_publication(fig,stem,dpi=dpi,formats=formats)
    finally:plt.close(fig)


def draw_pv(name,axes,kind,edges,limit,width,stem,formats,dpi,decades):
    import matplotlib.pyplot as plt
    panels=[]
    for a in axes:
        for retain in (0,1):
            arr,slit=pv_density(a["cubes"][kind],a["spatial"],edges,retain,width,a["cov"])
            panels.append((a,retain,arr,slit))
    # Plot normalization over the displayed velocity range, not hidden wings.
    view=(edges[:-1]<limit)&(edges[1:]>-limit)
    peak=max(positive_peak(q[2][:,view]) for q in panels)
    fig,axs=plt.subplots(3,2,figsize=(12,12),layout="constrained")
    try:
        for ax,(a,retain,arr,slit) in zip(axs.flat,panels):
            im=log_layer(ax,a["spatial"][retain],edges,arr.T,peak=peak,decades=decades,cmap="inferno")
            ax.axhline(0,color="white",alpha=.45,lw=.55)
            ax.set(xlabel=f"{a['sky'][retain]} (kpc)",ylabel="LOS velocity (km/s)",ylim=(-limit,limit),
                   title=f"LOS +{a['axis']}; {a['sky'][1-retain]} slit [{slit[0]:.2g}, {slit[1]:.2g}] kpc")
        fig.colorbar(im,ax=axs.ravel().tolist(),label="Strip luminosity (erg s⁻¹ kpc⁻¹ per km/s)",shrink=.85)
        broad="bulk + thermal" if kind=="thermal" else "bulk only"
        fig.suptitle(f"{format_line_label(name)} — position–velocity, {broad}; strict + approximate")
        fig.supxlabel("Velocity view only; strip integration uses real bin widths, no redistribution of tails or unprofiled power.",fontsize=9)
        save_publication(fig,stem,dpi=dpi,formats=formats)
    finally:plt.close(fig)


def draw_profiles(name,j,z,edges,limit,stem,formats,dpi):
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,3,figsize=(12,4),layout="constrained",sharey=True)
    try:
        for i,ax in enumerate(axs):
            for k,kind in enumerate(KINDS):
                for role,style,label in (("combined","-","Combined"),("approximate","--","Approx.")):
                    y=z[role+"_bin_power_erg_s"][j,i,k]/np.diff(edges)
                    if np.any(y>0):
                        ax.stairs(np.where(y>0,y,np.nan),edges,label=f"{label} {kind}",linestyle=style,
                                  color="#33689a" if kind=="bulk" else "#bd5630")
            if ax.has_data():ax.set_yscale("log");ax.legend(fontsize=7)
            else:ax.text(.5,.5,"No positive profiled power",ha="center",transform=ax.transAxes)
            ax.set(xlim=(-limit,limit),xlabel="LOS velocity (km/s)",title=f"LOS +{AXES[i]}")
        axs[0].set_ylabel("Luminosity (erg s⁻¹ per km/s)")
        fig.suptitle(f"{format_line_label(name)} — velocity profiles")
        fig.supxlabel("Finite velocity window; original tail and unprofiled power remain in the numerical ledger.",fontsize=9)
        save_publication(fig,stem,dpi=dpi,formats=formats)
    finally:plt.close(fig)


def plot_run(root,figure_dir=None,*,lines=None,formats=("png","pdf"),dpi=160,decades=6,
             slit_cells=0,limit=None,rank=0,ranks=1,overwrite=False,profiles_only=False):
    """Read only committed inputs; MPI ranks own disjoint line figures."""
    root=Path(root).resolve()
    dest=Path(figure_dir).resolve() if figure_dir else root/"figures"/"kinematics"
    require(not dest.is_relative_to(root/"extended_ppv") and not dest.is_relative_to(root/"extended_profiles"),"figure directory overlaps numerical products")
    report=json.loads((root/"REPORT.json").read_text());require(report["ppv_regenerated"],"completed extended PPV run required")
    p=authenticated(root,"extended_velocity_profiles.npz",report)
    with np.load(p,allow_pickle=False) as z:profile=dict(z)
    names,edges=validate_profiles(profile,report)
    chosen=names if lines is None else list(lines)
    require(len(set(chosen))==len(chosen) and set(chosen)<=set(names) and all(Path(n).name==n for n in chosen),"unknown or duplicate selected line")
    require(0<=rank<ranks and dpi>0 and np.isfinite(decades) and decades>0,"plot options")
    for index in range(rank,len(chosen),ranks):
        name=chosen[index];j=names.index(name)
        stems=[dest/"profiles"/name]
        if not profiles_only:stems.extend([dest/"moments"/name,*[dest/"pv"/f"{name}_{k}" for k in KINDS]])
        for stem in stems:
            if not overwrite:
                require(not any(Path(str(stem)+"."+f).exists() for f in formats),
                        f"figure already exists: {stem}; use --overwrite or another --figure-dir")
            stem.parent.mkdir(parents=True,exist_ok=True)
        zoom=velocity_limit(edges,profile["combined_bin_power_erg_s"][j],limit)
        if not profiles_only:
            axes=[read_axis(root,name,a,report,profile,j,edges) for a in AXES]
            draw_moments(name,axes,stems[1],formats,dpi,decades)
            for k,kind in enumerate(KINDS):draw_pv(name,axes,kind,edges,zoom,slit_cells,stems[2+k],formats,dpi,decades)
        draw_profiles(name,j,profile,edges,zoom,stems[0],formats,dpi)
        print(f"Rendered {name} (velocity view ±{zoom:g} km/s)",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run-dir",type=Path,required=True)
    p.add_argument("--figure-dir",type=Path)
    p.add_argument("--lines",nargs="+")
    p.add_argument("--formats",nargs="+",choices=("png","pdf","eps"),default=("png","pdf"))
    p.add_argument("--dpi",type=int,default=160);p.add_argument("--decades",type=float,default=6.)
    p.add_argument("--slit-cells",type=int,default=0,help="0 full-width; positive: centered slit width in sky cells")
    p.add_argument("--velocity-limit",type=float,help="symmetric km/s display limit; default auto 99.9%%")
    p.add_argument("--profiles-only",action="store_true",help="render only from compact velocity profile NPZ; no cube files required")
    p.add_argument("--overwrite",action="store_true")
    p.add_argument("--mpi",action="store_true",help="use MPI line ownership when launched by mpiexec")
    a=p.parse_args()
    if a.mpi:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD
        try:
            plot_run(a.run_dir,a.figure_dir,lines=a.lines,formats=a.formats,dpi=a.dpi,decades=a.decades,
                     slit_cells=a.slit_cells,limit=a.velocity_limit,rank=comm.rank,ranks=comm.size,
                     overwrite=a.overwrite,profiles_only=a.profiles_only)
            comm.Barrier()
        except Exception:
            import traceback
            traceback.print_exc();comm.Abort(1)
    else:
        plot_run(a.run_dir,a.figure_dir,lines=a.lines,formats=a.formats,dpi=a.dpi,decades=a.decades,
                 slit_cells=a.slit_cells,limit=a.velocity_limit,overwrite=a.overwrite,profiles_only=a.profiles_only)


if __name__=="__main__":main()
