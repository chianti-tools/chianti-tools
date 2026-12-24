"""Read-only uniform-grid PIE quick-look products. No plasma/atomic solver.

Cube indexing is (x,y,z); displayed images are (vertical,horizontal).
Known luminosities are additive *contributions*, never total luminosity if
any material is excluded or unsupported. All coverage is recorded separately.
"""
import numpy as np
from .bhw_prepare import require
from ..synth.readers._common import PC

AXES="xyz"
KPC=1000*PC
STATUS={0:"upstream excluded",1:"calculated",2:"unsupported",3:"invalid",4:"partial free-free"}

def geometry(ids,centers,width,n):
    """Verify dense canonical IDs and cell-center coordinates; return edges in cm."""
    require(n>0 and np.array_equal(ids,np.arange(n**3)),"noncanonical grid IDs")
    center=np.asarray(centers,float);width=np.asarray(width,float)
    require(center.shape==(n**3,3) and width.shape==(3,) and
            np.isfinite(center).all() and np.isfinite(width).all() and (width>0).all(),"invalid geometry")
    left=center[0]-width/2
    ij=np.column_stack((ids//(n*n),ids//n%n,ids%n))
    expected=left+(ij+.5)*width
    require(np.all(np.abs(center-expected)<=1e-8*width),"center/ID alignment")
    return tuple(left[j]+np.arange(n+1)*width[j] for j in range(3))

def map_plane(values,n,axis,index=None):
    """Shape (vertical,horizontal), increasing physical coordinates, no flips."""
    a=np.asarray(values).reshape((n,)*3)
    return (a.sum(axis=axis,dtype=np.float64) if index is None else np.take(a,index,axis=axis)).T

def project(values,status,volumes,edges,index):
    """Per eligible-cm3 volume rates -> known per-pixel power and intensity.

    For density columns, caller may use the same extensive reduction, then
    divide by area only (not 4pi). For line/band rates the returned intensity
    is intrinsic erg/s/cm2/sr, no distance, attenuation or cosmological dimming.
    """
    n=len(edges[0])-1
    p=np.asarray(values,float);s=np.asarray(status);v=np.asarray(volumes,float)
    require(p.shape==s.shape==v.shape==(n**3,) and np.isin(s,list(STATUS)).all(),"field shape/status")
    known=(s==1)|(s==4)
    require(np.isfinite(p[known]).all() and (p[known]>=0).all() and np.isnan(p[~known]).all(),"field support")
    widths=np.array([e[1]-e[0] for e in edges])
    require(all(len(e)==n+1 and np.allclose(np.diff(e),w,rtol=1e-8,atol=0) for e,w in zip(edges,widths)) and (widths>0).all(),"uniform edges")
    geom=float(np.prod(widths))
    require(np.isfinite(v).all() and (v>=0).all() and np.all(v<=geom*(1+2e-8)),"eligible volume")
    require(0<=index<n,"slice index")
    extensive=np.zeros_like(p);extensive[known]=p[known]*v[known]
    require(np.isfinite(extensive).all(),"nonfinite extensive contribution")
    total=float(extensive.sum(dtype=np.float64));out={}
    for axis in range(3):
        h,z=[a for a in range(3) if a!=axis]
        area=float(widths[h]*widths[z])
        power=map_plane(extensive,n,axis)
        counts=np.stack([map_plane(s==c,n,axis).astype(np.int16) for c in STATUS])
        require(np.all(counts.sum(0)==n),"projection coverage")
        available=map_plane(np.where(known,v,0.),n,axis)
        eligible=map_plane(v,n,axis)
        incomplete=(counts[0]+counts[2]+counts[3]+counts[4])>0
        has=(counts[1]+counts[4])>0
        require(np.isclose(power.sum(dtype=np.float64),total,rtol=2e-12,atol=0),"projected power conservation")
        power=np.where(has,power,np.nan)
        intensity=power/(4*np.pi*area)
        require(np.isclose(np.nansum(intensity)*4*np.pi*area,total,rtol=2e-12,atol=0),"intensity conservation")
        out[AXES[axis]]=dict(horizontal_edges_cm=edges[h],vertical_edges_cm=edges[z],
            slice_value=map_plane(p,n,axis,index),slice_status=map_plane(s,n,axis,index),
            pixel_known_power=power,intrinsic_intensity=intensity,status_counts=counts,
            known_eligible_volume_cm3=available,total_eligible_volume_cm3=eligible,
            known_geometric_fraction=np.clip(available/(n*geom),0,1),
            incomplete=incomplete,pixel_area_cm2=area,slice_center_cm=(edges[axis][index]+edges[axis][index+1])/2)
    return out,total

def slices(values,status,edges,index):
    n=len(edges[0])-1
    p=np.asarray(values,float);s=np.asarray(status)
    require(p.shape==s.shape==(n**3,) and np.isin(s,[0,1]).all() and
            np.isfinite(p[s==1]).all() and (p[s==1]>=0).all() and np.isnan(p[s==0]).all(),"physical slice support")
    require(0<=index<n,"slice index")
    return {AXES[a]:dict(horizontal_edges_cm=edges[h],vertical_edges_cm=edges[v],
              slice_value=map_plane(p,n,a,index),slice_status=map_plane(s,n,a,index),
              slice_center_cm=(edges[a][index]+edges[a][index+1])/2)
            for a in range(3) for h,v in [[j for j in range(3) if j!=a]]}

def plot_panels(maps, title, units, out, *, kind="emission", formats=("png",), dpi=160, decades=6, hybrid=False):
    """Reuse M11 log scaling/publication output; data are never clipped on disk."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from ..synth.plotting import log_layer, positive_peak, save_publication
    from ..synth.line_labels import format_line_text
    projected=kind!="slice"
    rows=3 if projected else 1
    fig,axs=plt.subplots(rows,3,figsize=(12,3.6*rows),squeeze=False,layout="constrained")
    fig.suptitle(format_line_text(title)+(" — optically thin hybrid, Uniform grid" if hybrid else " — optically thin PIE, Uniform grid"))
    try:
        keys=["slice_value"]
        if projected: keys+=["intrinsic_intensity" if kind=="emission" else "column_density","known_geometric_fraction"]
        labels=[units]
        if projected: labels+=["erg s$^{-1}$ cm$^{-2}$ sr$^{-1}$" if kind=="emission" else "cm$^{-2}$","Known eligible volume / geometric volume"]
        rowtitles=["Slice"]+(["Known LOS contribution","Known geometric coverage"] if projected else [])
        for row,key in enumerate(keys):
            peak=max(positive_peak(m[key]) for m in maps.values())
            for col,(los,m) in enumerate(maps.items()):
                ax=axs[row,col];h,v=[c for c in AXES if c!=los]
                x=m["horizontal_edges_cm"]/KPC;y=m["vertical_edges_cm"]/KPC;z=m[key]
                ax.set(xlabel=f"{h} (kpc)",ylabel=f"{v} (kpc)",aspect="equal")
                if row==0:
                    ax.set_title(f"{rowtitles[row]} {los} = {m['slice_center_cm']/KPC:.3g} kpc")
                else: ax.set_title(f"{rowtitles[row]} ({los})")
                if key=="known_geometric_fraction":
                    im=ax.pcolormesh(x,y,z,vmin=0,vmax=1,cmap="viridis",shading="flat",rasterized=True)
                else:
                    im=log_layer(ax,x,y,z,peak=peak,decades=decades,cmap="inferno",invalid_color="#d0d0d0")
                    if row==0:
                        # Distinguish unsupported and invalid from excluded gray.
                        status=m["slice_status"]
                        if np.any((status==2)|(status==3)|(status==4)):
                            overlay=np.ma.masked_where(~np.isin(status,[2,3,4]),status-2)
                            ax.pcolormesh(x,y,overlay,cmap=ListedColormap(["#b7a1d6","#d95b5b","#efad4c"]),vmin=-.5,vmax=2.5,rasterized=True,shading="flat")
                    if not np.isfinite(z).any():
                        ax.text(.5,.5,"No supported samples",ha="center",va="center",transform=ax.transAxes,
                                bbox=dict(facecolor="white",edgecolor="none",alpha=.85))
            if peak>0 or key=="known_geometric_fraction":
                fig.colorbar(im,ax=axs[row,:].tolist(),label=labels[row],shrink=.89)
        fig.supxlabel("Black: calculated zero • gray: unavailable • lavender: unsupported • red: invalid • orange: partial (slice). "
                       "Projection is known contribution only; coverage shown below." if projected
                       else "Gray: unavailable; black: calculated zero",fontsize=9)
        save_publication(fig,out,dpi=dpi,formats=formats)
    finally: plt.close(fig)
