"""Display-only plots from existing optically thin BHW products.

These functions read numeric results without rerunning equilibrium, emissivity
or PPV calculations. They do not change file names or scientific metadata.
"""
from pathlib import Path
import numpy as np
from ..synth.line_labels import format_line_label
from ..synth.plotting import save_publication, log_layer
from .bhw_pie_maps import plot_panels

KPC = 3.0856775814913673e21


def plot_hybrid_maps(maps, title, units, out, *, formats=("png",), dpi=160,
                     decades=6):
    """Render prepared hybrid maps with the original coverage qualification.

    Pass a descriptive title including the appropriate sensitivity qualifier
    for approximate products. Strict and approximate maps must stay separate.
    """
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    return plot_panels(maps, title, units, out, formats=formats, dpi=dpi,
                       decades=decades, hybrid=True)


def plot_velocity_profiles(path, out_dir, *, lines=None, formats=("png",), dpi=160):
    """Replot a saved velocity_profiles.npz; native IDs remain file stems.

    Bin-integrated power is divided only by the bin width. Do not normalize
    finite windows or include unprofiled/approximate contributions.
    """
    import matplotlib.pyplot as plt
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with np.load(path, allow_pickle=False) as data:
        names = list(map(str, data["line_names"]))
        phases = list(map(str, data["phase_names"]))
        axes = list(map(str, data["axes"]))
        edges = data["velocity_edges_km_s"]
        bulk = data["bulk_bin_power_erg_s"]
        thermal = data["thermal_bin_power_erg_s"]
    if (len(set(names)) != len(names) or axes != list("xyz")
            or phases != ["warm_PIE", "hot_CIE"]
            or edges.ndim != 1 or len(edges) < 2
            or not np.isfinite(edges).all() or not (np.diff(edges)>0).all()
            or bulk.shape != (2, 3, len(names), len(edges)-1)
            or thermal.shape != bulk.shape
            or not all(np.isfinite(a).all() and (a>=0).all() for a in (bulk, thermal))):
        raise ValueError("invalid BHW velocity profile product")
    chosen = names if lines is None else list(lines)
    if not set(chosen) <= set(names):
        raise ValueError("unknown line in requested profile selection")
    for name in chosen:
        if Path(name).name != name or name in (".", ".."):
            raise ValueError("invalid line file stem")
        j = names.index(name)
        fig, axs = plt.subplots(1, 3, figsize=(12, 4), layout="constrained", sharey=True)
        try:
            for ax, axis in enumerate(axs):
                for ph, (color, phase) in enumerate(zip(("#325d88", "#bc5430"), ("Warm PIE", "Hot CIE"))):
                    for arr, style, label in ((bulk, "--", "bulk"),
                                              (thermal, "-", "thermal + bulk")):
                        y = arr[ph, ax, j]/np.diff(edges)
                        if y.max() > 0:
                            axis.stairs(y, edges, color=color, linestyle=style, label=f"{phase} {label}")
                axis.set(xlim=(edges[0], edges[-1]), xlabel="LOS velocity (km/s)",
                         title=f"+{axes[ax]} receding")
                if axis.has_data():
                    axis.legend(fontsize=6)
                else:
                    axis.text(.5, .5, "No positive supported profile", ha="center",
                              transform=axis.transAxes)
            axs[0].set_ylabel("Known luminosity (erg/s per km/s)")
            fig.suptitle(format_line_label(name)+" — frozen contributions; approximate additions excluded")
            save_publication(fig, out_dir/name, dpi=dpi, formats=formats)
        finally:
            plt.close(fig)


def plot_ppv_moments(moment_path, cube_path, out, *, formats=("png",), dpi=160,
                     decades=6):
    """Replot the analytic moment/coverage maps of an existing K5 PPV pair.

    The cube supplies axis and coordinate metadata, not recalculated moments.
    Use the corresponding moments and cube files for the same line and LOS.
    """
    import matplotlib.pyplot as plt
    with np.load(cube_path, allow_pickle=False) as cube:
        name = str(cube["line"])
        los = str(cube["los_axis"])
        axes = list(map(str, cube["sky_axes"]))
        edges = cube["spatial_edges_cm"]/KPC
    if (Path(moment_path).name != f"{name}_{los}_moments.npz"
            or Path(cube_path).name != f"{name}_{los}.npz"):
        raise ValueError("moment/cube pair must have matching canonical filenames")
    with np.load(moment_path, allow_pickle=False) as data:
        moments = data["analytic_moments"]
        intensity = data["analytic_surface_brightness_erg_s_cm2_sr"]
        coverage = data["kinematic_geometric_fraction"].sum(0)
    if (los not in "xyz" or len(los)!=1 or axes != [a for a in "xyz" if a!=los]
            or edges.ndim!=2 or edges.shape[0]!=2 or edges.shape[1]<2
            or not np.isfinite(edges).all() or not (np.diff(edges, axis=1)>0).all()
            or moments.shape != (3,5,edges.shape[1]-1,edges.shape[1]-1)
            or intensity.shape!=moments.shape[2:] or coverage.shape!=intensity.shape
            or not np.isfinite(coverage).all() or (coverage<0).any() or (coverage>1+2e-8).any()):
        raise ValueError("incompatible BHW moment/cube geometry or coverage")
    # The archived array order maps the first transverse axis horizontally.
    fig, axs = plt.subplots(1, 4, figsize=(15,4), layout="constrained")
    try:
        for i,(arr,label) in enumerate(zip(
                (intensity,moments[2,1],moments[2,4],coverage),
                ("Analytic M0 (erg/s/cm²/sr)", "M1 (km/s)", "M2 dispersion (km/s)",
                 "Kinematic known / geometric volume"))):
            ax=axs[i]
            if i==0:
                im=log_layer(ax,*edges,arr.T,cmap="magma",decades=decades)
            else:
                im=ax.pcolormesh(*edges,arr.T,shading="flat",
                                 cmap="RdBu_r" if i==1 else "viridis",
                                 vmin=0 if i==3 else None,vmax=1 if i==3 else None)
            fig.colorbar(im,ax=ax,shrink=.7)
            ax.set(title=label,xlabel=f"{axes[0]} (kpc)",ylabel=f"{axes[1]} (kpc)",aspect="equal")
        fig.suptitle(f"{format_line_label(name)} — LOS +{los}; known contributions only; thermal + bulk; approximate additions excluded")
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        save_publication(fig,out,dpi=dpi,formats=formats)
    finally:
        plt.close(fig)
