"""Publication plots from M11.10 numerical NPZ products, no synthesis required."""
import json
import numpy as np
from .plotting import pretty_line_label, log_layer, positive_peak, save_publication
from .kinematics import _hist_indices


def _phase_labels(edges):
    edges=np.asarray(edges,float)
    if not len(edges): return ['All T']
    return [f'T < {edges[0]:g} K']+[f'{lo:g} ≤ T < {hi:g} K' for lo,hi in zip(edges[:-1],edges[1:])]+[f'T ≥ {edges[-1]:g} K']


def _shell_labels(edges):
    edges=np.asarray(edges,float)/1000
    if not len(edges): return ['All radii']
    return [f'r < {edges[0]:g} kpc']+[f'{lo:g} ≤ r < {hi:g} kpc' for lo,hi in zip(edges[:-1],edges[1:])]+[f'r ≥ {edges[-1]:g} kpc']


def _levels(hist,edges,probabilities):
    """Binned highest-density-region contour thresholds in log10 space.

    Density is weight per log-area, even for nonuniform log edges. Returned
    thresholds are approximate after interpolation by a contour renderer.
    """
    area=np.outer(np.diff(np.log10(edges)),np.diff(np.log10(edges)))
    density=hist/area
    flat=density.ravel(); positive=flat>0
    if not positive.any(): return density,[]
    x=flat[positive]; w=hist.ravel()[positive]
    order=np.argsort(x)[::-1]; c=np.cumsum(w[order],dtype=float); c/=c[-1]
    values=sorted({float(x[order[min(np.searchsorted(c,p),len(c)-1)]]) for p in probabilities})
    return density,[z for z in values if 0<z<float(x.max())]


def plot_kinematics(data,out,*,weight_indices=None,scope='source',dispersion='bulk',
                    kplot_weighting='pixels',min_pixel_fraction=0.,probabilities=(.85,.92,.97),
                    products=('phase','kplot'),ratio=None,normalization='fraction',
                    cmap='inferno',decades=5.,zero_color='black',invalid_color='lightgray',common_scale=False,
                    dpi=300,formats=('png','pdf','eps'),kplot_limits=None,ion_labels='pretty'):
    """Plot phase diagrams and per-shell k-plots from saved arrays.

    Count-weighted k-space contours count valid projected pixels; physical
    weighting instead sums the corresponding pixel mass/volume/luminosity.
    Both use the selected weight to compute each pixel's velocity moments.
    Optional intensity threshold is per shell/phase peak and display-only.
    Zero shift/dispersion cannot be placed on log axes; omitted counts are
    annotated. Line dispersion adds thermal/instrumental terms, and mass and
    volume always use bulk dispersion. Ratios divide bin-integrated powers,
    not mean cell line ratios. No array mutation or atomic data needed.
    """
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    if scope not in ('source','aperture') or dispersion not in ('bulk','line') or kplot_weighting not in ('pixels','weight') or normalization not in ('fraction','integrated') or ion_labels not in ('pretty','internal'): raise ValueError('Invalid plotting option')
    if common_scale and normalization!='fraction': raise ValueError('Common color scale requires dimensionless fractions')
    if not 0<=min_pixel_fraction<=1 or not np.isfinite(min_pixel_fraction): raise ValueError('Invalid display threshold')
    if not probabilities or any(not 0<p<1 for p in probabilities): raise ValueError('Invalid contour probabilities')
    if not products or any(x not in ('phase','kplot') for x in products): raise ValueError('Invalid products')
    meta=json.loads(str(data['metadata_json']));
    if meta['schema']!='chianti-tools-phase-kinematics-v1': raise ValueError('Not an M11.10 NPZ product')
    ions=data['ions']; wave=data['wavelengths_A']; units=data['weight_units']; labels=['Volume weighted','Mass weighted']+[(pretty_line_label(i,w) if ion_labels=='pretty' else f'{i} {w:g} Å') for i,w in zip(ions,wave)]
    indices=list(range(1,len(labels))) if weight_indices is None else list(weight_indices)
    if not indices or len(set(indices))!=len(indices) or any(not isinstance(j,(int,np.integer)) or not 0<=j<len(labels) for j in indices): raise ValueError('Invalid weight indices')
    s=0 if scope=='source' else 1
    totals=data['phase_shell_weight'][s].sum(axis=(1,2)); refscope=meta['reference_scope']
    fixture=any(any(tag in str(p.get('kind','')).lower() for tag in ('artificial','synthetic','analytical','not cie')) for p in meta['line_provenance'])
    provenance_title='Synthetic/fixture weights (not physical CIE)' if fixture else 'Calculated line power only'
    prefix=f'{scope.capitalize()} phase distribution; hydro reference: {refscope}; {provenance_title}'
    def layer(ax,x,y,z,peak=None):
        return log_layer(ax,x,y,z.T,cmap=cmap,decades=decades,peak=peak,zero_color=zero_color,invalid_color=invalid_color)
    if 'phase' in products:
        specs=(('temperature_density','temperature_edges_K','density_edges_g_cm3',r'T (K)',r'$\rho$ (g cm$^{-3}$)','log','log'),
               ('temperature_pressure','temperature_edges_K','pressure_edges_erg_cm3',r'T (K)',r'P (erg cm$^{-3}$)','log','log'),
               ('radius_radial_velocity','radius_hist_edges_pc','radial_velocity_edges_kms',r'r (kpc)',r'$v_r$ (km s$^{-1}$)','symlog','symlog'))
        for name,xkey,ykey,xlabel,ylabel,xscale,yscale in specs:
            hist=data['hist_'+name][s]; missed=data['hist_'+name+'_outside_weight'][s]; x=data[xkey]; y=data[ykey]
            if name=='radius_radial_velocity': x=x/1000
            cols=min(3,len(indices)); rows=(len(indices)+cols-1)//cols
            fig,axs=plt.subplots(rows,cols,figsize=(4.4*cols,3.7*rows),squeeze=False,layout='constrained'); fig.suptitle(prefix)
            peak=max((positive_peak(hist[j])/totals[j] if totals[j]>0 else 0. for j in indices),default=0.) if common_scale else None
            for k,ax in enumerate(axs.flat):
                if k>=len(indices): ax.set_visible(False); continue
                j=indices[k]; a=hist[j]
                if normalization=='fraction' and totals[j]>0: a=a/totals[j]
                im=layer(ax,x,y,a,peak)
                outside=missed[j]/totals[j] if totals[j]>0 else 0.
                ax.set(title=f'{labels[j]}\nOutside bins: {outside:.2%}',xlabel=xlabel,ylabel=ylabel)
                if xscale=='symlog': ax.set_xscale('symlog',linthresh=max(x[x>0].min(),1e-12))
                else: ax.set_xscale(xscale)
                if yscale=='symlog': ax.set_yscale('symlog',linthresh=10.)
                else: ax.set_yscale(yscale)
                fig.colorbar(im,ax=ax,label='Fraction of total weight per bin' if normalization=='fraction' else f'{units[j]} per bin')
            save_publication(fig,str(out)+'_'+name,dpi=dpi,formats=formats); plt.close(fig)
    if ratio is not None:
        i,j=ratio
        if not (0<=i<len(ions) and 0<=j<len(ions) and i!=j): raise ValueError('Ratio requires two distinct zero-based line indices')
        h=data['hist_temperature_density'][s]; num,den=h[i+2],h[j+2]
        r=np.divide(num,den,out=np.full_like(num,np.nan),where=den>0)
        fig,ax=plt.subplots(figsize=(5.8,4.6),layout='constrained')
        im=layer(ax,data['temperature_edges_K'],data['density_edges_g_cm3'],r)
        ax.set(xscale='log',yscale='log',xlabel='T (K)',ylabel=r'$\rho$ (g cm$^{-3}$)',title=f'{labels[i+2]} / {labels[j+2]}\n{scope} calculated bin powers; denominator zero: undefined'+(' (fixture)' if fixture else ''))
        fig.colorbar(im,ax=ax,label='Luminosity ratio'); save_publication(fig,str(out)+f'_ratio_{i}_{j}',dpi=dpi,formats=formats); plt.close(fig)
    if 'kplot' not in products: return
    edges=data['kplot_edges_kms']; centers=np.sqrt(edges[:-1]*edges[1:]); ph=_phase_labels(data['phase_edges_K']); shells=_shell_labels(data['radial_edges_pc']); nphase=len(ph)
    cols=min(3,len(shells)); rows=(len(shells)+cols-1)//cols
    # Decompress only arrays needed for the plot. By default use saved k-space
    # histograms; for a display threshold recompute from exact saved moments.
    kinds={}; pw=shift=None; sigmas={}
    if min_pixel_fraction>0:
        pw=data['pixel_weight']; shift=data['pixel_velocity_offset_kms']
    if kplot_limits is None: kplot_limits=(edges[0],edges[-1])
    if not np.isfinite(kplot_limits).all() or not 0<kplot_limits[0]<kplot_limits[1]: raise ValueError('Invalid k-plot display limits')
    colors=[plt.get_cmap('tab10')(i%10) for i in range(nphase)]
    for j in indices:
        kind='bulk' if j<2 else dispersion
        jj=j if kind=='bulk' else j-2
        if kind not in kinds:
            kinds[kind]=(data[f'kplot_{kind}_'+('pixel_counts' if kplot_weighting=='pixels' else 'weight')],data[f'kplot_{kind}_outside_pixels'])
        hist,miss=kinds[kind]
        if pw is not None and kind not in sigmas: sigmas[kind]=data[f'pixel_{kind}_sigma_kms']
        fig,axs=plt.subplots(rows,cols,figsize=(4.1*cols,3.8*rows),squeeze=False,layout='constrained')
        levels_label='/'.join(f'{p*100:g}' for p in probabilities)
        fig.suptitle(f'{labels[j]} — LOS {str(data["los_axis"])}; {kind} dispersion; {kplot_weighting} HDR {levels_label}%\nRectangular aperture; crosses = integrated shell/phase moments'+(' — fixture' if fixture else ''))
        apv=data['aperture_velocity_offset_kms'][j]; aps=data[f'aperture_{kind}_sigma_kms'][j]
        for ir,ax in enumerate(axs.flat):
            if ir>=len(shells): ax.set_visible(False); continue
            outside=masked=0
            for ip,color in enumerate(colors):
                if pw is None: a=hist[jj,ir,ip].astype(float); outside+=int(miss[jj,ir,ip])
                else:
                    w=pw[j,ir,ip]; keep=(w>0)&(w>=min_pixel_fraction*positive_peak(w))
                    masked+=int(np.count_nonzero((w>0)&~keep))
                    xx=np.abs(shift[j,ir,ip][keep]); yy=sigmas[kind][j,ir,ip][keep]
                    ids,good=_hist_indices(xx,yy,edges,edges); outside+=int(np.count_nonzero(~good))
                    a=np.bincount(ids,weights=None if kplot_weighting=='pixels' else w[keep][good],minlength=(len(edges)-1)**2).reshape(len(edges)-1,len(edges)-1)
                if a.sum()>0:
                    density,levels=_levels(a,edges,probabilities)
                    if levels: ax.contour(centers,centers,density.T,levels=levels,colors=[color],linewidths=1.25)
                    else:
                        ix,iy=np.nonzero(a); ax.scatter(centers[ix],centers[iy],s=9,color=color,alpha=.75,rasterized=True)
                if np.isfinite([apv[ir,ip],aps[ir,ip]]).all() and abs(apv[ir,ip])>0 and aps[ir,ip]>0:
                    ax.scatter(abs(apv[ir,ip]),aps[ir,ip],marker='x',s=42,color=color,zorder=4)
            ax.axvline(100,color='.5',linestyle='--',linewidth=.7); ax.axhline(50,color='.5',linestyle='--',linewidth=.7)
            ax.plot(kplot_limits,kplot_limits,color='.7',linestyle=':',linewidth=.7)
            ax.set(xscale='log',yscale='log',xlim=kplot_limits,ylim=kplot_limits,aspect='equal',xlabel=r'$|\bar v_{\rm los}-v_{\rm sys}|$ (km s$^{-1}$)',ylabel=r'$\sigma_{\rm los}$ (km s$^{-1}$)',title=f'{shells[ir]}\nOutside log bins: {outside:,}; display cut: {masked:,}')
        handles=[Line2D([0],[0],color=color,label=label) for color,label in zip(colors,ph)]
        fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,-.025),ncol=min(3,nphase),fontsize=8)
        save_publication(fig,str(out)+f'_kplot_{j}',dpi=dpi,formats=formats); plt.close(fig)
