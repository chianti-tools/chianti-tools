"""Display-only helpers for publication figures; no modification of science arrays."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import warnings
import numpy as np
from .line_labels import format_line_label

# Forbidden labels are a presentation choice for familiar optical CEL ions.
# For ambiguous ions/lines, use standard spectroscopic notation without brackets.
# stage (not charge) used in ion_to_z_stage; explicit common wavelengths below.
_FORBIDDEN_LINES = {(8,3): (4364.45,4960.29,5008.24), (8,2):(3727.09,3729.88,7321.9,7332.2),
                    (7,2):(5756.2,6549.86,6585.27), (8,1):(6302.05,6365.54),
                    (16,2):(6718.29,6732.67,4069.75,4077.5), (16,3):(6313.8,9071.1,9533.2),
                    (10,3):(3869.86,3968.59), (18,3):(7137.8,7753.2), (18,4):(4712.7,4741.5)}
_SYMBOLS='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn'.split()

def pretty_line_label(ion,wavelength):
    """Vacuum wavelength in Å; bracket only recognized forbidden optical lines."""
    from .. import cie
    try: z,stage,_=cie.ion_to_z_stage(str(ion))
    except (ValueError,TypeError,KeyError): return f'{ion} {float(wavelength):g} Å'
    if not 1<=z<=len(_SYMBOLS): return f'{ion} {float(wavelength):g} Å'
    n=stage; roman=''
    for value,letter in ((10,'X'),(9,'IX'),(5,'V'),(4,'IV'),(1,'I')):
        q,n=divmod(n,value); roman+=q*letter
    label=f'{_SYMBOLS[z-1]} {roman}'
    # Also recognize the conventional air wavelengths of the named optical
    # BHW lines; do not replace the supplied numerical wavelength.
    nominal = {(8,3):(4363.,5007.), (7,2):(6584.,), (16,2):(6716.,6731.)}
    if (any(abs(float(wavelength)-w)<1 for w in _FORBIDDEN_LINES.get((z,stage),()))
            or any(abs(float(wavelength)-w)<.2 for w in nominal.get((z,stage),()))):
        label=f'[{label}]'
    return f'{label} {float(wavelength):g} Å'

def positive_peak(values):
    a=np.asarray(values); good=np.isfinite(a)&(a>0)
    return float(a[good].max()) if good.any() else 0.

def log_layer(ax,x,y,values,*,cmap='inferno',decades=5,peak=None,zero_color='black',invalid_color='lightgray'):
    """Distinct zero, invalid, and positive-under-range display colors."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm,ListedColormap
    a=np.asarray(values); peak=positive_peak(a) if peak is None else float(peak)
    if not np.isfinite(decades) or decades<=0: raise ValueError('decades must be positive')
    # Use a categorical underlay for zero and invalid, and mask all nonpositive
    # values in the science overlay. Values below the display floor use the
    # first colormap color, rather than changing the numerical data.
    backdrop=np.where(a==0,0,1)
    ax.pcolormesh(x,y,backdrop,cmap=ListedColormap([zero_color,invalid_color]),vmin=0,vmax=1,shading='flat',rasterized=True)
    base=plt.get_cmap(cmap)
    if hasattr(base,"with_extremes"): cm=base.with_extremes(bad=(0,0,0,0),under=base(0.0))
    else:  # compatibility with older Matplotlib
        cm=base.copy(); cm.set_bad((0,0,0,0)); cm.set_under(base(0.0))
    vmax=peak if peak>0 else 1.; vmin=vmax*10.**(-decades)
    if not 0<vmin<vmax: vmin=np.nextafter(vmax,0.)
    if vmin<=0: vmin=np.nextafter(0.,1.)
    return ax.pcolormesh(x,y,np.ma.masked_where(~np.isfinite(a)|(a<=0),a),norm=LogNorm(vmin=vmin,vmax=vmax),cmap=cm,shading='flat',rasterized=True)

def masked_moments(moment0,moment1,moment2,*,min_fraction=1e-3,min_power=0.):
    """Return masked display views using a relative and absolute Moment 0 cut."""
    if not np.isfinite([min_fraction,min_power]).all() or not 0<=min_fraction<=1 or min_power<0: raise ValueError('Invalid moment threshold')
    m0=np.asarray(moment0); cut=max(min_power,min_fraction*positive_peak(m0))
    mask=~np.isfinite(m0)|(m0<=0)|(m0<cut)
    return tuple(np.ma.masked_where(mask|~np.isfinite(a),a) for a in (moment1,moment2))

def save_publication(fig,out,*,dpi=300,formats=('png','pdf','eps')):
    """Tight hybrid PDF/PNG; EPS via pdftops Level 3, or direct raster EPS fallback.

    External converter is optional. Never use a Ghostscript EPS bounding box
    inferred from a large device page. Output format names are explicit.
    """
    dpi=int(dpi)
    if dpi<=0: raise ValueError('dpi must be positive')
    formats=tuple(formats)
    if not formats or any(x not in ('png','pdf','eps') for x in formats): raise ValueError('Unknown output format')
    out=Path(out)
    for ext in formats:
        if Path(str(out)+'.'+ext).exists(): raise FileExistsError(str(out)+'.'+ext)
    for ax in fig.axes:
        # Colorbars are QuadMesh collections, too. All QuadMeshes represent
        # image-like layers in these synthesis figures.
        from matplotlib.collections import QuadMesh
        for c in ax.collections:
            if isinstance(c,QuadMesh): c.set_rasterized(True)
    opts=dict(dpi=dpi,bbox_inches='tight',pad_inches=.02,facecolor='white')
    if 'png' in formats: fig.savefig(str(out)+'.png',**opts)
    with tempfile.TemporaryDirectory(prefix='ct-figure-') as tmp:
        pdf=Path(str(out)+'.pdf') if 'pdf' in formats else Path(tmp)/'figure.pdf'
        if 'pdf' in formats or 'eps' in formats: fig.savefig(pdf,format='pdf',**opts)
        if 'eps' in formats:
            eps=Path(str(out)+'.eps')
            converter=shutil.which('pdftops')
            if converter:
                temp=Path(tmp)/'figure.eps'
                subprocess.run([converter,'-eps','-level3',str(pdf),str(temp)],check=True,capture_output=True)
                # Reject missing or grossly incorrect bounding boxes. A tight
                # crop may differ by <1 inch from original canvas dimensions.
                with temp.open('rb') as stream: head=stream.read(8192).decode('ascii',errors='replace')
                import re
                box=re.search(r'^%%BoundingBox: (-?\d+) (-?\d+) (-?\d+) (-?\d+)',head,re.M)
                if not box: raise RuntimeError('Missing numeric EPS bounding box')
                x0,y0,x1,y1=map(int,box.groups()); w,h=fig.get_size_inches()*72
                if not (0<x1-x0<=w+72 and 0<y1-y0<=h+72): raise RuntimeError('Invalid EPS bounding box')
                shutil.copyfile(temp,eps)
            else:
                warnings.warn('pdftops unavailable: writing larger direct rasterized EPS',RuntimeWarning)
                # Matplotlib PS does not support transparency. The underlying
                # zero/invalid colors are drawn explicitly in log_layer.
                fig.savefig(eps,format='eps',**opts)

def plot_ppv_arrays(data, out, *, cmap='inferno', decades=3., moment_min_fraction=1e-3,
                    moment_min_power=0., zero_color='black', invalid_color='lightgray',
                    ion_labels='pretty', dpi=300, formats=('png',)):
    """Replot M11.8+ numerical NPZ arrays, without reading simulation or atomic data.

    Old NPZ products do not retain the exact integrated blue channel. For those
    files show the central saved channel, not a falsely reconstructed blue map.
    """
    import json
    import matplotlib.pyplot as plt
    from .readers._common import PC
    meta=json.loads(str(data['metadata_json'])); axis=str(data['los_axis']); ha,va=[c for c in 'xyz' if c!=axis]
    label=str(data['label']); unit=str(data['power_unit']); proxy=unit=='g'
    if not proxy and ion_labels=='pretty':
        display=format_line_label(label)
        label=display if display!=label else pretty_line_label(str(data['ion']),float(data['wavelength_A']))
        selection=meta.get('selection')
        if selection: label+=f" — selected CIE contribution ({selection['selection_provenance']['bounds']})"
    h,v=[np.asarray(data[k])/(1000*PC) for k in ('horizontal_edges_cm','vertical_edges_cm')]
    vel=np.asarray(data['velocity_edges_kms']); ce=np.asarray(data['channel_edges_kms']); maps=np.asarray(data['channel_maps']); plotv0,plotv1=ce[0],ce[-1]
    m0=data['moment0']; m1,m2=masked_moments(m0,data['moment1_kms'],data['moment2_kms'],min_fraction=moment_min_fraction,min_power=moment_min_power)
    def logimage(ax,x,y,z,peak=None):
        return log_layer(ax,x,y,z,cmap=cmap,decades=decades,peak=peak,zero_color=zero_color,invalid_color=invalid_color)
    def spatial(ax,title): ax.set(title=title,xlabel=f'{ha} (kpc)',ylabel=f'{va} (kpc)',aspect='equal')
    fig,axs=plt.subplots(2,3,figsize=(13,8),layout='constrained'); fig.suptitle(label+f' — LOS {axis}')
    for i,(z,name) in enumerate(zip([m0,m1,m2],['Moment 0','Moment 1 (km/s)','Moment 2 (km/s)'])):
        ax=axs[0,i]
        if i==0: im=logimage(ax,h,v,z)
        else:
            base=plt.get_cmap('RdBu_r' if i==1 else 'viridis')
            if hasattr(base,'with_extremes'): cm=base.with_extremes(bad=invalid_color)
            else:
                cm=base.copy(); cm.set_bad(invalid_color)
            im=ax.pcolormesh(h,v,z,cmap=cm,shading='flat',rasterized=True)
        spatial(ax,name); fig.colorbar(im,ax=ax)
    if 'blue_channel' in data:
        z=data['blue_channel']; lo,hi=data['blue_channel_bounds_kms']
    else:
        # Historical products: choose an actually retained interval.
        i=(len(maps)-1)//2; z=maps[i]; lo,hi=ce[i:i+2]
    ax=axs[1,0]; im=logimage(ax,h,v,z); spatial(ax,f'Channel {lo:g} to {hi:g} km/s'); fig.colorbar(im,ax=ax)
    ax=axs[1,1]; im=logimage(ax,data['pv_position_edges_cm']/(1000*PC),vel,data['pv_luminosity']/np.diff(vel)[:,None])
    ax.set(title=f"PV slit width {float(meta['slit_width_pc'])/1000:g} kpc",xlabel='Slit position (kpc)',ylabel='LOS velocity (km/s)',ylim=(plotv0,plotv1)); fig.colorbar(im,ax=ax)
    ax=axs[1,2]
    for k,name in [('profile_density','Full IFU'),('slit_profile_density','Slit')]:
        arr=data[k]; peak=positive_peak(arr); ax.stairs(arr/peak if peak else arr,vel,label=name)
    ax.set(title='Aperture profiles',xlabel='LOS velocity (km/s)',ylabel='Peak-normalized density',xlim=(plotv0,plotv1)); ax.legend()
    save_publication(fig,out,dpi=dpi,formats=formats); plt.close(fig)
    if len(maps)==0: return
    cols=min(3,len(maps)); rows=(len(maps)+cols-1)//cols
    fig,axs=plt.subplots(rows,cols,figsize=(3.4*cols,3.4*rows),squeeze=False,layout='constrained'); fig.suptitle(label+' — velocity channels')
    peak=positive_peak(maps)
    for i,ax in enumerate(axs.flat):
        if i>=len(maps): ax.set_visible(False); continue
        im=logimage(ax,h,v,maps[i],peak); spatial(ax,f'{ce[i]:g} to {ce[i+1]:g} km/s')
    fig.colorbar(im,ax=[ax for ax in axs.flat if ax.get_visible()],label='Integrated mass (g)' if proxy else 'Luminosity (erg/s)')
    save_publication(fig,str(out)+'_channels',dpi=dpi,formats=formats); plt.close(fig)
