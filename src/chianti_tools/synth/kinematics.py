"""Streaming phase-space and projected kinematics of selected optically thin lines.

Weighting is explicit: native volume, gas mass, or *calculated* CIE luminosity.
Temperature and radial-shell membership use original hydro cell centers/fields;
rectangular sky/depth windows use exact leaf overlap. No dense hydro grid, no
atomic recalculation, no implicit velocity or intensity cut. This module does
not model radiative transfer, relativistic shifts or unresolved turbulence.
"""
from dataclasses import dataclass
import numpy as np
from .. import cie
from .model import _WEIGHTS
from .spectra import _AMU
from .readers._common import PC, KB
from .phases import DEFAULT_PHASE_EDGES, STATUS, C_KMS, _fields, _edges as _positive_edges, phase_indices
from .multiresolution import _edges, _footprints
from .multiline_store import _results, _encode
from .multiline_products import _save_npz
from .native import _Depositor
from .stream import _size

# Barbani et al. (2026), A&A 711 A154, Table 2; Piana et al. (2026),
# A&A 715 A41, thermal phase classification. This is a diagnostic
# temperature definition, not a molecular or X-ray emissivity model.
BHW_PHASE_EDGES=(200.,1.6e4,1.16e6,5.8e6)


@dataclass(frozen=True)
class PhaseKinematics:
    """Numerical arrays and JSON-compatible metadata; see write_kinematics_npz.

    Pixel fields have order (weight, radial shell, temperature phase, y, x).
    Integrated fields omit the final two axes. Histograms contain integrated
    weights, not densities per dex. Empty kinematic bins have NaN moments.
    """
    arrays: dict
    metadata: dict


def _hist_indices(x, y, xe, ye):
    """Match np.histogram2d edge semantics, including the rightmost edge."""
    ix = np.searchsorted(xe, x, side='right') - 1
    iy = np.searchsorted(ye, y, side='right') - 1
    nx, ny = len(xe)-1, len(ye)-1
    ix[x == xe[-1]] = nx-1
    iy[y == ye[-1]] = ny-1
    valid = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny) & np.isfinite(x) & np.isfinite(y)
    return ix[valid]*ny + iy[valid], valid


def _hist_add(target, lost, x, y, xe, ye, weights):
    ids, good = _hist_indices(x, y, xe, ye)
    n = target.shape[-2]*target.shape[-1]
    for i, w in enumerate(weights):
        target[i] += np.bincount(ids, weights=w[good], minlength=n).reshape(target.shape[-2:])
        lost[i] += np.sum(w[~good], dtype=float)


def _merge(W, U, Q, index, weight, mean, m2):
    """Weighted parallel central-moment merge (stable even for narrow lines)."""
    active = weight > 0
    index, weight, mean, m2 = (a[active] for a in (index, weight, mean, m2))
    old = W[index]; new = old + weight
    delta = mean - U[index]
    Q[index] += m2 + delta**2 * (old/new)*weight
    U[index] += delta * (weight/new)
    W[index] = new


def _accumulate(W, U, Q, H, bins, inv, w, velocity, thermal_variance=None):
    # Anchor each local group at its first positive-weight velocity. This
    # avoids subtracting large raw second moments and gives exactly zero
    # variance for a truly coherent group (even at large systemic offset).
    good=w>0
    if not good.any(): return
    n=len(bins); inv=inv[good]; w=w[good]; velocity=velocity[good]
    weight=np.bincount(inv,weights=w,minlength=n)
    first=np.full(n,len(w),np.int64)
    np.minimum.at(first,inv,np.arange(len(w),dtype=np.int64))
    anchor=np.zeros(n); populated=first<len(w); anchor[populated]=velocity[first[populated]]
    dv=velocity-anchor[inv]
    offset=np.divide(np.bincount(inv,weights=w*dv,minlength=n),weight,out=np.zeros(n),where=weight>0)
    m2=np.bincount(inv,weights=w*(dv-offset[inv])**2,minlength=n)
    _merge(W,U,Q,bins,weight,anchor+offset,m2)
    if thermal_variance is not None:
        H[bins]+=np.bincount(inv,weights=w*thermal_variance[good],minlength=n)


def _variance(q, w):
    return np.divide(q, w, out=np.full_like(w,np.nan), where=w>0)


def _kin_hist(weight, shift, sigma, xe, ye):
    """Per-group pixel counts and weight in k-space; zero/outside retained."""
    shape = weight.shape[:-2]
    counts = np.zeros(shape+(len(xe)-1,len(ye)-1),np.int64)
    power = np.zeros_like(counts,dtype=float)
    missed_count = np.zeros(shape,np.int64)
    missed_weight = np.zeros(shape)
    zero_count = np.zeros(shape,np.int64)
    zero_weight = np.zeros(shape)
    for i in np.ndindex(shape):
        good = weight[i]>0
        w=weight[i][good]; x=np.abs(shift[i][good]); y=sigma[i][good]
        ids, valid = _hist_indices(x,y,xe,ye)
        counts[i] = np.bincount(ids,minlength=counts[i].size).reshape(counts[i].shape)
        power[i] = np.bincount(ids,weights=w[valid],minlength=counts[i].size).reshape(counts[i].shape)
        missed_count[i] = np.count_nonzero(~valid)
        missed_weight[i] = w[~valid].sum()
        zero = (x==0)|(y==0)
        zero_count[i] = np.count_nonzero(zero)
        zero_weight[i] = w[zero].sum()
    return counts,power,missed_count,missed_weight,zero_count,zero_weight


def phase_kinematics(results, *, horizontal_edges_cm, vertical_edges_cm, axis='z',
                     los_sign=1, systemic_velocity_kms=0., center_pc=(0.,0.,0.),
                     depth_cm=None, phase_edges=DEFAULT_PHASE_EDGES,
                     radial_edges_pc=(100.,1000.,10000.,50000.),
                     temperature_edges_K=None, density_edges_g_cm3=None,
                     pressure_edges_erg_cm3=None, radius_hist_edges_pc=None,
                     radial_velocity_edges_kms=None, kplot_edges_kms=None,
                     reference_scope='all', thermal=True, instrumental_fwhm_kms=0.,
                     rapid_fraction_c=.01, hot_temperature_K=1e9,
                     chunk_size=65536, pair_budget=262144, backend='python', threads=1,
                     max_output_bytes=512*1024**2, progress=None):
    """Evaluate phase diagrams, radial-shell budgets and projected k-plots in one pass.

    ``results`` yields tuples of SelectedEmission with common geometry and stable
    provenance (e.g. iter_multiline_store). Mass/volume references use all cells
    or the intersection of line selections (status != excluded) with
    reference_scope='common-selected'. They include unsupported cells in the
    chosen selection. Line weights are epsilon*dV for calculated statuses only;
    excluded and unsupported power is unknown, not a physical zero prediction.
    Shells and phases are half-open including a final unbounded shell/phase;
    shells use cell-center radii, not exact spherical fractions. Projected
    rectangular window overlap is exact for Cartesian leaf cells. Run leaf
    geometry qualification before processing. Positive LOS means recession.

    Intrinsic kinematics integrate the entire velocity distribution analytically
    (no finite PPV velocity bins). Weighted centroid/central variance are
    calculated with stable batch merging. Thermal line variance adds k_B*T/m_ion
    (original T; clipped cells rejected when thermal=True), plus optional
    constant Gaussian instrumental variance. Mass/volume have no line width.
    Histograms are source and aperture totals with explicit out-of-range budgets.
    K-plots contain both pixel-count and physical-weight distributions, plus
    omitted/zero diagnostics. No display cutoff is applied to science arrays.
    Only footprint enumeration may use the accepted native library; new moment
    accumulation is NumPy. The output memory guard is an array-size estimate,
    not an RSS limit. Optional progress callback receives processed cell count.
    """
    if axis not in ('x','y','z') or los_sign not in (-1,1): raise ValueError('Invalid LOS axis or sign')
    if reference_scope not in ('all','common-selected'): raise ValueError('Invalid reference_scope')
    center=np.asarray(center_pc,float)*PC
    if center.shape!=(3,) or not np.isfinite(center).all(): raise ValueError('Invalid center_pc')
    if not np.isfinite([systemic_velocity_kms,instrumental_fwhm_kms,rapid_fraction_c,hot_temperature_K]).all() or instrumental_fwhm_kms<0 or not 0<rapid_fraction_c<=1 or hot_temperature_K<=0: raise ValueError('Invalid kinematic limits')
    he,ve=_edges(horizontal_edges_cm),_edges(vertical_edges_cm)
    depth=None if depth_cm is None else tuple(_edges(depth_cm))
    if depth is not None and len(depth)!=2: raise ValueError('depth_cm needs two edges')
    pe,re=_positive_edges(phase_edges),_positive_edges(radial_edges_pc)
    def hist_edges(value,default,positive=False):
        a=_edges(default if value is None else value)
        if positive and np.any(a<=0): raise ValueError('Log histogram edges must be positive')
        return a
    te=hist_edges(temperature_edges_K,np.geomspace(1e0,1e11,111),True)
    de=hist_edges(density_edges_g_cm3,np.geomspace(1e-32,1e-18,113),True)
    pre=hist_edges(pressure_edges_erg_cm3,np.geomspace(1e-24,1e-4,101),True)
    rhe=hist_edges(radius_hist_edges_pc,np.r_[0.,np.geomspace(.01,1e5,106)])
    if rhe[0]<0: raise ValueError('Radius histogram cannot start below zero')
    rv_default=np.geomspace(.1,1e5,101)
    rve=hist_edges(radial_velocity_edges_kms,np.r_[-rv_default[::-1],0.,rv_default])
    ke=hist_edges(kplot_edges_kms,np.geomspace(.1,1e5,121),True)
    size,budget=_size(chunk_size),_size(pair_budget); dep=_Depositor(backend,threads)
    npix=(len(he)-1)*(len(ve)-1); ns,np_=len(re)+1,len(pe)+1; ng=ns*np_
    h,v=[i for i in range(3) if 'xyz'[i]!=axis]; d='xyz'.index(axis)
    nstatus=len(STATUS); count=0
    definitions=(('temperature_density',te,de),('temperature_pressure',te,pre),('radius_radial_velocity',rhe,rve))
    for values in results:
        rs=_results(values); c=rs[0].cells; n=len(c.cell_volume); nl=len(rs); nw=nl+2
        if not n: raise ValueError('Empty cell chunk')
        signature=_encode([r.provenance for r in rs]); t,mass,vol,speed,xyz=_fields(c)
        if count==0:
            prov=tuple(r.provenance for r in rs); first=signature; source=str(c.source); time=c.time_myr
            # Conservative upper estimate including final copies and both k-space histograms.
            estimate=8*(nw*ng*npix*10 + nw*ng*(len(ke)-1)**2*4 + 2*nw*sum((len(a)-1)*(len(b)-1) for _,a,b in definitions))
            if estimate>_size(max_output_bytes): raise ValueError(f'Kinematics output estimate {estimate} bytes exceeds max_output_bytes; reduce bins/phases/shells or raise the limit')
            W=np.zeros((nw,ng*npix)); U=np.zeros_like(W); Q=np.zeros_like(W); H=np.zeros_like(W)
            SW=np.zeros((nw,ng)); SU=np.zeros_like(SW); SQ=np.zeros_like(SW); SH=np.zeros_like(SW)
            totals=np.zeros((2,nw,ng)); missed=np.zeros((nw,ng)); rapid=np.zeros_like(totals); hot=np.zeros_like(totals)
            positive_counts=np.zeros((nl,ng),np.int64); zero_counts=np.zeros_like(positive_counts)
            statuses=np.zeros((nl,ng*nstatus),np.int64); sm=np.zeros((2,nl,ng*nstatus)); sv=np.zeros_like(sm)
            counts=np.zeros(ng,np.int64); hydro_mass=np.zeros((2,ng)); hydro_vol=np.zeros_like(hydro_mass)
            hist={name:np.zeros((2,nw,len(a)-1,len(b)-1)) for name,a,b in definitions}; hist_lost={name:np.zeros((2,nw)) for name,_,_ in definitions}
            ion_mass=np.asarray([_WEIGHTS[cie.ion_to_z_stage(p['ion'])[0]]*_AMU for p in prov])
        elif signature!=first or str(c.source)!=source or c.time_myr!=time:
            raise ValueError('Inconsistent ordered line provenance or snapshot identity')
        if thermal and any(np.any(np.isin(r.status,[4,5]) & (r.contribution>0)) for r in rs):
            raise ValueError('Thermal broadening of clipped-cell emissivities is not qualified; use thermal=False')
        count+=n
        x=[a-center[i] for i,a in enumerate(xyz)]
        radius=np.hypot(np.hypot(x[0],x[1]),x[2]); rp=radius/PC
        vr=np.divide(sum(np.asarray(c.velocity_cm_s[i])*x[i] for i in range(3)),radius,
                     out=np.zeros_like(radius),where=radius>0)/1e5
        los=los_sign*np.asarray(c.velocity_cm_s[d])/1e5-systemic_velocity_kms
        phase=phase_indices(t,pe); shell=np.searchsorted(re,rp,side='right'); group=shell*np_+phase
        ref=np.ones(n,bool) if reference_scope=='all' else np.logical_and.reduce([r.status!=0 for r in rs])
        weights=np.stack([vol*ref,mass*ref]+[r.contribution*vol for r in rs])
        if not np.isfinite(weights).all() or not np.isfinite(vr).all() or not np.isfinite(los).all(): raise ValueError('Nonfinite kinematic weight or velocity')
        counts+=np.bincount(group,minlength=ng)
        for j,r in enumerate(rs):
            statuses[j]+=np.bincount(group*nstatus+r.status,minlength=ng*nstatus)
            known=np.isin(r.status,[1,4,5]); positive=known & (r.emissivity>0); zero=known & (r.emissivity==0)
            positive_counts[j]+=np.bincount(group[positive],minlength=ng)
            zero_counts[j]+=np.bincount(group[zero],minlength=ng)
        for start in range(0,n,size):
            sl=slice(start,start+size); volume,frac,miss,pairs=_footprints(c,sl,he,ve,h,v,d,depth,budget,dep)
            g=group[sl]; w=weights[:,sl]
            source_bins,source_inv=np.unique(g,return_inverse=True)
            for j in range(nw):
                tv=None if j<2 else (KB*t[sl]/ion_mass[j-2]/1e10 if thermal else np.zeros_like(t[sl]))
                _accumulate(SW[j],SU[j],SQ[j],SH[j],source_bins,source_inv,w[j],los[sl],tv)
            for scope, factor in enumerate((np.ones_like(frac),frac)):
                ww=w*factor
                hydro_mass[scope]+=np.bincount(g,weights=mass[sl]*factor,minlength=ng)
                hydro_vol[scope]+=np.bincount(g,weights=vol[sl]*factor,minlength=ng)
                for j,r in enumerate(rs):
                    ix=g*nstatus+r.status[sl]
                    sm[scope,j]+=np.bincount(ix,weights=mass[sl]*factor,minlength=ng*nstatus)
                    sv[scope,j]+=np.bincount(ix,weights=vol[sl]*factor,minlength=ng*nstatus)
                fast=speed[sl]>=rapid_fraction_c*C_KMS; veryhot=t[sl]>=hot_temperature_K
                for j in range(nw):
                    totals[scope,j]+=np.bincount(g,weights=ww[j],minlength=ng)
                    rapid[scope,j]+=np.bincount(g[fast],weights=ww[j,fast],minlength=ng)
                    hot[scope,j]+=np.bincount(g[veryhot],weights=ww[j,veryhot],minlength=ng)
                    if scope==0: missed[j]+=np.bincount(g,weights=w[j]*miss,minlength=ng)
                for (name,ea,eb),(a,b) in zip(definitions,((t[sl],c.mass_density[sl]),(t[sl],c.pressure[sl]),(rp[sl],vr[sl]))):
                    _hist_add(hist[name][scope],hist_lost[name][scope],a,b,ea,eb,ww)
            for ids,pixel,dv in pairs:
                bins,inv=np.unique(g[ids]*npix+pixel,return_inverse=True)
                fraction=dv/volume[ids]; vv=los[sl][ids]; tt=t[sl][ids]
                for j in range(nw):
                    tv=None if j<2 else (KB*tt/ion_mass[j-2]/1e10 if thermal else np.zeros_like(tt))
                    _accumulate(W[j],U[j],Q[j],H[j],bins,inv,w[j,ids]*fraction,vv,tv)
        if progress is not None: progress(count)
    if count==0: raise ValueError('No input cells')
    # Convert central moment accumulators to stable variances and moments.
    shape=(nw,ns,np_,len(ve)-1,len(he)-1); W=W.reshape(shape); U=U.reshape(shape); Q=Q.reshape(shape); H=H.reshape(shape)
    weights_integrated=W.sum(axis=(-2,-1))
    uf=U.reshape(nw,ns,np_,npix); wf=W.reshape(nw,ns,np_,npix)
    anchor=np.take_along_axis(uf,np.argmax(wf>0,axis=-1)[...,None],axis=-1)[...,0]
    du=U-anchor[...,None,None]
    offset=np.divide((W*du).sum(axis=(-2,-1)),weights_integrated,out=np.zeros_like(weights_integrated),where=weights_integrated>0)
    aperture_mean=anchor+offset
    aperture_m2=(Q+W*(du-offset[...,None,None])**2).sum(axis=(-2,-1))
    del du
    aperture_thermal=_variance(H.sum(axis=(-2,-1)),weights_integrated)
    bulk=np.sqrt(_variance(Q,W)); ap_bulk=np.sqrt(_variance(aperture_m2,weights_integrated))
    thermal_var=_variance(H,W); thermal_var[:2]=np.nan; aperture_thermal[:2]=np.nan
    inst_var=instrumental_fwhm_kms**2/(8*np.log(2))
    line_sigma=np.sqrt(bulk**2+thermal_var+inst_var); ap_line=np.sqrt(ap_bulk**2+aperture_thermal+inst_var)
    source_bulk=np.sqrt(_variance(SQ,SW)); source_thermal=_variance(SH,SW); source_thermal[:2]=np.nan
    source_line=np.sqrt(source_bulk**2+source_thermal+inst_var); SU[SW==0]=np.nan
    U[W==0]=np.nan; aperture_mean[weights_integrated==0]=np.nan
    for weight, mean, sigma in ((W,U,bulk),(weights_integrated,aperture_mean,ap_bulk),(SW,SU,source_bulk)):
        active=weight>0
        if not np.isfinite(mean[active]).all() or not np.isfinite(sigma[active]).all(): raise ValueError("Nonfinite populated kinematic moments")
    if not np.isfinite(line_sigma[2:][W[2:]>0]).all() or not np.isfinite(source_line[2:][SW[2:]>0]).all() or not np.isfinite(ap_line[2:][weights_integrated[2:]>0]).all(): raise ValueError("Nonfinite populated line dispersion")
    arrays=dict(ions=np.asarray([p['ion'] for p in prov],dtype=str),wavelengths_A=np.asarray([p['matched_wavelength_A'] for p in prov]),
        weight_names=np.asarray(['volume','mass']+[f"{p['ion']} {p['matched_wavelength_A']:g} A" for p in prov]),
        weight_units=np.asarray(['cm^3','g']+['erg s^-1']*nl),scope_names=np.asarray(['source','aperture']),
        phase_edges_K=pe,radial_edges_pc=re,horizontal_edges_cm=he,vertical_edges_cm=ve,los_axis=axis,los_sign=los_sign,
        systemic_velocity_kms=systemic_velocity_kms,center_pc=center/PC,depth_cm=np.asarray(depth or [],float),
        temperature_edges_K=te,density_edges_g_cm3=de,pressure_edges_erg_cm3=pre,radius_hist_edges_pc=rhe,radial_velocity_edges_kms=rve,kplot_edges_kms=ke,
        status_codes=np.asarray(list(STATUS),np.uint8),status_names=np.asarray(list(STATUS.values())),
        source_cell_count=count,phase_shell_cells=counts.reshape(ns,np_),phase_shell_hydro_mass_g=hydro_mass.reshape(2,ns,np_),phase_shell_hydro_volume_cm3=hydro_vol.reshape(2,ns,np_),
        phase_shell_status_cells=statuses.reshape(nl,ns,np_,nstatus),phase_shell_positive_cells=positive_counts.reshape(nl,ns,np_),phase_shell_zero_calculated_cells=zero_counts.reshape(nl,ns,np_),phase_shell_status_mass_g=sm.reshape(2,nl,ns,np_,nstatus),phase_shell_status_volume_cm3=sv.reshape(2,nl,ns,np_,nstatus),
        phase_shell_weight=totals.reshape(2,nw,ns,np_),phase_shell_spatial_lost_weight=missed.reshape(nw,ns,np_),
        phase_shell_rapid_weight=rapid.reshape(2,nw,ns,np_),phase_shell_hot_weight=hot.reshape(2,nw,ns,np_),
        pixel_weight=W,pixel_velocity_offset_kms=U,pixel_centroid_kms=U+systemic_velocity_kms,pixel_bulk_sigma_kms=bulk,pixel_thermal_sigma_kms=np.sqrt(thermal_var),pixel_line_sigma_kms=line_sigma,
        aperture_weight=weights_integrated,aperture_velocity_offset_kms=aperture_mean,aperture_centroid_kms=aperture_mean+systemic_velocity_kms,aperture_bulk_sigma_kms=ap_bulk,
        aperture_thermal_sigma_kms=np.sqrt(aperture_thermal),aperture_line_sigma_kms=ap_line,
        source_weight=SW.reshape(nw,ns,np_),source_velocity_offset_kms=SU.reshape(nw,ns,np_),source_centroid_kms=SU.reshape(nw,ns,np_)+systemic_velocity_kms,
        source_bulk_sigma_kms=source_bulk.reshape(nw,ns,np_),source_thermal_sigma_kms=np.sqrt(source_thermal.reshape(nw,ns,np_)),source_line_sigma_kms=source_line.reshape(nw,ns,np_))
    for name in hist:
        arrays['hist_'+name]=hist[name]; arrays['hist_'+name+'_outside_weight']=hist_lost[name]
    # Bulk k-plot for all weights; line k-plot only for emission weights.
    for kind,w,shift,sigma in (('bulk',W,U,bulk),('line',W[2:],U[2:],line_sigma[2:])):
        outputs=_kin_hist(w,shift,sigma,ke,ke)
        for key,value in zip(('pixel_counts','weight','outside_pixels','outside_weight','zero_pixels','zero_weight'),outputs): arrays[f'kplot_{kind}_{key}']=value
    # Invalid moments are explicitly NaN, but weights and budget arrays must be finite/nonnegative.
    for k,a in arrays.items():
        if isinstance(a,np.ndarray) and a.dtype.kind in 'fi' and ('weight' in k or 'mass_g' in k or 'volume_cm3' in k):
            if not np.isfinite(a).all() or np.any(a<0): raise ValueError(f'Nonfinite or negative diagnostic weights: {k}')
    metadata=dict(schema='chianti-tools-phase-kinematics-v1',source=source,time_myr=time,line_provenance=prov,
        cells=count,reference_scope=reference_scope,thermal=bool(thermal),instrumental_fwhm_kms=float(instrumental_fwhm_kms),
        rapid_fraction_c=float(rapid_fraction_c),hot_temperature_K=float(hot_temperature_K),deposition=dep.provenance(),
        selection_geometry='half-open center radial shells and hydro-temperature phases; exact rectangular sky/depth cell overlap',
        power_semantics='selected calculated contribution only; excluded and unsupported line power unknown',
        moment_semantics='analytic infinite velocity window; bulk central dispersion, line adds thermal and optional constant Gaussian instrumental variance; no PSF or subgrid turbulence',
        histogram_semantics='integrated weights per physical bin; outside weights reported; k-space zeros are part of outside, not added twice',
        pixel_axes='weight, radial shell, temperature phase, vertical, horizontal',histogram_axes='scope, weight, first coordinate, second coordinate')
    return PhaseKinematics(arrays,metadata)


def write_kinematics_npz(filename, product):
    """Write pickle-free, atomic, no-overwrite numerical phase/kinematic products."""
    if not isinstance(product,PhaseKinematics): raise TypeError('Expected PhaseKinematics')
    return _save_npz(filename,**product.arrays,metadata_json=_encode(product.metadata))
