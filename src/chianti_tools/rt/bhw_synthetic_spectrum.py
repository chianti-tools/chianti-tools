"""Spatially integrated selected optically thin line spectra from frozen powers.

No level or ion solver, radiation transport, velocity or instrumental model.
Band-integrated free-free data are not treated as a resolved continuum.
"""
import numpy as np
from .bhw_hybrid_emission import geometry, checked_power
from .bhw_pie_emission import DEFAULT_LINES, BANDS
from .bhw_hydrogenic_emission import LINES
from .hydrogenic_radiative import wavelength_vacuum_A

HC_EV_A = 12398.419843320026

def require(ok, message):
    if not ok:
        raise ValueError(message)

def close(a,b):
    require(np.allclose(a,b,rtol=2e-8,atol=0), "frozen power/volume identity")

def bin_lines(energy_eV, power, edges_eV):
    """Half-open energy bins (final edge included), no broadening or tail renormalization."""
    e,p,x=map(lambda a:np.asarray(a,float),(energy_eV,power,edges_eV))
    require(e.ndim==p.ndim==x.ndim==1 and e.shape==p.shape and len(x)>=2
            and all(np.isfinite(v).all() for v in (e,p,x)) and (e>0).all()
            and (p>=0).all() and x[0]>0 and (np.diff(x)>0).all(),"line/bin inputs")
    j=np.searchsorted(x,e,side='right')-1
    j[e==x[-1]]=len(x)-2
    ok=(j>=0)&(j<len(x)-1)
    b=np.bincount(j[ok],weights=p[ok],minlength=len(x)-1)
    lost=float(p[~ok].sum())
    close(b.sum()+lost,p.sum())
    return b,lost

def assemble(base,recovery,atomic):
    """Return component ledger and band ledger; zero-power unsupported rows explicitly marked."""
    n,_,cell_volume=geometry(base['edges_cm'],base['ids'])
    require(np.array_equal(base['ids'],recovery['ids']) and np.array_equal(base['edges_cm'],recovery['edges_cm']),"grid identity")
    total_volume=cell_volume*n**3
    leg=[(x[0],x[2],'legacy nominal transition wavelength (original air/vacuum convention)') for x in DEFAULT_LINES]
    rr=[(name,wavelength_vacuum_A(z,u,l),'accepted shell-degenerate vacuum wavelength') for name,z,u,l in LINES]
    xr=[(x['label'],x['wavelength_A'],'frozen D2 transition wavelength') for ion in atomic['ions'] for x in ion['components']]
    for labels,names in ((leg,base['legacy_line_names']),(rr,base['hydrogenic_lines']),(xr,base['d5c_line_names']),(rr,recovery['rr_names']),(xr,recovery['xray_names'])):
        require([x[0] for x in labels]==list(names),"line order")
    require(len(set(x[0] for x in leg+rr+xr))==len(leg+rr+xr),"duplicate line")
    out=[];bands=[]
    def line(meta,component,phase,policy,p,v):
        p,v=checked_power(p,v,(n**3,),cell_volume)
        name,wave,source=meta;L=float(p.sum());V=float(v.sum())
        out.append(dict(line=name,wavelength_A=wave,energy_eV=HC_EV_A/wave,wavelength_provenance=source,
                        component=component,phase=phase,policy=policy,power_erg_s=L,
                        supported_volume_cm3=V,geometric_fraction=V/total_volume,
                        status='supported_contribution' if V>0 else 'unavailable'))
    for k in ('power','volume'):
        close(base['legacy_line_'+k+('_erg_s' if k=='power' else '_cm3')],recovery['unchanged_legacy_line_'+k])
    close(base['d5c_xray_power_erg_s'].sum((0,1)),recovery['baseline_xray_power'])
    close(base['d5c_xray_known_volume_cm3'].sum((0,1)),recovery['baseline_xray_volume'])
    close(base['refreshed_hydrogenic_power_erg_s'][:,:,:,0].sum(0),recovery['baseline_RR_power'])
    close(base['refreshed_hydrogenic_known_volume_cm3'][:,:,:,0].sum(0),recovery['baseline_RR_volume'])
    for q in ('xray','RR'):
        for k in ('power','volume'):
            close(recovery['combined_sensitivity_'+q+'_'+k],sum(recovery[s+'_'+q+'_'+k] for s in ('baseline','hot_capped','residual_approx')))
    for i,phase in enumerate(('warm_PIE','hot_CIE')):
        for j,meta in enumerate(leg):line(meta,'legacy_excitation',phase,'baseline_scoped',base['legacy_line_power_erg_s'][i,:,j],base['legacy_line_volume_cm3'][i,:,j])
        for j,meta in enumerate(rr):
            for k,proc in enumerate(('RR','impact')):
                line(meta,proc,phase,'baseline_scoped',base['refreshed_hydrogenic_power_erg_s'][i,:,j,k],base['refreshed_hydrogenic_known_volume_cm3'][i,:,j,k])
        for j,meta in enumerate(xr):
            for k,pol in enumerate(('direct_node','sampled_interpolation')):
                line(meta,'finite_ion_excitation',phase,pol,base['d5c_xray_power_erg_s'][i,k,:,j],base['d5c_xray_known_volume_cm3'][i,k,:,j])
    for q,labels,proc in (('xray',xr,'finite_ion_excitation'),('RR',rr,'RR')):
        for pre,phase in (('hot_capped','hot_CIE'),('residual_approx','residual_approx_CIE')):
            for j,meta in enumerate(labels):
                line(meta,proc,phase,pre,recovery[pre+'_'+q+'_power'][:,j],recovery[pre+'_'+q+'_volume'][:,j])
    require(list(base['band_names'])==[v[0] for v in BANDS],"band identity")
    close(base['known_power_erg_s'],recovery['unchanged_D5d_continuum'])
    close(base['d5a_conditional_total_power_erg_s'],recovery['unchanged_D5a_conditional_continuum'])
    require(tuple(base['continuum_terms'])==('warm_PIE','hot_CIE_HHe','hot_CIE_bare_metals','residual_conditional_HHe'),"continuum terms")
    def band(j,phase,p,v,policy):
        name,lo,hi=BANDS[j]
        L=float(np.sum(p));V=None if v is None else float(np.sum(v))
        require(np.isfinite(p).all() and (p>=0).all() and np.isfinite(L),"band power")
        if v is not None:checked_power(p,v,(n**3,),cell_volume)
        bands.append(dict(band=name,lo_eV=lo,hi_eV=hi,phase=phase,policy=policy,power_erg_s=L,
                          band_mean_erg_s_eV=L/(hi-lo),supported_volume_cm3=V,
                          geometric_fraction=None if V is None else V/total_volume))
    for j in range(3):
        close(base['power_erg_s'][:3,:,j].sum(0),base['known_power_erg_s'][:,j])
        for i,phase in enumerate(base['continuum_terms'][:3]):
            band(j,str(phase),base['power_erg_s'][i,:,j],base['phase_term_volume_cm3'][i],'baseline_scoped_additive')
        band(j,'all_baseline',base['known_power_erg_s'][:,j],base['known_volume_cm3'],'baseline_total_not_additive')
        band(j,'D5a_conditional_total',recovery['unchanged_D5a_conditional_continuum'][:,j],None,'alternative_not_additive')
        band(j,'residual_bare_metal_FF',recovery['residual_bare_metal_FF_power'][:,j],recovery['residual_bare_metal_FF_volume'][:,j],'alternative_partial_not_additive')
    return out,bands
