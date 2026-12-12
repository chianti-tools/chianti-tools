"""M12.5i.5 prescribed-state radial thermal cooling (not an applied energy budget).

Historical GF2012 uses the historical EOS, cutoff and abundance coverage.
Matched GF2012 and modern electron cooling share exactly the ten-element
populations, composition, temperature and ionic charge-balanced ne. No
ionization solve, cold interpolation, radiation field inference or thermal root.
"""
from dataclasses import replace
import numpy as np
from .state import PlasmaState
from .superwind_state import SuperwindState
from .superwind_audit import FLOOR_RTOL
from .cooling_comparison import compare_cooling, PROCESSES
from .thermal_losses import modern_thermal_losses

POLICIES = ('strict_warm', 'floor_boundary')


def radial_temperature_selection(snapshot, policy):
    """Return eligible mask and evaluation T; unevaluated temperatures are NaN.

    Boundary policy evaluates *all* 1e4 K floor-ambiguous cells at exactly
    1e4 K, including those slightly above the floor. Other warm cells keep T.
    A floor at a different temperature never licenses a cold extrapolation.
    """
    if not isinstance(snapshot, SuperwindState) or policy not in POLICIES:
        raise ValueError('require audited SuperwindState and explicit policy')
    t = snapshot.plasma_state.temperature_K
    warm = (t >= 1e4) & (t <= 1e8)
    boundary = snapshot.masks['floor_ambiguous'] & (abs(t/1e4-1) <= FLOOR_RTOL)
    selected = warm | boundary if policy == 'floor_boundary' else warm
    out = np.where(selected, t, np.nan)
    if policy == 'floor_boundary':
        out[boundary] = 1e4
    return selected, out


def integrate_radial_power(power, volume, evaluated):
    """Sum evaluated contributions only; return cumulative and evaluated sum.

    Unselected cells must be NaN, not physical zeros. A zero cumulative sum
    before the first evaluated cell is an empty sum, not a cooling prediction.
    Supports arbitrary trailing process or ion axes.
    """
    a, v, m = np.asarray(power,float), np.asarray(volume,float), np.asarray(evaluated)
    if (v.ndim != 1 or not len(v) or a.ndim < 1 or a.shape[0] != len(v) or
        m.dtype != bool or m.shape != v.shape or not np.isfinite(v).all() or
        np.any(v <= 0) or not np.isfinite(a[m]).all() or np.any(a[m] < 0) or
        not np.isnan(a[~m]).all()):
        raise ValueError('invalid radial power, volume or evaluated mask')
    x = np.zeros_like(a)
    x[m] = a[m]*v[m].reshape((-1,)+(1,)*(a.ndim-1))
    if not np.isfinite(x).all(): raise ValueError('nonrepresentable radial power integral')
    return np.cumsum(x,axis=0), np.sum(x,axis=0)


def historical_radial_cooling(snapshot, historical, config):
    """Reproduce the historical active diagnostic and printed-knot alternative.

    In the floor uncertainty band only, use the recorded active branch. The
    alternate printed-knot aggregate is counterfactual, not a rerun. All
    powers here use the original historical electron density and cooling factor.
    """
    s=snapshot.plasma_state; c=config['cooling']; nei=snapshot.ionization_mode=='nei'
    if (c['enable_cooling'] not in ('none','GnatFerland2012') or
        (c['enable_cooling']!='none' and c['cooling_mode']!=('ion_by_ion_NEI' if nei else 'ion_by_ion_CIE')) or
        c['use_G17_cold']!='false' or float(c['metallicity'])!=1 or
        not np.array_equal(historical.a,snapshot.abundance_30)):
        raise ValueError('unsupported historical cooling prescription')
    factor=float(c['cooling_factor'])
    if not np.isfinite(factor) or factor<0: raise ValueError('invalid historical factor')
    t=s.temperature_K; floor=max(historical.grid[0],float(c.get('Tfloor',0)))
    tc=np.maximum(t,historical.grid[0]); near=abs(t/floor-1)<=FLOOR_RTOL
    ten,extra=historical.nei(tc,s.fractions)
    lam=ten+extra if nei else historical.cie(tc)
    printed=lam if nei else historical.cie_printed(tc)
    active=(c['enable_cooling']!='none') & np.where(near,snapshot.masks['stored_cooling_active'],t>floor)
    fac=factor*s.hydrogen_density_cm3*snapshot.ne_historical_cm3
    return dict(stored_cooling=snapshot.diagnostics['cooling_rate'],
        stored_heating=snapshot.diagnostics['photoheating_rate'],
        stored_net=snapshot.diagnostics['net_heating_rate'],
        historical_cooling=np.where(active,fac*lam,0.),
        historical_printed_cooling=np.where(active,fac*printed,0.),
        historical_lambda=np.where(active,lam,0.),
        historical_printed_lambda=np.where(active,printed,0.),
        historical_active=active, historical_floor_conditional=near)


def _expand(values, mask):
    a=np.asarray(values,float)
    out=np.full((len(mask),)+a.shape[1:],np.nan)
    out[mask]=a
    return out


def _rel(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return float(np.max(np.abs(a-b)/np.maximum(np.maximum(abs(a),abs(b)),1e-300),initial=0.))


def compare_superwind_cooling(snapshot, gf, historical, config, *, modern=None):
    """Return historical diagnostics and two independent matched-state policies.

    ``modern`` is optional (warm low-density baseline table, recombination
    provider, continuum provider). Reuse the expensive baseline across all
    snapshots; compute RR/DR and Gaunt factors directly once per union of
    exact temperatures of both policies, without new interpolation. Missing
    atomic contributions remain explicit coverage masks. No modern output is
    generated when modern is None. Cell arrays use NaN for unevaluated cells;
    integrated sums and cumulative curves contain evaluated contributions only.
    """
    if not isinstance(snapshot,SuperwindState): raise TypeError('expected SuperwindState')
    s=snapshot.plasma_state; l=s.layout; v=snapshot.volume_cm3; mass=v*snapshot.density_g_cm3
    selections={p:radial_temperature_selection(snapshot,p) for p in POLICIES}
    historical_result=historical_radial_cooling(snapshot,historical,config)
    out=dict(historical=historical_result, policies={})
    if modern is not None:
        b,rec_provider,continuum=modern
        if b.layout!=l or b.density_cm3 is not None: raise ValueError('require matched low-density modern baseline')
        unique=np.unique(np.concatenate([t[m] for m,t in selections.values()]))
        if len(unique):
            rec=rec_provider.evaluate(l,unique,missing='partial',total_policy='omit')
            rec,used=continuum.apply_mao(rec,unavailable='derivative')
            gaunt,clip=continuum.gaunt_factor(l,unique,outside='clip')
            out['modern_source_sha256']=dict(b.source_sha256)|dict(rec.source_sha256)|dict(continuum.source_sha256)
    for policy,(m,t) in selections.items():
        result=dict(evaluated=m,evaluation_temperature_K=t,
                    boundary_substituted=m & (t!=s.temperature_K),
                    cumulative_volume_cm3=np.cumsum(np.where(m,v,0.)),
                    cumulative_mass_g=np.cumsum(np.where(m,mass,0.)),
                    coverage=dict(cells=int(m.sum()),total_cells=len(m),cell_fraction=float(m.mean()),
                        volume_fraction=float(v[m].sum()/v.sum()),mass_fraction=float(mass[m].sum()/mass.sum()),
                        complete=bool(m.all())),power={},coefficient={},cumulative={},integrated={},checks={})
        out['policies'][policy]=result
        # Historical powers are integrated on the identical selection but
        # retain the original historical temperatures and active branch.
        for name in ('stored_cooling','historical_cooling','historical_printed_cooling','stored_heating'):
            result['power'][name]=np.where(m,historical_result[name],np.nan)
        if m.any():
            st=PlasmaState(l,t[m],s.hydrogen_density_cm3[m],s.abundance_per_H,s.fractions[m],
                           'external' if policy=='floor_boundary' else 'hydro')
            kw={}
            if modern is not None:
                i=np.searchsorted(unique,t[m]); r=replace(rec,temperature_K=t[m],
                    **{k:getattr(rec,k)[i] for k in ('rr_rate','dr_rate','rr_loss','dr_loss')})
                kw=dict(baseline=b,recombination=r,gaunt=gaunt[i],mao_used=used[i],gaunt_outside=clip[i])
            d=compare_cooling(st,gf,abundance_30=snapshot.abundance_30,**kw)
            factor=d['electron_density_cm3']*st.hydrogen_density_cm3
            result['checks']['charge_error']=_rel(d['electron_density_cm3'],snapshot.ne_ionic_cm3[m])
            ref=gf.prepare_table(l).volume_rates(st)
            result['checks']['gf_api_error']=_rel(d['gf_same']*factor,ref.total_power)
            result['checks']['gf_contraction_error']=max(_rel(d['gf_ion'].sum(1),d['gf_same']),_rel(d['gf_element'].sum(1),d['gf_same']))
            for name in ('gf_same','gf_published','gf_published_30','gf_same_plus_published_extra','gf_ion','gf_element','modern_total','modern_process','modern_element','modern_ion'):
                if name in d:
                    x=d[name];result['coefficient'][name]=_expand(x,m)
                    result['power'][name]=_expand(x*factor.reshape((-1,)+(1,)*(x.ndim-1)),m)
            if modern is not None:
                ref=modern_thermal_losses(st,b,r,gaunt_factor=gaunt[i])
                result['checks']['modern_api_error']=_rel(d['modern_total']*factor,ref.electron_cooling)
                result['checks']['modern_contraction_error']=max(_rel(d['modern_ion'].sum((1,2)),d['modern_total']),_rel(d['modern_element'].sum((1,2)),d['modern_total']),_rel(d['modern_process'].sum(1),d['modern_total']))
                result['ratio']=_expand(d['ratio'],m)
                result['atomic_masks']={k:d[k] for k in ('missing_cel','partial_cel','missing_moment','total_override')}
                for k in ('mao_used','gaunt_outside'):
                    # Cell masks are defined only where evaluated; the separate
                    # evaluated mask is mandatory for interpreting these arrays.
                    x=np.zeros((len(m),l.nstages),bool);x[m]=d[k];result['atomic_masks'][k]=x
        else:
            for name,shape in [('gf_same',()),('gf_published',()),('gf_published_30',()),('gf_same_plus_published_extra',()),('gf_ion',(l.nstages,)),('gf_element',(len(l.atomic_numbers),))]+([] if modern is None else [('modern_total',()),('modern_process',(6,)),('modern_element',(len(l.atomic_numbers),6)),('modern_ion',(l.nstages,6))]):
                result['coefficient'][name]=np.full((len(m),)+shape,np.nan);result['power'][name]=np.full((len(m),)+shape,np.nan)
            if modern is not None: result['ratio']=np.full(len(m),np.nan)
        for name,p in result['power'].items():
            # Avoid materializing cumulative ion-by-process tensors; preserve
            # their integrated budgets and final radial power arrays instead.
            if p.ndim<=2 and name not in ('gf_ion','gf_element'):
                cum,total=integrate_radial_power(p,v,m);result['cumulative'][name]=cum
            else:
                total=np.tensordot(v[m],p[m],axes=(0,0))
            if not np.isfinite(total).all(): raise ValueError('nonrepresentable integrated power')
            result['integrated'][name]=total
        result['checks']['integral_error']=max((_rel(x[-1],result['integrated'][k]) for k,x in result['cumulative'].items()),default=0.)
    return out
