"""M12.10.4 direct ten-element bound-free opacity and bounded PIE feedback.

No new atomic fits. The primary-energy branch adapter requires no dense FS10
band preparation; secondaries, diffuse radiation, and thermal update disabled.
"""
from pathlib import Path
import json
import numpy as np
from .radial_energy import PreparedRadialEnergy,_TABLE2
from .spectral import PhotoCrossSections
from .auger import AugerProbabilities
from .state import PlasmaState,RadiationField
from .electron_rates import ElectronRateTable
from .state import IonLayout
LAYOUT=IonLayout((1,2,8))
from .cooling_table import WARM_LAYOUT
from .equilibrium import solve_equilibrium
from .bhw_adaptive_shielding import ion_density
from .amr_spectral import FixedIonicState

class PreparedBoundFreeBranches:
    """Accepted Verner + Auger on the same threshold-aligned grid; no FS10 bands."""
    def __init__(self,atomic,layout,grid,*,library=None,allow_missing_auger_single=False):
        if allow_missing_auger_single is not True:raise ValueError('explicit missing Auger single-ionization approximation required')
        self.energy=PreparedRadialEnergy(atomic,layout,grid,mode='primary',library=library)
        data=PhotoCrossSections(atomic);ap=AugerProbabilities(Path(atomic)/'auger/table2')
        if ap.sha256!=_TABLE2:raise ValueError('unqualified Auger input')
        self.branches=ap.kernels(data,layout,self.energy.grid,missing='single',library=library)
        if (self.branches.base.source_sha256!=self.energy.opacity.source_sha256 or
            not np.array_equal(self.branches.base.sigma_cm2,self.energy.opacity.sigma_cm2)):
            raise ValueError('opacity/branch atomic identity')
    @property
    def grid(self):return self.energy.grid
    @property
    def layout(self):return self.energy.opacity.layout

def packed_indices(layout,subset):
    return np.array([layout.stage_index(z,q) for z in subset.atomic_numbers for q in range(z+1)])

def prepare_rates(atomic,T,warm,abundance):
    """Keep HHeO extended-rate policy unchanged. Metals use frozen table
    inside its domain; outside it use explicit endpoint coefficients, with
    D5e6e analytic links at high T only for complete elements. No T clipping
    of plasma or replacement with endpoint fractions.
    """
    from .. import cie
    from . import high_temperature_data as data,high_temperature_policy as policy
    from .amr_applications import extended_rate_table
    T=np.asarray(T,float)
    if T.ndim!=1 or not len(T) or not np.all(np.isfinite(T)&(T>0)) or warm.layout!=WARM_LAYOUT:
        raise ValueError('finite T and frozen ten-element table required')
    ts=np.unique(T)
    if len(ts)==1:ts=np.r_[ts,ts[0]*1.00001]
    lo,hi=warm.temperature_K[[0,-1]]
    tc=np.clip(ts,lo,hi)
    c,r=warm.evaluate_balance(tc);_,rr,dr=warm.evaluate(tc)
    # Encode effective total override as the RR+DR balance (keep genuine
    # RR/DR components from the frozen table for supported rows).
    total=np.zeros_like(c)
    for z in WARM_LAYOUT.atomic_numbers:
        for q in range(1,z+1):total[:,WARM_LAYOUT.stage_index(z,q)]=r[:,WARM_LAYOUT.stage_index(z,q)]
    d=data.load(atomic,confirm_private_approximate=True);model=d.model(WARM_LAYOUT,abundance)
    code=np.zeros((len(ts),len(WARM_LAYOUT.atomic_numbers)),np.uint8)
    outside=(ts<lo)|(ts>hi);hot=(ts>hi)&(ts>=policy.SEAM)
    bridge=(ts>max(hi,1e8))&(ts<policy.SEAM)
    for iz,z in enumerate(WARM_LAYOUT.atomic_numbers):
        if z in LAYOUT.atomic_numbers:continue
        code[outside,iz]=1
        if z not in model.complete:continue
        code[bridge,iz]=4
        code[hot,iz]=2;code[hot&(ts>policy.LIMIT),iz]=3
        for q in range(z):
            i=WARM_LAYOUT.stage_index(z,q)
            col,radfit,hdr,ratio=model.links[z,q]
            if np.any(bridge):
                c[bridge,i]=[cie._col_rate(t,col) for t in ts[bridge]]
                rr[bridge,i+1]=[cie._rr_rate(t,radfit) for t in ts[bridge]]
                dr[bridge,i+1]=[cie._hdr_rate(t,hdr) if q+1<z else 0. for t in ts[bridge]]
                total[bridge,i+1]=rr[bridge,i+1]+dr[bridge,i+1]
            if np.any(hot):
                a,b,rad,die=policy.logs(np.minimum(ts[hot],policy.LIMIT),col,radfit,hdr,ratio)
                c[hot,i]=np.exp(a);rr[hot,i+1]=np.exp(rad);dr[hot,i+1]=np.exp(die);total[hot,i+1]=np.exp(b)
    # Existing H/He/O control and feedback use identical T-specific coefficients.
    h=extended_rate_table(atomic,ts);ix=packed_indices(WARM_LAYOUT,LAYOUT)
    np.testing.assert_array_equal(h.temperature_K,ts)
    c[:,ix]=h.collisional_cm3_s;rr[:,ix]=h.rr_cm3_s;dr[:,ix]=h.dr_cm3_s;total[:,ix]=0
    provenance=json.dumps(dict(provider='M12.10.4 fixed-T mixed supported/approximate',
        warm_provenance=warm.provenance,warm_bounds_K=[float(lo),float(hi)],HHeO=h.provenance,
        metal_policy='frozen table in domain; endpoint coefficients outside; complete restored legacy DI/RR/HDR bridge >1e8 K and D5e6e analytical at >= seam; coefficients capped above limit',
        complete_D5e6e=list(model.complete),high_temperature_manifest=data.MANIFEST_SHA256,
        codes={'0':'table or inherited HHeO','1':'metal endpoint coefficients','2':'metal D5e6e','3':'metal D5e6e endpoint coefficients','4':'metal legacy DI/RR/HDR bridge'},
        no_new_atomic_qualification=True),sort_keys=True)
    rt=ElectronRateTable(WARM_LAYOUT,ts,c,rr,dr,provenance,total)
    return rt,code[np.searchsorted(ts,T)]

def fixed_population(mesh,T,nh,ab,rates,prep,src,tau,origin,*,library=None,batch=64,return_electron_density=False):
    """One-way full-layout PIE on the explicitly supplied control field."""
    area=4*np.pi*np.sum((mesh.centers_cm-origin)**2,axis=1)
    if np.any(area<=0) or tau.shape!=(len(T),len(src.photon_rate_s)) or np.any(tau<0) or not np.isfinite(tau).all():raise ValueError('control field')
    f=[];charge=[];ne=[]
    for i in range(0,len(T),batch):
        sl=slice(i,i+batch);att=np.exp(-tau[sl])/area[sl,None]
        rf=RadiationField(src.grid.edges_eV,att*src.photon_rate_s,att*src.luminosity_erg_s)
        adj,jump=prep.branches.rates(rf,library=library);c,r=rates.evaluate_balance(T[sl])
        eq=solve_equilibrium(rates.layout,T[sl],nh[sl],ab,c,r,photoionization_s=adj,
            upward_jumps=prep.branches.upward_jumps,jump_rates_s=jump if prep.branches.upward_jumps else None,
            library=library,tolerance=1e-13)
        f.append(eq.state.fractions);charge.append(eq.relative_charge_error);ne.append(eq.electron_density_cm3)
    st=PlasmaState(rates.layout,T,nh,ab,np.concatenate(f))
    if np.max(np.concatenate(charge))>1e-7:raise ValueError('one-way charge closure')
    ne=np.concatenate(ne);chemistry(st,ne)
    result=FixedIonicState(mesh,st,mesh.ids)
    return (result,ne) if return_electron_density else result

def element_tau(columns,prep):
    """Additive optical-depth decomposition (not absorbed-energy attribution)."""
    c=np.asarray(columns,float)
    if c.ndim!=2 or c.shape[1]!=prep.layout.nstages or not np.all(np.isfinite(c)&(c>=0)):
        raise ValueError('ionic columns')
    sig=prep.energy.opacity.sigma_cm2
    parts=np.stack([c[:,a:b]@sig[a:b] for a,b in zip(prep.layout.offsets[:-1],prep.layout.offsets[1:])],axis=1)
    total=c@sig
    np.testing.assert_allclose(parts.sum(1),total,rtol=2e-13,atol=1e-100)
    return total,parts

def chemistry(st,ne=None):
    d=ion_density(st);n=st.hydrogen_density_cm3
    target=n[:,None]*st.abundance_per_H
    actual=np.column_stack([d[:,a:b].sum(1) for a,b in zip(st.layout.offsets[:-1],st.layout.offsets[1:])])
    err=float(np.max(np.abs(actual-target)/np.maximum(target,1e-300)))
    charge=d@np.concatenate([np.arange(z+1) for z in st.layout.atomic_numbers])
    re=0. if ne is None else float(np.max(np.abs(charge-ne)/np.maximum(charge,1e-300)))
    if max(err,re)>2e-10:raise ValueError('chemical or charge closure')
    return dict(element_conservation=err,charge_conservation=re),charge
