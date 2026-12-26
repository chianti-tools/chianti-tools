"""M12.10.3 threshold-aligned frequency refinement and spectral comparisons.

Reuse accepted midpoint cross sections and independently integrated SED
photon/energy moments. Adaptive indicators estimate quadrature differences
on a fixed pilot column ensemble, not an error bound or a new atomic model.
"""
import numpy as np
from .energy import EnergyGrid
from .sed import EV_ERG
from .state import RadiationField,PlasmaState


def source_grid(data,layout,sed,requested,mandatory=(),*,include_sed_knots=False,band=(13.6,13600.)):
    if not isinstance(requested,(int,np.integer)) or isinstance(requested,bool) or not 1<=requested<=4096:
        raise ValueError("requested groups outside 1..4096")
    g=EnergyGrid.logarithmic(*band,requested,thresholds_eV=data.thresholds(layout,model="subshell")).with_thresholds(mandatory)
    return g.with_thresholds(sed.energy_eV) if include_sed_knots else g


def source_check(src,sed):
    lo,hi=src.grid.edges_eV[[0,-1]]
    np.testing.assert_allclose(src.photon_rate_s.sum(),sed.photon_rate(lo,hi),rtol=2e-11,atol=0)
    np.testing.assert_allclose(src.luminosity_erg_s.sum(),sed.ionizing_luminosity(lo,hi),rtol=2e-11,atol=0)


def split_grid(grid,selected=None):
    e=grid.edges_eV;mid=np.sqrt(e[:-1])*np.sqrt(e[1:])
    if np.any((mid<=e[:-1])|(mid>=e[1:])):raise ValueError("nonrepresentable geometric midpoint")
    if selected is not None:mid=mid[np.asarray(selected,dtype=int)]
    return EnergyGrid(np.sort(np.r_[e,mid]))


def _two(a):
    return a.reshape(*a.shape[:-1],-1,2).sum(-1)


def _indicator(coarse,fine):
    # Normalize each physically supported ray/channel by its total (larger
    # scale), not by its small individual group. Both-zero contributes zero.
    den=np.maximum(np.sum(np.abs(coarse),axis=-1),np.sum(np.abs(fine),axis=-1))
    return np.divide(np.abs(coarse-fine),den[...,None],out=np.zeros_like(coarse),where=den[...,None]>0).reshape(-1,coarse.shape[-1]).max(0)


def refinement_scores(data,layout,sed,grid,columns,*,library=None):
    """One bisection error estimator using actual Verner opacity and SED.
    Photon and energy transmitted/absorbed contributions, photo rates and
    primary kinetic excess rates are normalized separately. Include thin
    (zero-column) control; no artificial opacity floor.
    """
    c=np.asarray(columns,float)
    if c.ndim!=2 or c.shape[1]!=layout.nstages or not np.isfinite(c).all() or np.any(c<0) or len(c)>256:
        raise ValueError("pilot ionic column ensemble")
    c=np.vstack((np.zeros((1,layout.nstages)),c))
    fine=split_grid(grid)
    a=grid.bin(sed);b=fine.bin(sed)
    ka=data.kernels(layout,grid,model="subshell",library=library)
    kb=data.kernels(layout,fine,model="subshell",library=library)
    ta=c@ka.sigma_cm2;tb=c@kb.sigma_cm2
    if not np.isfinite(ta).all() or not np.isfinite(tb).all():raise ValueError("nonfinite pilot optical depths")
    xa=np.exp(-ta);xb=np.exp(-tb);scores=[]
    for ma,mb in ((a.photon_rate_s,b.photon_rate_s),(a.luminosity_erg_s,b.luminosity_erg_s)):
        scores+= [_indicator(xa*ma,_two(xb*mb)),_indicator(-np.expm1(-ta)*ma,_two(-np.expm1(-tb)*mb))]
    # Cross-section and excess contribution per ion with transmitted source
    # moments, same primary excess moment formula as accepted kernels.
    def rate_parts(k,s,x):
        q=x*s.photon_rate_s;L=x*s.luminosity_erg_s
        excess=np.maximum(L-q*(s.grid.edges_eV[:-1]*EV_ERG),0)
        return q[:,None,:]*k.sigma_cm2[None,:,:],q[:,None,:]*k.primary_excess_lower_erg_cm2[None,:,:]+excess[:,None,:]*k.sigma_cm2[None,:,:]
    ra,ha=rate_parts(ka,a,xa);rb,hb=rate_parts(kb,b,xb)
    scores += [_indicator(ra,_two(rb)),_indicator(ha,_two(hb))]
    return np.maximum.reduce(scores)


def adaptive_grid(data,layout,sed,base,columns,*,extra=256,tolerance=1e-5,library=None):
    if not isinstance(extra,int) or isinstance(extra,bool) or not 0<=extra<=2048 or not np.isfinite(tolerance) or tolerance<=0:
        raise ValueError("adaptive extra group budget/tolerance")
    # Preserve all original/atomic/FS10 boundaries; insert represented SED
    # sample knots (including support endpoints) before refining.
    grid=base.with_thresholds(sed.energy_eV);nstart=len(grid.edges_eV)-1
    remain=extra;history=[]
    while True:
        score=refinement_scores(data,layout,sed,grid,columns,library=library)
        eligible=np.flatnonzero(score>tolerance)
        take=min(remain,len(eligible),max(1,len(score)//4))
        history.append(dict(groups=len(score),max_indicator=float(score.max()),eligible=len(eligible),split=take))
        if not take:break
        order=np.lexsort((eligible,-score[eligible]))
        grid=split_grid(grid,eligible[order[:take]]);remain-=take
    if len(grid.edges_eV)-1>nstart+extra:raise ValueError("spectral budget")
    if not np.isin(base.edges_eV,grid.edges_eV).all():raise ValueError("lost threshold")
    return grid,history


def relative_l1(a,b,axis=None):
    a=np.asarray(a,float);b=np.asarray(b,float)
    if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all() or np.any(a<0) or np.any(b<0):
        raise ValueError("invalid comparison arrays")
    den=np.maximum(a.sum(axis=axis),b.sum(axis=axis))
    return np.divide(np.abs(a-b).sum(axis=axis),den,out=np.zeros_like(den,dtype=float),where=den>0)


def union_comparison(sed,edges_a,edges_b,tau_a,tau_b,*,batch=128):
    """Compare piecewise-constant group transmission over exact union intervals.

    Each partition represents the same continuous incident SED. Reintegrate
    it on the union, then apply the appropriate original group attenuation;
    no invented flat photon/energy distribution, and no interpolation of tau.
    Retain both source-normalized and absorption-relative error.
    """
    a=EnergyGrid(edges_a);b=EnergyGrid(edges_b)
    if not np.array_equal(a.edges_eV[[0,-1]],b.edges_eV[[0,-1]]):raise ValueError("comparison band")
    aa=np.asarray(tau_a,float);bb=np.asarray(tau_b,float)
    if aa.ndim!=2 or bb.ndim!=2 or aa.shape!=(len(bb),len(a.edges_eV)-1) or bb.shape[1]!=len(b.edges_eV)-1 or not len(aa) or not np.isfinite(aa).all() or not np.isfinite(bb).all() or np.any(aa<0) or np.any(bb<0):raise ValueError("optical depth shape")
    u=EnergyGrid(np.union1d(a.edges_eV,b.edges_eV));src=u.bin(sed);source_check(src,sed)
    ia=np.searchsorted(a.edges_eV,u.edges_eV[:-1],side="right")-1
    ib=np.searchsorted(b.edges_eV,u.edges_eV[:-1],side="right")-1
    result={}
    for label,w in (("photon",src.photon_rate_s),("energy",src.luminosity_erg_s)):
        if w.sum()<=0:raise ValueError("empty source")
        sumtrans=sumabs=0.;abs_a=abs_b=0.;worst=0.;closure=0.
        for i in range(0,len(aa),batch):
            x=aa[i:i+batch,ia];y=bb[i:i+batch,ib]
            tx=np.exp(-x);ty=np.exp(-y);ax=-np.expm1(-x);ay=-np.expm1(-y)
            sumtrans+=float((np.abs(tx-ty)@w).sum());sumabs+=float((np.abs(ax-ay)@w).sum())
            abs_a+=float((ax@w).sum());abs_b+=float((ay@w).sum())
            worst=max(worst,float(np.max((np.abs(tx-ty)@w)/w.sum(),initial=0)))
            closure=max(closure,float(np.max(np.abs(tx+ax-1))),float(np.max(np.abs(ty+ay-1))))
        den=max(abs_a,abs_b)
        result.update({f"{label}_transmission_mae":sumtrans/(len(aa)*w.sum()),
                       f"{label}_transmission_max":worst,
                       f"{label}_absorbed_l1_relative":sumabs/den if den else 0.,
                       f"{label}_absorbed_fraction_a":abs_a/(len(aa)*w.sum()),
                       f"{label}_absorbed_fraction_b":abs_b/(len(aa)*w.sum()),
                       f"{label}_absorbed_supported":bool(den),f"{label}_closure":closure})
    return result


def local_rates(prep,src,state,tau,centers,origin,*,library=None,batch=16):
    """Existing photo/primary/FS10 heat kernels evaluated on final local field.
    Heating is modeled primary-electron deposition only, not net cooling,
    Auger heat or applied secondary feedback. Batches bound FS10 workspace.
    """
    tau=np.asarray(tau,float);area=4*np.pi*np.sum((centers-origin)**2,axis=1)
    if tau.shape!=(len(area),len(src.photon_rate_s)) or len(area)!=len(state.fractions) or np.any(area<=0) or np.any(tau<0) or not np.isfinite(tau).all():
        raise ValueError("local spectral field")
    out={k:[] for k in ("photo_s","adjacent_s","jump_s","primary_erg_s","heat_erg_cm3_s","primary_erg_cm3_s")}
    for i in range(0,len(area),batch):
        sl=slice(i,i+batch);trans=np.exp(-tau[sl])/area[sl,None]
        field=RadiationField(src.grid.edges_eV,trans*src.photon_rate_s,trans*src.luminosity_erg_s)
        st=PlasmaState(state.layout,state.temperature_K[sl],state.hydrogen_density_cm3[sl],state.abundance_per_H,state.fractions[sl],state.temperature_origin)
        r,h=prep.branches.base.rates(field,library=library)
        adj,jump=prep.branches.rates(field,library=library)
        dep=prep.energy.bands.rates(field);feedback=prep.energy.bands.feedback(st,dep)
        density=st.hydrogen_density_cm3[:,None]*st.fractions*np.repeat(st.abundance_per_H,np.diff(st.layout.offsets))
        power=(h*density).sum(1);heat=feedback.heat_power
        np.testing.assert_allclose(dep.primary_power,h,rtol=2e-10,atol=1e-100)
        if np.any(heat<0) or np.any(heat>power*(1+2e-12)):raise ValueError("local modeled heat budget")
        for k,v in zip(out,(r,adj,jump,h,heat,power)):out[k].append(v)
    return {k:np.concatenate(v) for k,v in out.items()}
