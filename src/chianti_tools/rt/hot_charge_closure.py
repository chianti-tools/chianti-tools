"""Extended low-density CIE charge closure and conservative missing-link bounds.

Supplied RateLink objects must already have independently qualified *total*
adjacent rates. This module cannot qualify atomic data, infer absent rates, or
activate production. No pairs, multi-charge channels, NEI or radiation.
The bounds are conditional on the adjacent steady-state model and composition,
not a measurement of the actual charge state.
"""
from dataclasses import dataclass
import numpy as np
from scipy.special import logsumexp
from .state import IonLayout
from .extended_hot_cie import RateLink, TMIN

@dataclass(frozen=True)
class Closure:
    fractions: np.ndarray
    log_fractions: np.ndarray
    element_supported: np.ndarray
    mean_charge_lower: np.ndarray
    mean_charge_upper: np.ndarray
    component_count: np.ndarray
    ne_cm3: np.ndarray
    ne_lower_cm3: np.ndarray
    ne_upper_cm3: np.ndarray
    eligible: np.ndarray
    max_log_balance_residual: float

def close(layout, abundance, temperature_K, nH_cm3, links):
    """Chunk-local point solution and conditional bounds.

    For an incomplete chain, known adjacent flux equalities fix relative
    weights only inside each connected component. Component masses are free
    nonnegative numbers summing to one. The smallest/largest component mean
    charge gives the sharp limiting bounds from these equalities alone.
    A disconnected component is NOT an independently normalized population.
    Density-domain checks use the fully stripped ceiling, never a guessed ne.
    The inherited policy requires all elements for point electron closure.
    """
    if not isinstance(layout, IonLayout):
        raise ValueError('layout')
    t,nh,ab=map(lambda v:np.asarray(v,float),(temperature_K,nH_cm3,abundance))
    Zs=np.asarray(layout.atomic_numbers)
    if (t.ndim!=1 or t.shape!=nh.shape or ab.shape!=Zs.shape
        or not all(np.isfinite(v).all() for v in (t,nh,ab))
        or np.any(t<=0) or np.any(nh<=0) or np.any(ab<0) or ab[0]!=1):
        raise ValueError('state')
    index={}
    for link in links:
        if not isinstance(link,RateLink) or link.Z not in layout.atomic_numbers or (link.Z,link.q) in index:
            raise ValueError('invalid, duplicate or foreign total-rate link')
        index[link.Z,link.q]=link
    ceiling=nh*(ab@Zs)
    if not np.isfinite(ceiling).all():raise ValueError('density overflow')
    eligible=t>TMIN; shape=(len(t),len(Zs))
    frac=np.full((len(t),layout.nstages),np.nan); logfrac=frac.copy()
    lower=np.full(shape,np.nan); upper=lower.copy()
    supported=np.zeros(shape,bool); components=np.zeros(shape,int)
    worst=0.
    for j,(Z,lo,hi) in enumerate(zip(layout.atomic_numbers,layout.offsets[:-1],layout.offsets[1:])):
        ion=np.full((len(t),Z),np.nan); rec=ion.copy()
        for q in range(Z):
            if (Z,q) in index:
                ion[:,q],rec[:,q]=index[Z,q].logs(t,ceiling)
        valid=np.isfinite(ion)&np.isfinite(rec)
        for i in np.flatnonzero(eligible):
            cuts=np.r_[0,np.flatnonzero(~valid[i])+1,Z+1]
            components[i,j]=len(cuts)-1
            means=[]
            for a,b in zip(cuts[:-1],cuts[1:]):
                ac=ion[i,a:b-1];bc=rec[i,a:b-1]
                w=np.r_[0.,np.cumsum(ac-bc)]
                w-=logsumexp(w)
                if len(w)>1:
                    err=float(np.max(np.abs(w[:-1]+ac-w[1:]-bc)))
                    worst=max(worst,err)
                    if err>5e-10:raise ValueError('log flux balance')
                p=np.exp(w)
                if not np.isclose(p.sum(),1.,rtol=0,atol=1e-11):raise ValueError('normalization')
                mean=float(np.clip(p@np.arange(a,b),a,b-1))
                means.append(mean)
                if len(cuts)==2:
                    frac[i,lo:hi]=p;logfrac[i,lo:hi]=w;supported[i,j]=True
            lower[i,j]=min(means);upper[i,j]=max(means)
    nl=np.full(len(t),np.nan);nu=nl.copy();ne=nl.copy()
    nl[eligible]=nh[eligible]*(lower[eligible]@ab)
    nu[eligible]=nh[eligible]*(upper[eligible]@ab)
    allm=supported.all(1)
    qweight=np.concatenate([a*np.arange(z+1) for z,a in zip(Zs,ab)])
    ne[allm]=nh[allm]*(frac[allm]@qweight)
    if (np.any(nl[eligible]<0) or np.any(nl[eligible]>nu[eligible])
        or np.any(nu[eligible]>ceiling[eligible]*(1+1e-12))
        or not np.allclose(ne[allm],nl[allm],rtol=1e-11,atol=0)
        or not np.allclose(ne[allm],nu[allm],rtol=1e-11,atol=0)):
        raise ValueError('electron closure')
    return Closure(frac,logfrac,supported,lower,upper,components,ne,nl,nu,eligible,worst)
