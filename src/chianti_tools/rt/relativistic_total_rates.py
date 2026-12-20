"""Maxwell-Juttner rate kernels and conditional bounds; no atomic qualification.

All energies are kinetic eV, cross sections cm^2, strengths cm^2 eV,
rates cm^3/s. A finite contribution is never silently promoted to a total.
No extrapolation, no automatic RateLink construction.
"""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import quad
from scipy.special import kve
from .relativistic_continuum import K_EV, REST_EV

C=2.99792458e10

def _T(T):
    T=float(T)
    if not np.isfinite(T) or not 1e6<=T<=3e10:raise ValueError('diagnostic T domain')
    return K_EV*T

def flux_weight(E,T):
    """v times normalized MJ kinetic-energy PDF, cm/s/eV."""
    kt=_T(T);E=np.asarray(E,float)
    if np.any(~np.isfinite(E)) or np.any(E<0):raise ValueError('kinetic energy')
    eta=E/REST_EV;theta=kt/REST_EV
    return C*eta*(eta+2)*np.exp(-E/kt)/(kt*kve(2,1/theta))

def flux_tail(E,T):
    """Analytic integral of flux_weight from E to infinity (cm/s)."""
    kt=_T(T);E=float(E)
    if not np.isfinite(E) or E<0:raise ValueError('kinetic energy')
    x=E/kt;theta=kt/REST_EV
    return float(C/kve(2,1/theta)*np.exp(-x)*(theta**2*(x*x+2*x+2)+2*theta*(x+1)))

def _window(lo,hi):
    lo,hi=float(lo),float(hi)
    if not np.isfinite([lo,hi]).all() or lo<0 or hi<=lo:raise ValueError('finite window')
    return lo,hi

def finite_ionization(T,sigma,lo,hi,breaks=()):
    """Integrate cross section on explicit source window, no tails.
    Callable must give the cross section at kinetic E. Breakpoints from source.
    """
    kt=_T(T);lo,hi=_window(lo,hi)
    p=np.r_[lo,np.asarray(breaks,float),hi]
    if not np.isfinite(p).all() or np.any(np.diff(p)<=0):raise ValueError('breakpoints')
    def integrand(x):
        E=x*kt;v=float(sigma(E))
        if not np.isfinite(v) or v<0:raise ValueError('cross section')
        return v*flux_weight(E,T)*kt
    return float(sum(quad(integrand,a/kt,b/kt,epsabs=1e-35,epsrel=2e-9,limit=200)[0] for a,b in zip(p[:-1],p[1:])))

def finite_rr(T,pi_sigma,binding_eV,statistical_ratio,lo,hi,breaks=()):
    """Relativistic Milne kernel: photon energy E+I, ratio g_bound/g_parent
    for cross sections averaged over parent/target substates and photon
    polarizations under the usual Milne convention. Caller must establish
    convention and channel completeness. Cancellation avoids 1/E at threshold.
    No recoil, stimulated recombination or relativistic target correction.
    """
    kt=_T(T);lo,hi=_window(lo,hi);I=float(binding_eV);g=float(statistical_ratio)
    if not np.isfinite([I,g]).all() or min(I,g)<=0:raise ValueError('Milne parameters')
    p=np.r_[lo,np.asarray(breaks,float),hi]
    if not np.isfinite(p).all() or np.any(np.diff(p)<=0):raise ValueError('breakpoints')
    norm=C*g/kve(2,REST_EV/kt)
    def integrand(x):
        photon=I+x*kt;v=float(pi_sigma(photon))
        if not np.isfinite(v) or v<0:raise ValueError('PI cross section')
        return norm*(photon/REST_EV)**2*v*np.exp(-x)
    return float(sum(quad(integrand,a/kt,b/kt,epsabs=1e-35,epsrel=2e-9,limit=200)[0] for a,b in zip(p[:-1],p[1:])))

def narrow_dr(T,energy_eV,strength_cm2_eV):
    """Selected isolated resonance contribution (delta approximation).
    Integrated strength includes stabilization branching; not complete DR.
    """
    E,S=np.broadcast_arrays(np.asarray(energy_eV,float),np.asarray(strength_cm2_eV,float))
    if np.any(~np.isfinite(E)) or np.any(E<=0) or np.any(~np.isfinite(S)) or np.any(S<0):raise ValueError('DR resonance')
    return S*flux_weight(E,T)

def dr_window_bounds(T,lo,hi,strength):
    """For nonnegative resonance shape, *all* supplied area in [lo,hi].
    This does not bound unreported wings or other resonances.
    """
    kt=_T(T);lo,hi=_window(lo,hi);S=float(strength)
    if not np.isfinite(S) or S<0:raise ValueError('DR strength')
    # weight has one maximum: d/dE log(E(E+2m) exp(-E/kt))=0
    # stable positive root: E=kt-m+sqrt(m*m+kt*kt)
    peak=kt+kt*kt/(np.hypot(REST_EV,kt)+REST_EV)
    w=flux_weight([lo,hi,np.clip(peak,lo,hi)],T)
    return float(S*min(w)),float(S*max(w))

@dataclass(frozen=True)
class RateBounds:
    partial_cm3_s:float
    upper_cm3_s:float|None
    provenance:str
    def __post_init__(self):
        a,b=self.partial_cm3_s,self.upper_cm3_s
        if not np.isfinite(a) or a<0 or not self.provenance.strip() or (b is not None and (not np.isfinite(b) or b<a)):raise ValueError('rate bounds')
    def relative_gap(self):
        return None if self.upper_cm3_s is None or self.upper_cm3_s==0 else (self.upper_cm3_s-self.partial_cm3_s)/self.upper_cm3_s

def conditional_total(T,partial,lo,hi,*,low_sigma_bound=None,high_sigma_bound=None,provenance):
    """Explicit constant cross-section envelopes on omitted energy ranges.
    The caller must independently substantiate each bound; zero is allowed
    only for known forbidden windows. An absent bound stays unknown.
    Requires the partial to already include ALL relevant channels in window.
    Not an automatic physics qualification or rate provider.
    """
    lo,hi=_window(lo,hi);_T(T)
    for v in [low_sigma_bound,high_sigma_bound]:
        if v is not None and (not np.isfinite(v) or v<0):raise ValueError('sigma bound')
    upper=None
    if high_sigma_bound is not None and (lo==0 or low_sigma_bound is not None):
        low=0. if lo==0 else low_sigma_bound*(flux_tail(0,T)-flux_tail(lo,T))
        upper=float(partial+low+high_sigma_bound*flux_tail(hi,T))
    return RateBounds(float(partial),upper,provenance)

def combine_rr_dr(rr,dr,*,Z,parent_charge,unified=False):
    """Combine disjoint RR and DR bounds, never add DR to unified RR+DR.
    Bare-parent DR forbidden; unknown DR for other parents remains unknown.
    """
    if not isinstance(rr,RateBounds) or (dr is not None and not isinstance(dr,RateBounds)) or type(Z) is not int or type(parent_charge) is not int or not 1<=parent_charge<=Z:raise ValueError('parent or rate')
    if unified:
        if dr is not None:raise ValueError('unified RR+DR cannot be added again')
        return rr
    if parent_charge==Z:
        if dr is not None and (dr.partial_cm3_s!=0 or dr.upper_cm3_s!=0):raise ValueError('bare-parent DR forbidden')
        return rr
    if dr is None:return RateBounds(rr.partial_cm3_s,None,rr.provenance+'; DR missing')
    a,b=rr.upper_cm3_s,dr.upper_cm3_s
    return RateBounds(rr.partial_cm3_s+dr.partial_cm3_s,None if a is None or b is None else a+b,rr.provenance+'; '+dr.provenance)

def rr_df_window(energy_eV,sigma_cm2,T,*,correct_transfer=True,interpolation='loglog'):
    """Finite published n<=20 DF RR cross-section window.
    Correct the original Eq.1 nonrelativistic transfer factor *only*,
    not target cross sections or missing n>20 states.
    """
    e,s=np.asarray(energy_eV,float),np.asarray(sigma_cm2,float)
    if e.ndim!=1 or len(e)<2 or s.shape!=e.shape or not np.isfinite(e).all() or not np.isfinite(s).all() or np.any(e<=0) or np.any(s<=0) or np.any(np.diff(e)<=0):raise ValueError('RR table')
    if interpolation not in ('loglog','linear'):raise ValueError('interpolation')
    def f(E):
        if not e[0]<=E<=e[-1]:raise ValueError('RR outside table')
        v=np.exp(np.interp(np.log(E),np.log(e),np.log(s))) if interpolation=='loglog' else np.interp(E,e,s)
        return v/(1+E/(2*REST_EV)) if correct_transfer else v
    return finite_ionization(T,f,e[0],e[-1],e[1:-1])
