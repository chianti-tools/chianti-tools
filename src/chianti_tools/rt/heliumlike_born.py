"""Screened independent-particle direct PWB for He-like singlets only.

Common-charge orthogonal orbitals, no projectile exchange, target correlation,
relativistic mixing, distortion, resonance, nor cascades. No production rates.
Triplet excitation is outside this model, not a physical zero.
"""
from math import sqrt, pi, log
import numpy as np
from scipy.integrate import quad
from . import hydrogenic_born as h
from .bhw_prepare import require

Z_LIST=h.Z_LIST[1:]
TERMS=h.TERMS
E_LIMIT_EV=h.E_LIMIT_EV

def charge(z,screening=5/16):
    # <H>=zeta²-2 Z zeta +5 zeta/8 for product of 1s orbitals.
    require(type(z) is int and z in Z_LIST and screening in (5/16,1.,0.),'unsupported charge policy')
    return z-screening

def threshold_ev(z,n,screening=5/16):
    require(type(n) is int and 2<=n<=5,'unsupported shell')
    return h.HARTREE_EV*.5*charge(z,screening)**2*(1-1/n**2)

def _domain(z,n,l,energy,screening,threshold):
    h._term(n,l);a=charge(z,screening)
    d=threshold_ev(z,n,screening) if threshold is None else float(threshold)
    e=np.asarray(energy,float)
    require(np.isfinite(d) and 0<d<E_LIMIT_EV,'threshold')
    require(np.all(np.isfinite(e)&(e>=0)&(e<=E_LIMIT_EV)),'incident energy outside diagnostic window')
    return a,d,e

def cross_section(z,n,l,energy,*,screening=5/16,threshold=None,order=64):
    """Singlet LS-term sigma [cm²]. Optional external threshold is diagnostic."""
    a,d,e=_domain(z,n,l,energy,screening,threshold);out=np.zeros_like(e)
    keep=e>d
    if not np.any(keep):return out
    ki=np.sqrt(2*e[keep]/(h.HARTREE_EV*a*a))
    kf=np.sqrt(2*(e[keep]-d)/(h.HARTREE_EV*a*a))
    hi=ki+kf;lo=2*d/(h.HARTREE_EV*a*a*hi)
    x,w=h._nodes(order);L,R=np.log(lo),np.log(hi)
    q=np.exp((L+R)[:,None]/2+(R-L)[:,None]*x/2)
    val=np.sum(w*(h.radial_form(n,l,q)/q)**2,axis=1)*(R-L)/2
    # Two orthogonal singlet configurations add coherently: sqrt(2) amplitude.
    out[keep]=16*pi*h.A0_CM**2*(2*l+1)*val/(a**4*ki**2)
    require(np.all(np.isfinite(out)&(out>=0)),'invalid sigma')
    return out

def sigma_reference(z,n,l,energy,*,screening=5/16,threshold=None):
    a,d,e=_domain(z,n,l,energy,screening,threshold);require(e.ndim==0,'scalar energy')
    if e<=d:return 0.
    ki=sqrt(2*e/(h.HARTREE_EV*a*a));kf=sqrt(2*(e-d)/(h.HARTREE_EV*a*a))
    hi=ki+kf;lo=2*d/(h.HARTREE_EV*a*a*hi)
    # Independent adaptive integral of direct spatial amplitude squared.
    val=quad(lambda q: 2*float(h.radial_form(n,l,q))**2/q**3,lo,hi,epsabs=1e-13,epsrel=1e-10,limit=300)[0]
    return 8*pi*h.A0_CM**2*(2*l+1)*val/(a**4*ki**2)

def partial_mb_rate(z,n,l,T,*,screening=5/16,threshold=None,order=160,upper=E_LIMIT_EV):
    a,d,_=_domain(z,n,l,0,screening,threshold)
    require(np.isfinite(T) and T>0 and d<upper<=E_LIMIT_EV,'rate domain')
    x,w=h._nodes(order);s=(x+1)/2;e=d+(upper-d)*s*s;kT=h.K_EV*T;u=e/kT
    f=cross_section(z,n,l,e,screening=screening,threshold=d)*u*np.exp(-u)*2*(upper-d)*s/kT
    return float(2/sqrt(pi)*sqrt(2*kT/h.HARTREE_EV)*h.V_AU_CM_S*np.dot(w,f)/2)

def rate_reference(z,n,l,T,*,screening=5/16,threshold=None,upper=E_LIMIT_EV):
    a,d,_=_domain(z,n,l,0,screening,threshold)
    require(np.isfinite(T) and T>0 and d<upper<=E_LIMIT_EV,'rate domain')
    kT=h.K_EV*T;scale=h.A0_CM**2/a**4
    def f(s):
        e=d+(upper-d)*s*s;u=e/kT
        return float(cross_section(z,n,l,e,screening=screening,threshold=d))/scale*u*np.exp(-u)*2*(upper-d)*s/kT
    return 2/sqrt(pi)*sqrt(2*kT/h.HARTREE_EV)*h.V_AU_CM_S*scale*quad(f,0,1,epsabs=1e-10,epsrel=1e-9,limit=150)[0]

def dipole_f(z,n,threshold,screening=5/16):
    a,d,_=_domain(z,n,1,0,screening,threshold)
    # Exact derivative at q=0 from accepted rational representation.
    t,N,p=h._rational(n,1);s=N*p[0]/t**(2*(n+1))
    return 12*(d/h.HARTREE_EV)*(s/a)**2

def neutral_he_bef(n,e,threshold,f_reference):
    """Neutral-He-only oscillator-anchored comparison, never ionic correction."""
    require(np.isfinite(f_reference) and f_reference>0,'oscillator strength')
    e=np.asarray(e,float)
    return cross_section(2,n,1,e,threshold=threshold)*e/(e+24.5874+threshold)*f_reference/dipole_f(2,n,threshold)
