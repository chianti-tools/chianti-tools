"""D5e.3c.1: infinite-nuclear-mass, nonrelativistic direct plane-wave Born (PWB).

1s -> nl (2<=n<=5), LS-term summed, spin-conserving, no exchange, distortion,
resonances, fine structure, relativistic scattering, cascades or ion solve.
Energy-resolved mathematical model; not a qualified hot emissivity. All
thermal integrals have an explicit kinetic-energy cutoff and are partial.
"""
from functools import lru_cache
from fractions import Fraction as F
from math import factorial,comb,sqrt,log,pi
import numpy as np
from scipy.special import eval_genlaguerre,spherical_jn
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from .bhw_prepare import require

HARTREE_EV=27.211386245981
A0_CM=5.29177210544e-9
V_AU_CM_S=2.18769126216e8
K_EV=8.617333262145e-5
MC2_EV=510998.95069
# Deliberately restricted incident energies; not a physical accuracy certificate.
E_LIMIT_EV=.05*MC2_EV
Z_LIST=(1,2,6,7,8,10,12,14,16,26)
TERMS=tuple((n,l) for n in range(2,6) for l in range(n))

def _term(n,l):
    require(type(n) is int and type(l) is int and (n,l) in TERMS,'unsupported term')

def threshold_ev(z,n):
    require(type(z) is int and z in Z_LIST and type(n) is int and 2<=n<=5,'unsupported hydrogenic state')
    return HARTREE_EV*.5*z*z*(1-1/n**2)

@lru_cache(None)
def _rational(n,l):
    """I(q)=N q^l P(q²)/(a²+q²)^(n+1); exact rational P.
    Base Laplace transform of r^(l+2) j_l(qr) differentiated in a.
    """
    _term(n,l);a=F(n+1,n);m=n-l-1
    p={(1,0):2**(l+1)*factorial(l+1)}
    res=[F(0)]*(m+1)
    for j in range(m+1):
        # generalized Laguerre coefficient, including (2/n)^j
        w=F((-1)**j*comb(m+2*l+1,m-j),factorial(j))*F(2,n)**j
        for (i,k),v in p.items():
            for b in range(m-j+1):
                res[k+b]+=w*v*a**(i+2*(m-j-b))*comb(m-j,b)
        # P_next = 2a(l+2+j)P - (a²+x)dP/da
        nxt={}
        for (i,k),v in p.items():
            nxt[i+1,k]=nxt.get((i+1,k),0)+v*(2*(l+2+j)-i)
            if i:nxt[i-1,k+1]=nxt.get((i-1,k+1),0)-i*v
        p=nxt
    if l==0:require(res[0]==0,'exact orthogonality')
    norm=2*(2/n)**(1.5+l)*sqrt(factorial(m)/(2*n*factorial(n+l)))
    return float(a),norm,np.array([float(x) for x in res])

def radial_form(n,l,q):
    a,N,p=_rational(n,l);q=np.asarray(q,float)
    require(np.all(np.isfinite(q)&(q>=0)),'momentum')
    return N*q**l*np.polynomial.polynomial.polyval(q*q,p)/(a*a+q*q)**(n+1)

def radial_reference(n,l,q):
    """Independent adaptive real-space hydrogen wavefunction integral."""
    _term(n,l);require(np.isfinite(q) and q>=0,'momentum')
    norm=2*(2/n)**(1.5+l)*sqrt(factorial(n-l-1)/(2*n*factorial(n+l)))
    f=lambda r:norm*r**(l+2)*np.exp(-(1+1/n)*r)*eval_genlaguerre(n-l-1,2*l+1,2*r/n)*spherical_jn(l,q*r)
    return quad(f,0,np.inf,epsabs=2e-12,epsrel=2e-10,limit=500)[0]

@lru_cache(None)
def _nodes(order):
    return leggauss(order)

def _domain(z,n,l,e):
    _term(n,l);d=threshold_ev(z,n);e=np.asarray(e,float)
    require(np.all(np.isfinite(e)&(e>=0)&(e<=E_LIMIT_EV)),'incident energy outside diagnostic window')
    return d,e

def cross_section(z,n,l,energy_ev,order=64):
    """Term-summed excitation sigma [cm²]. Physical threshold, no E extrapolation.
    In scaled hydrogen atomic units sigma = 8pi a0²/(Z⁴ ki²) (2l+1)
    integral |I(q)|²/q³ dq. q integration is logarithmic, threshold stable.
    """
    d,e=_domain(z,n,l,energy_ev);out=np.zeros_like(e)
    keep=e>d
    if not np.any(keep):return out
    ki=np.sqrt(2*e[keep]/(HARTREE_EV*z*z));kf=np.sqrt(2*(e[keep]-d)/(HARTREE_EV*z*z))
    hi=ki+kf;lo=2*d/(HARTREE_EV*z*z*hi)
    a,b=np.log(lo),np.log(hi);x,w=_nodes(order)
    q=np.exp((a+b)[:,None]/2+(b-a)[:,None]*x/2)
    value=np.sum(w*(radial_form(n,l,q)/q)**2,axis=1)*(b-a)/2
    out[keep]=8*pi*A0_CM**2*(2*l+1)*value/(z**4*ki*ki)
    require(np.all(np.isfinite(out)&(out>=0)),'invalid sigma')
    return out

def sigma_reference(z,n,l,energy_ev):
    """Independent adaptive momentum integral (same analytic radial form)."""
    d,e=_domain(z,n,l,energy_ev);require(e.ndim==0,'scalar energy')
    if e<=d:return 0.
    ki=sqrt(2*e/(HARTREE_EV*z*z));kf=sqrt(2*(e-d)/(HARTREE_EV*z*z));hi=ki+kf;lo=2*d/(HARTREE_EV*z*z*hi)
    val=quad(lambda v:(float(radial_form(n,l,np.exp(v)))/np.exp(v))**2,log(lo),log(hi),epsabs=1e-13,epsrel=1e-10)[0]
    return 8*pi*A0_CM**2*(2*l+1)*val/(z**4*ki**2)

def hydrogen_BE(n,energy_ev):
    """Neutral-H-only Stone, Kim & Desclaux (2002) Eq.2 diagnostic.
    No transfer of empirical BE scaling to ions or non-dipole terms.
    """
    e=np.asarray(energy_ev,float);d=threshold_ev(1,n)
    return cross_section(1,n,1,e)*e/(e+13.5984+d)

def partial_mb_rate(z,n,l,T,order=96,upper_ev=E_LIMIT_EV):
    """Integral over threshold <= E <= explicit cutoff, classical MB.
    No tail estimate; no relativistic or complete-rate claim. Substitute
    E=threshold+(upper-threshold)*s² to smooth the endpoint.
    """
    d=threshold_ev(z,n);_term(n,l)
    require(np.isfinite(T) and T>0 and d<upper_ev<=E_LIMIT_EV,'rate domain')
    x,w=_nodes(order);s=(x+1)/2;e=d+(upper_ev-d)*s*s
    kT=K_EV*T;u=e/kT
    # normalized energy density times v = (2/sqrt(pi))*sqrt(2 kT/Eh)*v_au * u exp(-u)/kT
    f=cross_section(z,n,l,e)*u*np.exp(-u)*2*(upper_ev-d)*s/kT
    return float(2/sqrt(pi)*sqrt(2*kT/HARTREE_EV)*V_AU_CM_S*np.dot(w,f)/2)

def rate_reference(z,n,l,T,upper_ev=E_LIMIT_EV):
    d=threshold_ev(z,n);_term(n,l)
    require(np.isfinite(T) and T>0 and d<upper_ev<=E_LIMIT_EV,'rate domain')
    kT=K_EV*T
    pref=2/sqrt(pi)*sqrt(2*kT/HARTREE_EV)*V_AU_CM_S
    # Scale integrand to atom-size cross sections for robust absolute accuracy.
    scale=A0_CM**2/z**4
    return pref*scale*quad(lambda s: float(cross_section(z,n,l,d+(upper_ev-d)*s*s))/scale*
           ((d+(upper_ev-d)*s*s)/kT)*np.exp(-(d+(upper_ev-d)*s*s)/kT)*2*(upper_ev-d)*s/kT,
           0,1,epsabs=1e-10,epsrel=1e-9,limit=150)[0]
