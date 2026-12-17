"""Spontaneous Maxwellian hydrogenic RR, independent Milne quadrature.

C25 cross section convention: infinite-mass area scaled by Z^-2; Coulomb
threshold includes nuclear reduced mass, electron Maxwellian uses m_e.
No plasma populations, stimulated RR, relativistic or high-n topoff model.
"""
from functools import lru_cache
import math
import numpy as np
from .hydrogenic_data import require
from .hydrogenic_radiative import level, mass_factor, threshold_cm, ALPHA, C_CM_S

H=6.62607015e-27       # erg s
K=1.380649e-16         # erg K^-1
ME=9.1093837139e-28    # g, CODATA 2022
A0=5.29177210544e-9    # cm
T_MIN,T_MAX=100.,1.e7 # scoped nonrelativistic candidate
FIRST_NODE=2.384186e-7

def binding_erg(z,n):
    level(n,0)
    return H*C_CM_S*threshold_cm(z)/n**2

def _validate(z,n,l,t,cutoff,order):
    level(n,l); mass_factor(z)
    require(math.isfinite(t) and T_MIN<=t<=T_MAX,"temperature outside RR scope")
    require(cutoff in (40,60,80) and order in (8,16,32),"quadrature controls")

@lru_cache(maxsize=3)
def _nodes(order):
    return np.polynomial.legendre.leggauss(order)

def _integrate(z,n,l,t,x,y,cutoff,order,analytic=False):
    """Integrate in u=ln(E_gamma/I), split at table knots.
    Lower endpoint uses the first tabulated value over its tiny threshold gap.
    No high-energy extrapolation; reject if the requested Maxwell window
    exceeds the available support. Tail cutoff is independently refined.
    """
    _validate(z,n,l,t,cutoff,order)
    I=binding_erg(z,n); kt=K*t
    hi=math.log1p(cutoff*kt/I)
    require(hi<=x[-1],"insufficient cross-section energy support")
    knots=np.r_[0.,x[(x>0)&(x<hi)],hi]
    # Add thermal breakpoints, especially for manufactured sparse tables.
    knots=np.unique(np.r_[knots,np.log1p(np.arange(1,cutoff)*kt/I)])
    a,b=knots[:-1],knots[1:]
    nodes,w=_nodes(order)
    u=(b+a)[:,None]/2+(b-a)[:,None]/2*nodes
    ls=ground_log_sigma(z,u) if analytic else np.interp(u,x,y)-2*math.log(z)
    f=ls+3*u-(I/kt)*np.expm1(u)
    # scale by max log integrand to retain tiny positive coefficients
    m=float(np.max(f))
    val=math.fsum(((b-a)/2*(np.exp(f-m)@w)).tolist())
    lograte=math.log(2*(2*l+1))+.5*math.log(2/math.pi)-2*math.log(C_CM_S)-1.5*math.log(ME*kt)+3*math.log(I)+m+math.log(val)
    rate=math.exp(lograte)
    require(math.isfinite(rate) and rate>0,"unrepresentable RR rate")
    return rate

def level_rate(z,n,l,t,table,*,cutoff=60,order=16):
    """cm^3/s, spontaneous capture into one n,l level summed over m,spin."""
    a=np.asarray(table,dtype=float)
    require(a.ndim==2 and a.shape[1]==2 and a.shape[0]>=2 and np.all(np.isfinite(a)),"cross section shape/value")
    x,y=a.T
    require(0<=x[0]<=FIRST_NODE*1.001 and np.all(np.diff(x)>0),"cross-section threshold/order")
    return _integrate(z,n,l,t,x,y,cutoff,order)

def ground_log_sigma(z,u):
    """Exact nonrelativistic fixed-nucleus 1s dipole (Stobbe), log cm².
    Same area convention as C25, not a relativistic or finite-mass area fit.
    """
    mass_factor(z);u=np.asarray(u,dtype=float)
    require(np.all(np.isfinite(u)) and np.all(u>=0) and np.all(u<700),"photon energy")
    q=np.sqrt(np.expm1(u))
    safe=np.where(q>0,q,1.)
    ratio=np.where(q>0,np.arctan(safe)/safe,1.)
    denom=-np.expm1(-2*math.pi/safe)
    denom=np.where(q>0,denom,1.)
    return math.log(512*math.pi**2/3*ALPHA*A0*A0/z**2)-4*u-4*ratio-np.log(denom)

def ground_rate(z,t,*,cutoff=60,order=16):
    # Fine log-energy knots for the analytic integrand; 0..40 is artificial
    # numerical mesh, not an atomic-data support boundary.
    return _integrate(z,1,0,t,np.linspace(0,40,401),None,cutoff,order,True)
