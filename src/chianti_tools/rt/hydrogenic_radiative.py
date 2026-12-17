"""Nonrelativistic hydrogenic radiative kernel (H I and He II only).

Independent Coulomb-wavefunction quadrature, not a copy of C25 routines.
Shell-degenerate n,l model; E1 delta-n>0, delta-l=1; explicit 2s sinks.
This module neither reads ion populations nor computes emission coefficients.
"""
from functools import lru_cache
import math
import numpy as np
from .hydrogenic_data import require

# CODATA 2022; alpha, R_inf in cm^-1, nuclear-to-electron mass ratios.
ALPHA=7.2973525643e-3
R_INF=109737.31568157
C_CM_S=29979245800.0
HARTREE_ANG_FREQ=4*math.pi*C_CM_S*R_INF
MASS_RATIO={1:1836.152673426,2:7294.29954171} # proton, alpha particle

def mass_factor(z):
    require(type(z) is int and z in MASS_RATIO,"only H I and He II supported")
    return 1/(1+1/MASS_RATIO[z])

def level(n,l):
    require(type(n) is int and type(l) is int and 1<=n<=100 and 0<=l<n,"invalid n,l (n<=100)")
    return (n,l)

def threshold_cm(z):
    return R_INF*mass_factor(z)*z*z

def energy_cm(z,n):
    level(n,0)
    return threshold_cm(z)*(1-1/n**2)

def wavenumber_cm(z,nu,nl):
    level(nu,0);level(nl,0)
    require(nu>nl,"downward different-shell transition required")
    return threshold_cm(z)*(1/nl**2-1/nu**2)

def wavelength_vacuum_A(z,nu,nl):
    return 1.e8/wavenumber_cm(z,nu,nl)

@lru_cache(maxsize=128)
def _quadrature(order):
    x,w=np.polynomial.laguerre.laggauss(order)
    require(np.all(w>0) and np.all(np.isfinite(w)),"quadrature weights")
    return x.astype(np.longdouble),w.astype(np.longdouble)

def _laguerre(k,a,x):
    p=np.ones_like(x)
    if k==0:return p
    q=1+a-x
    for j in range(2,k+1):
        p,q=q,((2*j-1+a-x)*q-(j-1+a)*p)/j
    return q

def _log_norm(n,l):
    return math.log(2)-2*math.log(n)+.5*(math.lgamma(n-l)-math.lgamma(n+l+1))

def radial_dipole(nu,lu,nl,ll,*,extra=0):
    """Signed integral <nl,ll|r|nu,lu> in infinite-mass H Bohr radii.

    Substitute x=(1/nu+1/nl)r; Gauss-Laguerre integrates the
    exponential-weight polynomial (degree nu+nl+1) exactly in arithmetic
    without roundoff. extra adds nodes for a numerical convergence check.
    """
    level(nu,lu);level(nl,ll)
    require(nu>nl and abs(lu-ll)==1,"E1 selection")
    require(type(extra) is int and 0<=extra<=20,"quadrature extra")
    order=max(16,(nu+nl+3)//2)+extra
    x,w=_quadrature(order)
    scale=np.longdouble(1)/nu+np.longdouble(1)/nl
    r=x/scale
    a,b=2*r/nu,2*r/nl
    p=_laguerre(nu-lu-1,2*lu+1,a)
    q=_laguerre(nl-ll-1,2*ll+1,b)
    exponent=(_log_norm(nu,lu)+_log_norm(nl,ll)+lu*np.log(a)+ll*np.log(b)
              +3*np.log(r)-np.log(scale))
    v=np.sum(w*np.exp(exponent)*p*q,dtype=np.longdouble)
    require(np.isfinite(v),"nonfinite radial integral")
    return float(v)

def einstein_A(z,nu,lu,nl,ll,*,extra=0):
    """A in s^-1, summed over lower m and averaged over upper m."""
    mu=mass_factor(z)
    r=radial_dipole(nu,lu,nl,ll,extra=extra)
    de=.5*(1/nl**2-1/nu**2) # H, infinite mass, Hartree
    return (4/3)*ALPHA**3*HARTREE_ANG_FREQ*mu*z**4*de**3*r*r*max(lu,ll)/(2*lu+1)

def reduced_to_A(z,value):
    """C25 Ared [cm/s] -> physical A [s^-1]; no raw table extrapolation."""
    require(math.isfinite(value) and value>=0,"reduced A")
    return value*z**4*R_INF*mass_factor(z)

def two_photon_A(z):
    """Leading nonrelativistic 2s->1s 2E1 rate; finite mass scaling.
    Infinite-mass 8.22938 s^-1 (Klarsfeld); see milestone provenance.
    """
    return 8.22938*mass_factor(z)*z**6

def m1_A(z):
    """Small 2s->1s M1 sink, low-Z approximation from literature/C25."""
    mass_factor(z)
    return 2.46e-6*z**10

def branch_state(z,nu,lu,*,rates=None):
    """Edges (nl,ll,channel,rate,probability). No same-shell channels.

    rates optionally maps lower (n,l) to physical E1 A for this upper state;
    all allowed downward edges must be present. Ground has no outgoing edge.
    """
    mass_factor(z);level(nu,lu)
    allowed=[(nl,ll) for nl in range(1,nu) for ll in (lu-1,lu+1) if 0<=ll<nl]
    if rates is not None:require(set(rates)==set(allowed),"incomplete E1 transitions")
    edges=[(nl,ll,"E1",einstein_A(z,nu,lu,nl,ll) if rates is None else float(rates[nl,ll]))
           for nl,ll in allowed]
    if (nu,lu)==(2,0):
        edges.extend([(1,0,"2E1",two_photon_A(z)),(1,0,"M1",m1_A(z))])
    if not edges:
        require(nu==1,"nonterminal state without sink")
        return ()
    require(all(math.isfinite(e[3]) and e[3]>=0 for e in edges),"invalid rate")
    total=math.fsum(e[3] for e in edges)
    require(total>0,"zero decay rate")
    return tuple((*e,e[3]/total) for e in edges)
