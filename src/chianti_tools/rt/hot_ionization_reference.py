"""Finite measured Fe XXVI electron-impact ionization reference.

Watanabe et al. 2003 Table 1, doi:10.1016/S0168-583X(02)02053-0.
Piecewise linear central values and quoted error envelope over measured
energies only. A partial thermal rate is never a total ionization rate.
No assumptions about the unmeasured cross sections or extrapolated tails.
"""
import numpy as np
from scipy.special import kve
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from .relativistic_continuum import K_EV,REST_EV
C=2.99792458e10

def _validate(energy,sigma,error):
    e,s,u=map(lambda x:np.asarray(x,float),(energy,sigma,error))
    if (e.ndim!=1 or len(e)<2 or s.shape!=e.shape or u.shape!=e.shape or not all(np.isfinite(x).all() for x in (e,s,u))
        or np.any(np.diff(e)<=0) or e[0]<=0 or np.any(s<=0) or np.any(u<0) or np.any(u>s)):raise ValueError('reference data')
    return e,s,u

def weight(E,T):
    theta=K_EV*T/REST_EV; eta=E/REST_EV
    return C*eta*(eta+2)*np.exp(-E/(K_EV*T))/(K_EV*T*kve(2,1/theta))

def finite_rate(T,energy,sigma,error,order=24):
    e,s,u=_validate(energy,sigma,error)
    if not np.isfinite(T) or not 1e8<=T<=3e10 or not 4<=order<=128:raise ValueError('diagnostic domain')
    x,w=leggauss(order);a=e[:-1,None];b=e[1:,None];f=(x+1)/2
    E=a+(b-a)*f
    p=weight(E,T)*(b-a)/2*w
    values=[]
    for v in (s-u,s,s+u):
        y=v[:-1,None]+(v[1:,None]-v[:-1,None])*f
        values.append(float(np.sum(y*p)))
    return np.array(values)

def scalar_reference(T,energy,sigma):
    # Independent scalar quadrature, with the same measured window.
    e=np.asarray(energy,float);s=np.asarray(sigma,float)
    return sum(quad(lambda E: float(np.interp(E,e,s))*weight(E,T),a,b,epsabs=1e-40,epsrel=1e-10)[0] for a,b in zip(e[:-1],e[1:]))

def mj_window_probability(T,lo,hi):
    theta=K_EV*T/REST_EV
    def pdf(x):
        eta=theta*x
        return (1+eta)*np.sqrt(eta*(eta+2))*np.exp(-x)/kve(2,1/theta)
    return quad(pdf,lo/(K_EV*T),hi/(K_EV*T),epsabs=1e-14,epsrel=1e-10)[0]

def rr_kinematic_factor(T):
    """Trzhaskovskaya et al. 2008 Eq.8 for RR with relativistic Milne relation.

    Does not correct inaccurate photoionization cross sections or extend fit
    validity; no multiplication into a production rate is performed.
    """
    theta=K_EV*np.asarray(T,float)/REST_EV
    if not np.isfinite(theta).all() or np.any(theta<=0):raise ValueError('temperature')
    return np.sqrt(np.pi*theta/2)/kve(2,1/theta)
