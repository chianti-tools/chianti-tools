"""Restricted independent RR/DR benchmarks, not a production rate provider."""
from math import pi,sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import kve
from . import hydrogenic_born as h, relativistic_excitation as rel
from .bhw_prepare import require

def coulomb_1s_sigma(z,kinetic_eV):
    """Exact nonrelativistic infinite-mass Coulomb 1s PI (cm²)."""
    E=np.asarray(kinetic_eV,float)
    require(type(z) is int and 1<=z<=30 and np.all(np.isfinite(E)&(E>=0)), 'Coulomb domain')
    I=.5*h.HARTREE_EV*z*z
    u=np.sqrt(E/I)
    term=np.ones_like(u);x=u>0
    term[x]=np.arctan(u[x])/u[x]
    denom=np.ones_like(u);denom[x]=-np.expm1(-2*pi/u[x])
    return (6.30e-18/z**2)*(1+E/I)**-4*np.exp(4-4*term)/denom

def finite_1s_mj(z,T,upper_kinetic_eV):
    """Analytic shape, MJ phase space; finite window only (cm³/s)."""
    I=.5*h.HARTREE_EV*z*z
    require(np.isfinite(T) and 1e6<=T<=1e10 and np.isfinite(upper_kinetic_eV)
            and 0<upper_kinetic_eV and I+upper_kinetic_eV<=.05*h.MC2_EV*(1+1e-12),'finite reference window')
    kt=h.K_EV*T;theta=kt/h.MC2_EV
    hi=upper_kinetic_eV/kt
    scale=6.30e-18/z**2*(I/h.MC2_EV)**2
    def f(x):
        E=x*kt
        return float(coulomb_1s_sigma(z,E))/(6.30e-18/z**2)*(1+E/I)**2*np.exp(-x)
    return float(2*rel.C_CM_S/kve(2,1/theta)*scale*quad(f,0,hi,epsabs=1e-13,epsrel=1e-10)[0])

def classical_rr(z,n,l,T,table):
    """New MB integral, using no PI extrapolation and omitting >48 kT.
    Matched classical distribution to direct H reference; no relativistic claim.
    """
    require(type(z) is int and z in (1,26) and type(n) is int and type(l) is int and 0<=l<n<=3
            and np.isfinite(T) and 5000<=T<=2e4*z*z,'classical anchor scope')
    a=np.asarray(table,float)
    require(a.ndim==2 and a.shape[1]==2 and len(a)>1 and np.isfinite(a).all(),'PI table')
    u,y=a.T
    require(0<=u[0]<=2.384186e-7*1.001 and np.all(np.diff(u)>0),'PI threshold/order')
    I=.5*h.HARTREE_EV*z*z/n**2;kt=h.K_EV*T;theta=kt/h.MC2_EV
    hi=min(48.,I/kt*np.expm1(u[-1]))
    require(hi>0,'empty integral')
    # Classical Maxwellian Milne: integrand weight after cancellation of E.
    knots=np.unique(np.r_[0.,(I/kt*np.expm1(u[(u>0)&(u<np.log1p(hi*kt/I))])),hi])
    scale=np.exp(y[0])/z**2*(I/h.MC2_EV)**2
    def f(x):
        return np.exp(np.interp(np.log1p(x*kt/I),u,y)-y[0]-x)*(1+x*kt/I)**2
    integral=sum(quad(f,lo,hi0,epsabs=1e-13,epsrel=1e-10)[0] for lo,hi0 in zip(knots[:-1],knots[1:]))
    return float(2*(2*l+1)*rel.C_CM_S*sqrt(2/(pi*theta))*scale*integral),float(hi)

def narrow_resonance_mb(E_eV,strength_cm2_eV,T):
    """<sigma v> contribution from a narrow resonance; MB, not MJ.
    Strength is integrated cross section over kinetic energy in eV, already
    resolved by final state/branch. Never multiply branching a second time.
    """
    E,S,t=np.broadcast_arrays(np.asarray(E_eV,float),np.asarray(strength_cm2_eV,float),np.asarray(T,float))
    require(np.all(np.isfinite(E)&(E>0)&np.isfinite(S)&(S>=0)&np.isfinite(t)&(t>=1e7)&(t<=1e9)), 'resonance diagnostic domain')
    kt=h.K_EV*t
    return S*2/sqrt(pi)*np.sqrt(2*kt/h.HARTREE_EV)*h.V_AU_CM_S*E/(kt*kt)*np.exp(-E/kt)

def effective_partition(rr,both):
    """Subtract published cascade-effective totals, NOT direct DR capture."""
    a,b=np.broadcast_arrays(np.asarray(rr,float),np.asarray(both,float))
    require(np.all(np.isfinite(a)&np.isfinite(b)&(a>=0)&(b>=a)), 'effective line partition')
    return b-a
