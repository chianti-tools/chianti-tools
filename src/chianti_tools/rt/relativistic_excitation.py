"""Direct Coulomb-gauge projectile diagnostic, NOT a production atomic model.

Free Dirac projectile, nonrelativistic common-charge target and orbital
convection current only. No exchange, target spin current, target Dirac
orbitals, distortion, mixing, resonances or cascades. The thermal result
is a finite-window Maxwell-Juttner integral, not a qualified full rate.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, comb, sqrt, pi
import numpy as np
from scipy.special import kve, eval_genlaguerre, spherical_jn
from scipy.integrate import quad
from . import hydrogenic_born as h
from .excitation_asymptotics import model_parameters
from .bhw_prepare import require

C_AU=sqrt(h.MC2_EV/h.HARTREE_EV)
C_CM_S=2.99792458e10
MAX_E_EV=64e6
MAX_T=1e10

@lru_cache(None)
def _current_polynomial(n,l):
    h._term(n,l)
    a=F(n+1,n);m=n-l-1
    p={(0,0):2**l*factorial(l)}
    res=[F(0)]*(m+1)
    for j in range(m+1):
        w=F((-1)**j*comb(m+2*l+1,m-j),factorial(j))*F(2,n)**j
        for (i,k),v in p.items():
            for b in range(m-j+1):
                res[k+b]+=w*v*a**(i+2*(m-j-b))*comb(m-j,b)
        nxt={}
        for (i,k),v in p.items():
            nxt[i+1,k]=nxt.get((i+1,k),0)+v*(2*(l+1+j)-i)
            if i:nxt[i-1,k+1]=nxt.get((i-1,k+1),0)-i*v
        p=nxt
    norm=2*(2/n)**(1.5+l)*sqrt(factorial(m)/(2*n*factorial(n+l)))
    return float(a),norm,np.array([float(x) for x in res])

def current_radial(n,l,q):
    """Scaled radial integral with r rather than r² in the measure."""
    a,N,p=_current_polynomial(n,l);q=np.asarray(q,float)
    require(np.all(np.isfinite(q)&(q>=0)),'momentum domain')
    return N*q**l*np.polynomial.polynomial.polyval(q*q,p)/(a*a+q*q)**n

def current_reference(n,l,q):
    h._term(n,l)
    norm=2*(2/n)**(1.5+l)*sqrt(factorial(n-l-1)/(2*n*factorial(n+l)))
    return quad(lambda r:norm*r**(l+1)*np.exp(-(1+1/n)*r)*eval_genlaguerre(n-l-1,2*l+1,2*r/n)*spherical_jn(l,q*r),0,np.inf,epsabs=2e-12,epsrel=2e-10)[0]

def _kinematics(D,zeta,E):
    eta=E/h.MC2_EV;delta=D/h.MC2_EV
    ef=(E-D)/h.MC2_EV
    gi=1+eta;gf=1+ef
    ki=np.sqrt(eta*(eta+2))*C_AU/zeta
    kf=np.sqrt(ef*(ef+2))*C_AU/zeta
    hi=ki+kf;lo=delta*(gi+gf)*(C_AU/zeta)**2/hi
    photon2=(delta*C_AU/zeta)**2
    return gi,gf,ki,lo,hi,photon2

def _integrands(n,l,zeta,gi,gf,lo,hi,photon2,u):
    t=np.exp(u);q2=t+photon2;q=np.sqrt(q2)
    scale=(zeta/C_AU)**2
    charge=((gi+gf)**2-scale*q2)/4
    perp=np.maximum(0,(hi*hi-q2)*(q2-lo*lo)/(4*q2))*scale
    transverse=perp+scale*t/2
    jac=.5*t/q2
    L=charge*(h.radial_form(n,l,q)/q)**2*jac
    T=transverse*scale*l*(l+1)/2*(current_radial(n,l,q)/q)**2/q2*(q2/t)**2*jac if l else np.zeros_like(L)
    return L,T

def cross_sections(family,z,n,l,energy_ev,order=96):
    """Longitudinal and orbital-transverse direct sigma, cm², separate."""
    D,zeta,N,_,_,_,_=model_parameters(family,z,n,l)
    E=np.asarray(energy_ev,float)
    require(np.all(np.isfinite(E)&(E>=0)&(E<=MAX_E_EV)),'energy outside diagnostic domain')
    require(type(order) is int and 16<=order<=256,'quadrature order')
    L=np.zeros_like(E);T=np.zeros_like(E);keep=E>D
    if np.any(keep):
        gi,gf,ki,lo,hi,p2=_kinematics(D,zeta,E[keep])
        a=np.log(lo*lo-p2);b=np.log(hi*hi-p2)
        x,w=h._nodes(order);u=(a+b)[:,None]/2+(b-a)[:,None]*x/2
        v,j=_integrands(n,l,zeta,gi[:,None],gf[:,None],lo[:,None],hi[:,None],p2,u)
        pre=8*pi*h.A0_CM**2*N*(2*l+1)/(zeta**4*ki**2)*(b-a)/2
        L[keep]=pre*np.sum(w*v,axis=1);T[keep]=pre*np.sum(w*j,axis=1)
    require(np.all(np.isfinite(L)&np.isfinite(T)&(L>=0)&(T>=0)),'cross section invalid')
    return L,T

def sigma_reference(family,z,n,l,E):
    """Independent adaptive angular-momentum integration in log(q²-qγ²)."""
    D,zeta,N,_,_,_,_=model_parameters(family,z,n,l)
    require(np.isfinite(E) and 0<=E<=MAX_E_EV,'energy')
    if E<=D:return 0.,0.
    gi,gf,ki,lo,hi,p2=_kinematics(D,zeta,E)
    a=np.log(lo*lo-p2);b=np.log(hi*hi-p2)
    pre=8*pi*h.A0_CM**2*N*(2*l+1)/(zeta**4*ki**2)
    return tuple(pre*quad(lambda u:_integrands(n,l,zeta,gi,gf,lo,hi,p2,u)[j],a,b,epsabs=1e-14,epsrel=2e-9,limit=300)[0] for j in range(2))

def mj_density(x,theta):
    """Normalized kinetic energy density per x=E/kT."""
    x=np.asarray(x,float)
    require(np.isfinite(theta) and theta>0 and np.all(np.isfinite(x)&(x>=0)),'MJ domain')
    eta=theta*x
    return (1+eta)*np.sqrt(eta*(eta+2))*np.exp(-x)/kve(2,1/theta)

def mj_mean_speed(theta):
    require(np.isfinite(theta) and theta>0,'theta')
    return C_CM_S*2*theta*(1+theta)/kve(2,1/theta)

def _weight(x,theta):
    eta=x*theta
    return C_CM_S*eta*(eta+2)*np.exp(-x)/kve(2,1/theta)

def partial_rate(family,z,n,l,T,window=48.,order=96,scatter_order=96):
    """Integral from D to D+window*kT, normalized MJ, cm³/s."""
    D,*_=model_parameters(family,z,n,l)
    require(np.isfinite(T) and 1e4<=T<=MAX_T and 0<window<=48 and D+window*h.K_EV*T<=MAX_E_EV,'thermal domain')
    require(type(order) is int and 16<=order<=256,'thermal quadrature order')
    theta=h.K_EV*T/h.MC2_EV;x0=D/(h.K_EV*T)
    x,w=h._nodes(order);s=(x+1)/2;u=x0+window*s*s
    L,R=cross_sections(family,z,n,l,u*h.K_EV*T,scatter_order)
    fac=_weight(u,theta)*window*s
    return float(np.dot(w,L*fac)),float(np.dot(w,R*fac))

def omitted_probability(T,threshold,window=48.):
    theta=h.K_EV*T/h.MC2_EV;x0=threshold/(h.K_EV*T)+window
    return quad(lambda x:float(mj_density(x,theta)),x0,np.inf,epsabs=1e-30,epsrel=1e-8)[0]
