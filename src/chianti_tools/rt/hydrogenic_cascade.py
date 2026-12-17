"""Low-density, optically thin spontaneous H I/He II cascade coefficients.

Inputs are capture coefficients, not plasma or ion populations. The E1 graph
is shell-degenerate; 2E1 and M1 are distinct sink channels. No Case B,
collisions, stimulated transitions, opacity, or inferred high-n l distribution.
"""
from dataclasses import dataclass
import math
import numpy as np
from . import hydrogenic_radiative as rad, hydrogenic_recombination as rr
from .hydrogenic_data import require, iter_tpn

def index(n,l):
    rad.level(n,l)
    return n*(n-1)//2+l

@dataclass(frozen=True)
class Cascade:
    z: int
    nmax: int
    # for each upper level: lower level ids, E1 shell line ids (-1 for sinks), probabilities
    edges: tuple
    shells: np.ndarray

def build(z,nmax,reduced_rows=None):
    """Use complete accepted reduced A table or independent analytic A for n<=20."""
    rad.mass_factor(z);rad.level(nmax,0)
    require(reduced_rows is not None or nmax<=20,"analytic n>20 not fully qualified")
    raw={}
    if reduced_rows is not None:
        for (nl,ll,nu,lu),v in reduced_rows:
            rad.level(nl,ll);rad.level(nu,lu)
            require(nl<nu and abs(lu-ll)==1,"invalid E1 row")
            if nu>nmax:continue
            row=raw.setdefault((nu,lu),{})
            require((nl,ll) not in row,"duplicate E1 row")
            row[nl,ll]=rad.reduced_to_A(z,float(v))
    edges=[];shells=[]
    for n in range(1,nmax+1):
        for l in range(n):
            shells.append(n)
            b=rad.branch_state(z,n,l,rates=None if reduced_rows is None else raw.get((n,l),{}))
            ids=np.array([index(nl,ll) for nl,ll,*_ in b],dtype=int)
            lines=np.array([n*(nmax+1)+nl if ch=="E1" else (-1 if ch=="2E1" else -2) for nl,ll,ch,_,_ in b],dtype=int)
            probs=np.array([e[4] for e in b])
            edges.append((ids,lines,probs))
    return Cascade(z,nmax,tuple(edges),np.array(shells))

def solve(graph,capture):
    """Forward DAG injection; returns E1 photon coefficients [upper,lower],
    2E1 event coefficient, M1 photon coefficient and total ground arrivals.
    Accepts a single level vector or leading batch dimensions.
    """
    a=np.asarray(capture,dtype=float)
    require(a.ndim>=1 and a.shape[-1]==len(graph.edges) and np.all(np.isfinite(a)) and np.all(a>=0),"capture vector")
    p=a.reshape(-1,a.shape[-1]).copy();b=p.shape[0];s=graph.nmax+1
    lines=np.zeros((b,s*s+2))
    # negative ids map to distinct final bins: -1=2E1, -2=M1.
    for i in range(len(graph.edges)-1,0,-1):
        ids,lids,prob=graph.edges[i]
        flow=p[:,i,None]*prob
        for j in range(b):
            np.add.at(p[j],ids,flow[j])
            np.add.at(lines[j],lids,flow[j])
    shape=a.shape[:-1]
    return (lines[:,:s*s].reshape(*shape,s,s),lines[:,-1].reshape(shape),lines[:,-2].reshape(shape),p[:,0].reshape(shape))

def line_yield(graph,nu,nl):
    """Independent backward expectation of one E1 shell transition per capture."""
    rad.level(nu,0);rad.level(nl,0)
    require(1<=nl<nu<=graph.nmax,"line outside graph")
    target=nu*(graph.nmax+1)+nl
    y=np.zeros(len(graph.edges))
    for i in range(1,len(y)):
        ids,lines,p=graph.edges[i]
        y[i]=np.dot(p,y[ids]+(lines==target))
    return y

def photon_energy_erg(z,nu,nl):
    return rr.H*rad.C_CM_S*rad.wavenumber_cm(z,nu,nl)

# Kramers shell RR estimate, Gaunt factor=1. Analytic E1 exponential-integral
# series is restricted to the high-n domain (n>=40, 100<=T<=1e7 K).
GAMMA=0.5772156649015329
SIGMA_K=64*math.pi*rad.ALPHA*rr.A0**2/(3*math.sqrt(3))
def _scaled_e1(x):
    x=np.asarray(x,float)
    require(np.all((x>0)&(x<=4.0)),"Kramers high-n domain")
    term=x.copy();series=term.copy()
    for k in range(2,65):
        term=term*(-x/k)
        series=series+term/k
    a=-GAMMA-np.log(x)
    return np.exp(x)*(a+series),np.expm1(x)*a+np.exp(x)*series

def _kramers_constants(z,T):
    rad.mass_factor(z)
    require(math.isfinite(T) and rr.T_MIN<=T<=rr.T_MAX,"temperature outside scope")
    I=rr.binding_erg(z,1);kt=rr.K*T
    return I/kt,2*math.sqrt(2/math.pi)*SIGMA_K*I**3/(z*z*rad.C_CM_S**2*(rr.ME*kt)**1.5)

def kramers_shell(z,T,n):
    """Gaunt=1 shell rate; high-n approximation only, not resolved into l."""
    n=np.asarray(n,float)
    require(np.all(np.isfinite(n)) and np.all(n>=40) and np.all(n==np.floor(n)),"high-n integer shell")
    a,c=_kramers_constants(z,T)
    f,_=_scaled_e1(a/n**2)
    return c*f/n**3

def kramers_tail(z,T,nmax=100,*,split=10000):
    """Estimate sum n>nmax; rigorous quadrature bracket *for Kramers model*.
    The positive shell function is decreasing; bracket remaining sum by
    integrals from split+1 and split. No physical uncertainty bound implied.
    """
    require(type(nmax) is int and type(split) is int and 40<=nmax<split<=100000,"tail cutoffs")
    a,c=_kramers_constants(z,T)
    explicit=float(np.sum(kramers_shell(z,T,np.arange(nmax+1,split+1))))
    def integral(n):
        _,v=_scaled_e1(a/n**2)
        return c*float(v)/(2*a)
    lo=explicit+integral(split+1);hi=explicit+integral(split)
    return lo,(lo+hi)/2,hi
