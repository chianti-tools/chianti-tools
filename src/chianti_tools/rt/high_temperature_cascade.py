"""Private finite-model Case A diagnostics. No plasma/ion population access.

H-like and screened He-like singlet E1 cascade skeleton (common Coulomb
charge). 2s is a terminal energy reservoir, not an assigned photon. H-like
RR uses C25 nonrelativistic photoionization shapes with relativistic
free-electron phase space and an explicit photon-energy ceiling. Neither
these rates nor the inherited impact rates are physically certified at
high temperature. He-like RR/DR and triplets are deliberately absent.
"""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.special import kve
from . import hydrogenic_born as h, heliumlike_born as he
from . import relativistic_excitation as rel
from .bhw_prepare import require

NMAX=20
PHOTON_CAP_EV=.05*h.MC2_EV
TEMPS=(1e8,3e8,1e9,3e9,1e10)
EV_ERG=1.602176634e-12

def levels(nmax):
    require(type(nmax) is int and 2<=nmax<=NMAX,'finite shell range')
    return tuple((n,l) for n in range(1,nmax+1) for l in range(n))

def charge(family,z):
    if family=='hydrogenic':
        require(type(z) is int and z in h.Z_LIST,'unsupported Z')
        return float(z)
    if family=='helium_like':
        return he.charge(z)
    raise ValueError('unsupported family')

@dataclass(frozen=True)
class Graph:
    family:str
    Z:int
    nmax:int
    states:tuple
    energy_ev:np.ndarray
    edges:tuple

def build(family,z,nmax,rows):
    """Complete source reduced E1 rates, relative common-charge scaling only."""
    a=charge(family,z);states=levels(nmax);ids={v:i for i,v in enumerate(states)}
    terms={}
    for (nl,ll,nu,lu),v in rows:
        if nu>nmax:continue
        require((nu,lu) in ids and (nl,ll) in ids and nl<nu and abs(lu-ll)==1 and np.isfinite(v) and v>=0,'invalid E1')
        row=terms.setdefault((nu,lu),{})
        require((nl,ll) not in row,'duplicate branch')
        row[nl,ll]=float(v)
    edges=[]
    for n,l in states:
        expect={(k,j) for k in range(1,n) for j in (l-1,l+1) if 0<=j<k}
        ref=terms.get((n,l),{})
        require(set(ref)==expect,'incomplete E1 rows')
        if not expect:
            require((n,l) in ((1,0),(2,0)),'unhandled terminal')
            edges.append((np.empty(0,int),np.empty(0)));continue
        keys=sorted(ref);p=np.array([ref[k] for k in keys])
        require(p.sum()>0,'zero total branch')
        edges.append((np.array([ids[k] for k in keys]),p/p.sum()))
    energy=np.array([.5*h.HARTREE_EV*a*a*(1-1/n**2) for n,l in states])
    return Graph(family,z,nmax,states,energy,tuple(edges))

def cascade(graph,injection):
    """Separate photon and retained internal energy ledgers; no physical 2s decay assigned."""
    src=np.asarray(injection,float)
    require(src.shape==(len(graph.states),) and np.all(np.isfinite(src)&(src>=0)),'injection shape/value')
    p=src.copy();s=graph.nmax+1;lines=np.zeros((s,s));terminal=np.zeros_like(src)
    for i in range(len(p)-1,-1,-1):
        ids,b=graph.edges[i]
        if not len(ids):terminal[i]=p[i];continue
        flow=p[i]*b
        np.add.at(p,ids,flow)
        for j,v in zip(ids,flow):lines[graph.states[i][0],graph.states[j][0]]+=v
    energies=np.zeros_like(lines)
    zeta=charge(graph.family,graph.Z)
    for u in range(2,s):
        for l in range(1,u):energies[u,l]=.5*h.HARTREE_EV*zeta*zeta*(1/l**2-1/u**2)
    return dict(line_photon_cm3_s=lines,line_power_erg_cm3_s=lines*energies*EV_ERG,
                terminal_cm3_s=terminal,initial_energy_erg_cm3_s=float(src@graph.energy_ev)*EV_ERG,
                retained_energy_erg_cm3_s=float(terminal@graph.energy_ev)*EV_ERG)

def backward(graph,upper,lower):
    require(1<=lower<upper<=graph.nmax,'line outside graph')
    y=np.zeros(len(graph.states))
    for i,(ids,b) in enumerate(graph.edges):
        y[i]=sum(v*(y[j]+float(graph.states[i][0]==upper and graph.states[j][0]==lower)) for j,v in zip(ids,b))
    return y

def _rr_inputs(z,n,l,T,table,cap):
    charge('hydrogenic',z)
    require((n,l) in levels(NMAX) and np.isfinite(T) and 1e6<=T<=1e10 and 0<cap<=PHOTON_CAP_EV,'RR scope')
    a=np.asarray(table,float);require(a.ndim==2 and a.shape[1]==2 and len(a)>=2 and np.isfinite(a).all(),'photo table')
    u,y=a.T
    require(0<=u[0]<=2.384186e-7*1.001 and np.all(np.diff(u)>0),'photo threshold/order')
    I=.5*h.HARTREE_EV*z*z/n**2;kt=h.K_EV*T
    require(cap>I,'photon cap below threshold')
    # use the source threshold convention of C.3; infinite nuclear mass
    # as in the 3c4 direct model; no high-energy table extrapolation.
    hi=min(np.log(cap/I),np.log1p(48*kt/I),u[-1])
    require(hi>0,'empty integral')
    theta=kt/h.MC2_EV
    knots=np.unique(np.r_[0.,u[(u>0)&(u<hi)],np.linspace(0,hi,max(2,int(np.ceil(hi/.5))+1)),hi])
    return I,kt,theta,u,y,knots

def partial_rr(z,n,l,T,table,cap=PHOTON_CAP_EV,order=16):
    """Spontaneous RR [cm³/s], free-bound photon energy moment [erg cm³/s].
    Relativistic momentum factor in detailed balance, nonrelativistic PI shape.
    Finite energy window only; no high-temperature atomic accuracy implied.
    """
    I,kt,theta,u,y,k=_rr_inputs(z,n,l,T,table,cap)
    x,w=h._nodes(order);mid=(k[1:]+k[:-1])/2;half=np.diff(k)/2
    t=mid[:,None]+half[:,None]*x
    photon=I*np.exp(t)
    thermal=I/kt*np.expm1(t)
    # MJ speed-weighted density cancels p² in the reciprocal cross section.
    f=np.exp(np.interp(t,u,y)-2*np.log(z)-thermal)*(photon/h.MC2_EV)**2*photon/kt
    pre=2*(2*l+1)*rel.C_CM_S/kve(2,1/theta)
    out=pre*np.sum(half*(f@w));power=pre*np.sum(half*((f*photon)@w))*EV_ERG
    require(np.isfinite(out) and np.isfinite(power) and out>0 and power>0,'unrepresentable RR')
    return float(out),float(power),float(I*np.expm1(k[-1]))

def rr_reference(z,n,l,T,table,cap=PHOTON_CAP_EV):
    """Independent kinetic-energy coordinate quadrature; same PI shape."""
    from scipy.integrate import quad
    I,kt,theta,u,y,k=_rr_inputs(z,n,l,T,table,cap)
    x=I/kt*np.expm1(k);pre=2*(2*l+1)*rel.C_CM_S/kve(2,1/theta)
    # normalized integrand relative to threshold cross section; no tiny abs tolerance issue.
    scale=np.exp(y[0])/z**2*(I/h.MC2_EV)**2
    def f(v):
        return np.exp(np.interp(np.log1p(v*kt/I),u,y)-y[0]-v)*(1+v*kt/I)**2
    a=sum(quad(f,lo,hi,epsabs=1e-14,epsrel=2e-10)[0] for lo,hi in zip(x[:-1],x[1:]))
    b=sum(quad(lambda v:f(v)*(I+v*kt),lo,hi,epsabs=1e-12,epsrel=2e-10)[0] for lo,hi in zip(x[:-1],x[1:]))
    return pre*scale*a,pre*scale*b*EV_ERG

def excitation_vector(graph,records,T):
    """Reuse accepted direct coefficients (no rate reevaluation)."""
    index={v:i for i,v in enumerate(graph.states)}
    a=np.zeros(len(index));b=a.copy();seen=set()
    for r in records:
        if (r['family'],r['Z'],r['T_K'])!=(graph.family,graph.Z,T):continue
        key=r['n'],r['l'];require(key in h.TERMS and key not in seen and key in index,'term identity')
        seen.add(key);a[index[key]]=r['longitudinal_cm3_s'];b[index[key]]=r['orbital_transverse_cm3_s']
    require(seen==set(h.TERMS) and np.all(np.isfinite(a)&(a>=0)&np.isfinite(b)&(b>=0)),'incomplete archived rates')
    return a,b
