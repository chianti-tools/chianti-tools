"""D5b distinct nonrelativistic high-T coefficient candidate, no populations.

RR: finite-n Case A Milne quadrature on original PCS, no high-energy extrapolation.
Impact: dipole logarithmic Bethe-limit *diagnostic* (not total excitation).
No relativistic/pair, He I, or high-n line topoff model. No production fallback.
"""
import math
import numpy as np
from scipy.special import exp1
from . import hydrogenic_cascade as c, hydrogenic_radiative as rad, hydrogenic_recombination as rr
from .hydrogenic_data import require
from .hydrogenic_excitation import C
from .bhw_xray_lines import RYD_ERG

TLO,THI=1e7,10.**8.25
# Policy, not a proven physical error bound (kT/m_ec² <= 0.030).
def temperature(t):
    t=float(t);require(math.isfinite(t) and TLO<=t<=THI,'outside high-T classical model')
    return t

def rate(z,n,l,t,table,*,cutoff=60,order=16):
    """cm³/s for one level; numerically stable quadrature of Milne integrand."""
    t=temperature(t);rad.mass_factor(z);rad.level(n,l)
    a=np.asarray(table,float)
    require(a.ndim==2 and a.shape[1]==2 and len(a)>=2 and np.isfinite(a).all(),'PCS shape')
    x,y=a.T
    require(0<=x[0]<=rr.FIRST_NODE*1.001 and (np.diff(x)>0).all(),'PCS knots')
    require(cutoff in (40,60,80) and order in (8,16,32),'quadrature controls')
    I=rr.binding_erg(z,n);kt=rr.K*t;hi=math.log1p(cutoff*kt/I)
    require(hi<=x[-1],'insufficient PCS support')
    knots=np.unique(np.r_[0.,x[(x>0)&(x<hi)],hi,np.log1p(np.arange(1,cutoff)*kt/I)])
    a,b=knots[:-1],knots[1:];nodes,w=rr._nodes(order)
    u=(a+b)[:,None]/2+(b-a)[:,None]/2*nodes
    f=np.interp(u,x,y)-2*math.log(z)+3*u-I/kt*np.expm1(u)
    m=float(f.max());v=math.fsum(((b-a)/2*(np.exp(f-m)@w)).tolist())
    logpref=math.log(2*(2*l+1)*math.sqrt(2/math.pi))-2*math.log(rad.C_CM_S)-1.5*math.log(rr.ME*kt)+3*math.log(I)
    out=math.exp(logpref+m+math.log(v))
    require(math.isfinite(out) and out>0,'invalid RR')
    return out

def oscillator(n):
    require(type(n) is int and 2<=n<=5,'dipole n scope')
    return 256*n**5*(n-1.)**(2*n-4)/(3*(n+1.)**(2*n+4))

def bethe_limit(z,n):
    """CHIANTI BT dipole high-energy limit 4 gf / Delta E_Ry."""
    rad.mass_factor(z)
    return 8*oscillator(n)*RYD_ERG/c.photon_energy_erg(z,n,1)

def impact_pair(z,n,t):
    """Diagnostic: Omega(E)=L ln(E/Delta) above threshold, not full Born."""
    t=temperature(t);delta=c.photon_energy_erg(z,n,1)/(rr.K*t)
    L=bethe_limit(z,n)
    up=C*L*float(exp1(delta))/(2*math.sqrt(t))
    down=up*math.exp(delta)/3
    require(math.isfinite(up) and up>0 and math.isfinite(down) and down>0,'impact')
    return up,down

def impact_vector(z,t):
    a=np.zeros(15)
    for n in range(2,6):a[c.index(n,1)]=impact_pair(z,n,t)[0]
    return a

def series_eval(row,t,*,diagnostic=False):
    """Candidate coefficient arrays, no clamp/bridge/extrapolation.
    Only qualified numerical RR intervals are returned for normal calls.
    Impact requires explicit diagnostic opt-in, never production-accepted.
    """
    t=np.asarray(t,float);v=np.full(t.shape,np.nan);s=np.zeros(t.shape,np.uint8)
    if row['process']=='impact' and not diagnostic:return v,s
    x=np.asarray(row['T_K'],float);y=np.asarray(row['coefficient'],float)
    node=np.asarray(row['node_enabled'],bool);iv=np.asarray(row['interval_enabled'],bool)
    require(x.ndim==1 and len(x)>=2 and np.all(np.diff(x)>0) and x[0]==TLO and x[-1]==THI
            and x.shape==y.shape==node.shape and iv.shape==(len(x)-1,) and np.all(np.isfinite(y)&(y>0))
            and np.all(~iv|(node[:-1]&node[1:])),'series')
    j=np.searchsorted(x,t);safe=np.minimum(j,len(x)-1)
    q=np.isfinite(t)&(j<len(x))&(x[safe]==t)&node[safe]&(t>TLO)
    v[q]=y[safe[q]];s[q]=1 if row['process']=='RR' else 3
    lo=np.clip(j-1,0,len(x)-2)
    q=np.isfinite(t)&(j>0)&(j<len(x))&(t>x[lo])&(t<x[lo+1])&iv[lo]
    w=np.log(t[q]/x[lo[q]])/np.log(x[lo[q]+1]/x[lo[q]])
    v[q]=np.exp((1-w)*np.log(y[lo[q]])+w*np.log(y[lo[q]+1]));s[q]=2 if row['process']=='RR' else 4
    return v,s
