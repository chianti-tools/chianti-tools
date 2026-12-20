"""Opt-in classical high-T sensitivity models, not qualified relativistic CIE.

Strict/frozen products are never modified. An empirical extension uses
Voronov direct ionization with C25 Dere ratios, Badnell RR and high-T DR
fits. Missing links never become zero; low-temperature DR polynomials
are not evaluated at GK temperatures. A cap uses an independent accepted
CIE endpoint, not a fabricated population or a universal line ceiling.
"""
from dataclasses import dataclass
import re
import numpy as np
from scipy.special import logsumexp
from .. import cie
from .state import IonLayout

SEAM=1e9
LIMIT=1e10
K_EV=8.617385e-5 # legacy fit convention
UNAVAILABLE=0
CAPPED=1
EXTENDED=2

def check(ok,msg):
    if not ok: raise ValueError(msg)

def read_dere_ratios(text):
    """Read the archived C25 array, without evaluating C++."""
    m=re.search(r'DereRatio\s*\[30\]\[30\]\s*=\s*(\{.*?\});',text,re.S)
    check(m is not None,'missing C25 DereRatio')
    rows=re.findall(r'\{([^{}]+)\}',m.group(1))
    a=np.array([[float(x) for x in row.split(',')] for row in rows])
    check(a.shape==(30,30) and np.isfinite(a).all() and all(np.all(a[j,:j+1]>0) and np.all(a[j,j+1:]==0) for j in range(30)),'DereRatio shape')
    return a

def read_c25_rr(text):
    """Read C25 Badnell RR ground-state rows; recorded date is not license or validation."""
    lines=text.splitlines()
    check(bool(lines) and re.search(r'\)\s*20230511\b',lines[0]) is not None,'C25 RR version')
    fits={}
    for lineno,line in enumerate(lines[1:],2):
        s=line.strip()
        if not s or s.startswith('#'):continue
        p=s.split()
        # Badnell files can have an uncommented column header (unlike our
        # initial fixture). Match only the expected schema, never arbitrary
        # text or malformed numeric rows. Repeated headers are permitted.
        header=tuple(x.upper().replace('_','') for x in p)
        if header in (('Z','N','M','W','A','B','T0','T1'),
                      ('Z','N','M','W','A','B','T0','T1','C','T2')):
            continue
        check(len(p) in (8,10),f'C25 RR fields at line {lineno}')
        try:
            z,n,m,w=map(int,p[:4])
            v=[float(x.upper().replace('D','E')) for x in p[4:]]
        except ValueError as exc:
            raise ValueError(f'C25 RR numeric row at line {lineno}: {s}') from exc
        if len(v)==4:v.extend([0.,0.])
        check(z>=1 and 0<=n<z and m>=1 and w>=0 and np.isfinite(v).all() and min(v[0],v[2],v[3])>0 and v[5]>=0,f'C25 RR values at line {lineno}')
        if m!=1:continue
        check((z,n) not in fits,f'duplicate ground RR row at line {lineno}')
        fits[z,n]=cie.RRFit(z,n,*v)
    check(bool(fits),'empty C25 RR')
    return fits

def logs(t,col,rr,hdr,ratio):
    """Vectorized analytical continuation; logs avoid underflow/overflow."""
    t=np.asarray(t,float)
    check(np.isfinite(t).all() and ((t>=SEAM)&(t<=LIMIT)).all(),'analytical T domain')
    check(np.isfinite(ratio) and ratio>0 and col.a>0 and col.de_ev>0 and col.p>=0 and col.x>=0 and rr.a>0 and rr.t0>0 and rr.t1>0,'atomic input')
    u=col.de_ev/(K_EV*t)
    ion=np.log(col.a*ratio)+np.log1p(col.p*np.sqrt(u))-np.log(col.x+u)+col.k*np.log(u)-u
    b=rr.b+(rr.c or 0)*np.exp(-(rr.t2 or 0)/t)
    a=np.sqrt(t/rr.t0);d=np.sqrt(t/rr.t1)
    rad=np.log(rr.a)-np.log(a)-(1-b)*np.log1p(a)-(1+b)*np.log1p(d)
    if hdr is None: dr=np.full(t.shape,-np.inf) # bare parent ONLY, enforced by model
    else:
        check(hdr.a>0 and hdr.b>=0 and hdr.t0>=0 and hdr.t1>=0,'HDR input')
        dr=np.log(hdr.a)-1.5*np.log(t)-hdr.t0/t+np.log1p(hdr.b*np.exp(-hdr.t1/t))
    total=np.logaddexp(rad,dr)
    check(np.isfinite(ion).all() and np.isfinite(total).all(),'nonfinite rates')
    return ion,total,rad,dr

@dataclass(frozen=True)
class Result:
    fractions:np.ndarray
    electron_density_cm3:np.ndarray
    status:np.ndarray
    atomic_temperature_K:np.ndarray
    electron_density_lower_cm3:np.ndarray
    electron_density_upper_cm3:np.ndarray

class Model:
    def __init__(self,layout,abundance,data,ratios,rr_extra=None):
        check(isinstance(layout,IonLayout),'layout')
        self.layout=layout;self.ab=np.array(abundance,float,copy=True)
        check(self.ab.shape==(len(layout.atomic_numbers),) and np.isfinite(self.ab).all() and self.ab[0]==1 and np.all(self.ab>0),'composition')
        self.links={}; self.ledger=[]
        extra=rr_extra or {}
        for z in layout.atomic_numbers:
            for q in range(z):
                n=z-q
                c=data.col.get((z,n));r=data.rr.get((z,n-1))
                origin='bundled_Badnell_2006' if r is not None else 'missing'
                if r is None and (z,n-1) in extra:r=extra[z,n-1];origin='C25_RR_supplement'
                h=None if q+1==z else data.hdr.get((z,n))
                ok=c is not None and r is not None and (q+1==z or h is not None)
                if ok:self.links[z,q]=(c,r,h,float(ratios[z-1,q]))
                self.ledger.append(dict(Z=z,lower_charge=q,upper_charge=q+1,RR_source=origin,
                    ionization_available=c is not None,DR_source='structural_zero_bare_parent' if q+1==z else ('bundled_HDR' if h is not None else 'missing'),
                    approximate_link_available=ok,physical_link_qualified=False))
        self.complete=tuple(z for z in layout.atomic_numbers if all((z,q) in self.links for q in range(z)))

    def element(self,z,t):
        check(z in self.complete,'incomplete rate chain')
        a,b=map(np.column_stack,zip(*(logs(t,*self.links[z,q])[:2] for q in range(z))))
        w=np.column_stack((np.zeros(len(t)),np.cumsum(a-b,axis=1)))
        w-=logsumexp(w,axis=1,keepdims=True)
        check(np.max(np.abs(w[:,:-1]+a-w[:,1:]-b),initial=0)<5e-10,'adjacent flux closure')
        return np.exp(w)

    def evaluate(self,t,nh,policy,endpoint=None,*,above_limit_cap=False):
        t,nh=np.asarray(t,float),np.asarray(nh,float)
        check(t.ndim==1 and t.shape==nh.shape and np.isfinite(t).all() and np.isfinite(nh).all() and np.all(t>SEAM) and np.all(nh>0),'residual state')
        check(policy in ('strict','capped','extended'),'policy')
        check(policy!='strict' or not above_limit_cap,'strict cannot cap')
        if endpoint is not None:
            capT,cap=endpoint;cap=np.asarray(cap,float)
            check(np.isfinite(capT) and 1e8<capT<=SEAM and cap.shape==(self.layout.nstages,) and np.isfinite(cap).all() and np.all(cap>=0),'endpoint')
            check(all(np.isclose(cap[a:b].sum(),1,rtol=0,atol=2e-12) for a,b in zip(self.layout.offsets[:-1],self.layout.offsets[1:])),'endpoint normalization')
        shape=(len(t),len(self.ab))
        f=np.full((len(t),self.layout.nstages),np.nan);s=np.zeros(shape,np.uint8);te=np.full(shape,np.nan)
        lo=np.zeros(len(t));hi=lo.copy()
        for j,(z,a,b) in enumerate(zip(self.layout.atomic_numbers,self.layout.offsets[:-1],self.layout.offsets[1:])):
            if policy=='extended' and z in self.complete:
                m=t<=LIMIT
                if m.any():f[m,a:b]=self.element(z,t[m]);s[m,j]=EXTENDED;te[m,j]=t[m]
            if policy in ('extended','capped') and endpoint is not None:
                m=(s[:,j]==0)&((t<=LIMIT)|above_limit_cap)
                f[m,a:b]=cap[a:b];s[m,j]=CAPPED;te[m,j]=capT
            m=s[:,j]>0
            check(np.allclose(f[m,a:b].sum(1),1,rtol=0,atol=2e-12),'population closure')
            v=np.zeros(len(t));v[m]=f[m,a:b]@np.arange(z+1)
            lo+=self.ab[j]*v;hi+=self.ab[j]*np.where(m,v,z)
        lo*=nh;hi*=nh
        ne=np.where(s.all(axis=1),lo,np.nan)
        return Result(f,ne,s,te,lo,hi)

def coefficient_temperature(t,lo,hi,policy):
    """Channel-specific temperature selector only; not a line evaluator."""
    t=np.asarray(t,float)
    check(np.isfinite(t).all() and np.all(t>0) and 0<lo<=hi and np.isfinite(hi) and policy in ('strict','capped'),'channel domain')
    valid=(t>=lo)&(t<=hi)
    cap=(t>hi)&(policy=='capped')
    out=np.where(valid,t,np.where(cap,hi,np.nan))
    return out,valid,cap
