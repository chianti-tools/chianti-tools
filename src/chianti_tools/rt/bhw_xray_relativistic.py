"""D5e.3 independent finite-bound excitation/cascade diagnostics.

Only energy-resolved incident kinetic-energy cross sections (cm2). No
SCUPS inversion, invented high-energy tail, or production activation.
The model is a stationary heavy ion, isotropic thermal electrons and the
coronal (zero-density) cascade limit. All input levels are bound.
"""
import numpy as np
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from .bhw_xray_high_temperature import juttner_partial_rate
from .bhw_prepare import require

MC2_KEV = 8.1871057769e-7 / 1.602176634e-9
K_KEV = 1.380649e-16 / 1.602176634e-9
C = 2.99792458e10
KEV_ERG = 1.602176634e-9

def relative(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.abs(a-b)/np.maximum(np.maximum(np.abs(a),np.abs(b)),1e-300)

def independent_rate(e,s,T,order=32):
    """Independent momentum-space Gauss-Legendre rate on each input interval.

    Normalize by direct integration of the momentum density, not Bessel K2.
    Input interpolant is the same explicit log(E)-linear sigma as D5e.
    """
    e,s=np.asarray(e,float),np.asarray(s,float)
    require(e.ndim==1 and e.size>=2 and e.shape==s.shape and
            np.all(np.isfinite(e)&(e>0)) and np.all(np.diff(e)>0) and
            np.all(np.isfinite(s)&(s>=0)) and np.isfinite(T) and T>0,'cross sections')
    theta=K_KEV*T/MC2_KEV
    def density(p):
        g=np.hypot(1,p)
        return p*p*np.exp(-p*p/((g+1)*theta))
    norm=quad(density,0,np.inf,epsabs=1e-13,epsrel=1e-10)[0]
    require(np.isfinite(norm) and norm>0,'momentum norm')
    p=np.sqrt((e/MC2_KEV)*(2+e/MC2_KEV))
    t,w=leggauss(order)
    half=np.diff(p)/2; mid=(p[:-1]+p[1:])/2
    u=mid[:,None]+half[:,None]*t
    g=np.hypot(1,u)
    ek=MC2_KEV*u*u/(g+1)
    sig=s[:-1,None]+(s[1:]-s[:-1])[:,None]*np.clip(np.log(ek/e[:-1,None])/np.log(e[1:,None]/e[:-1,None]),0,1)
    return float(C*np.sum(half[:,None]*w*density(u)*(u/g)*sig)/norm)

def conditional_tail_bound(e_max,T,a,b):
    """Conditional upper bound if sigma(E)<=a+b*log(E/e_max) for ALL E>=e_max.

    Uses v<=c. Coefficients require external physical evidence; code cannot
    establish the envelope from a finite grid. Not a production gate alone.
    """
    require(np.isfinite([e_max,T,a,b]).all() and e_max>0 and T>0 and a>=0 and b>=0,'tail envelope')
    theta=K_KEV*T/MC2_KEV
    u0=e_max/(K_KEV*T)
    from scipy.special import kve
    norm=kve(2,1/theta)
    scale=max(a,b)
    if scale==0:return 0.
    def f(v):
        u=u0+v;g=1+theta*u
        return g*np.sqrt(theta*u*(2+theta*u))*np.exp(-v)/norm*(a/scale+b/scale*np.log1p(v/u0))
    return float(C*scale*np.exp(-u0)*quad(f,0,np.inf,epsabs=1e-13,epsrel=1e-10)[0])

def classical_partial_rate(e,s,T):
    """Nonrelativistic Maxwell energy average of the SAME input cross sections.
    
    Diagnostic isolates electron-distribution/velocity convention; at high
    energy the classical velocity can exceed c and is not a physical model.
    """
    e,s=np.asarray(e,float),np.asarray(s,float)
    u=e/(K_KEV*T);scale=float(s.max())
    if scale==0:return 0.
    pref=2/np.sqrt(np.pi)*C*np.sqrt(2*K_KEV*T/MC2_KEV)
    def f(v):
        return v*np.exp(-v)*np.interp(np.log(v),np.log(u),s/scale)
    return float(pref*scale*sum(quad(f,a,b,epsabs=1e-13,epsrel=1e-9)[0] for a,b in zip(u[:-1],u[1:])))

def rate_pair(coarse,fine,T,threshold):
    """Compare actual independently supplied grids, no midpoint fabrication."""
    e,s=np.array(coarse['energy_keV']),np.array(coarse['sigma_cm2'])
    ef,sf=np.array(fine['energy_keV']),np.array(fine['sigma_cm2'])
    require(len(ef)>len(e) and e[0]==ef[0]==threshold and e[-1]==ef[-1]
            and np.all(np.isin(e,ef)),'nested grids with same exact support required')
    a=juttner_partial_rate(e,s,T,threshold);b=juttner_partial_rate(ef,sf,T,threshold)
    x=independent_rate(ef,sf,T,32);y=independent_rate(ef,sf,T,64)
    v=b['partial_rate_cm3_s']
    return dict(partial_rate_cm3_s=v,classical_same_sigma_partial_rate_cm3_s=classical_partial_rate(ef,sf,T),grid_relative=float(relative(a['partial_rate_cm3_s'],v)),
                momentum_relative=float(relative(y,v)),momentum_refinement_relative=float(relative(x,y)),
                omitted_above_grid_probability=b['omitted_above_grid_probability'],
                quadrature_error_cm3_s=b['quadrature_error_cm3_s'],complete_rate=False)

class Cascade:
    """Complete supplied downward network. Branching and linear-solve parity.

    A two-photon decay can be a total-energy channel, never a selected line.
    No fictitious radiative sink; every excited state must reach ground.
    """
    def __init__(self,levels,transitions,components):
        self.ids=[v['id'] for v in levels];self.E=np.array([v['energy_keV'] for v in levels],float)
        n=len(self.ids)
        require(n>=2 and len(set(self.ids))==n and np.all(np.isfinite(self.E)) and
                self.E[0]==0 and np.all(self.E[1:]>0) and np.all(np.diff(self.E)>=0),'level order/identity')
        ix={v:k for k,v in enumerate(self.ids)};self.A=np.zeros((n,n));seen=set()
        self.edges={}
        for v in transitions:
            i,j=ix[v['upper']],ix[v['lower']];key=(i,j)
            require(i>j and self.E[i]>self.E[j] and key not in seen and
                    np.isfinite(v['A_s_1']) and v['A_s_1']>0 and
                    v['kind'] in ('line','two_photon'),'invalid radiative channel')
            seen.add(key);self.A[i,j]=v['A_s_1'];self.edges[key]=v['kind']
        total=self.A.sum(1);require(np.all(total[1:]>0),'unclosed radiative network')
        self.B=np.divide(self.A,total[:,None],out=np.zeros_like(self.A),where=total[:,None]>0)
        self.lines={}
        for name,pair in components.items():
            i,j=ix[pair['upper']],ix[pair['lower']]
            require(j==0 and self.edges.get((i,j))=='line' and (i,j) not in self.lines.values(),'line identity')
            self.lines[name]=(i,j)
    def evaluate(self,rate):
        q=np.asarray(rate,float)
        require(q.shape==self.E.shape and q[0]==0 and np.all(np.isfinite(q)&(q>=0)),'ground excitation rates')
        visits=q.copy()
        for i in range(len(q)-1,0,-1):visits[:i]+=visits[i]*self.B[i,:i]
        other=np.linalg.solve(np.eye(len(q)-1)-self.B[1:,1:].T,q[1:])
        require(np.max(relative(visits[1:],other))<1e-10,'cascade parity')
        flow=visits[:,None]*self.B
        energy=flow*(self.E[:,None]-self.E)
        require(float(relative(energy.sum(),np.dot(q,self.E)))<1e-10 and
                float(relative(flow[:,0].sum(),q.sum()))<1e-10,'cascade conservation')
        return dict(line_erg_cm3_s={k:float(energy[i,j]*KEV_ERG) for k,(i,j) in self.lines.items()},
                    total_radiated_erg_cm3_s=float(energy.sum()*KEV_ERG),
                    cascade_relative=float(np.max(relative(visits[1:],other))))
