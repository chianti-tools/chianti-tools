"""Read-only differential e-ion free-free and selected-line bin products.

Temperature-weighted ion emission measures use linear deposition in log T.
No renormalization to band powers, extrapolation, or population calculation.
Warm support at the tabulated domain edge is sampled on the temperature grid;
EM support is not geometric or bolometric coverage.
"""
import numpy as np
from .bhw_pie_emission import BANDS, K_EV, RY_EV, FF_CONSTANT
from .bhw_synthetic_spectrum import HC_EV_A, bin_lines, require

class Moments:
    def __init__(self, logt, charges):
        self.logt=np.asarray(logt,float); self.charges=tuple(charges)
        require(self.logt.ndim==1 and len(self.logt)>=2 and np.isfinite(self.logt).all()
                and (np.diff(self.logt)>0).all() and len(set(self.charges))==len(self.charges)
                and all(q>0 for q in self.charges),'moment axes')
        self.em=np.zeros((len(self.charges),len(self.logt)))
        self.total=np.zeros(len(self.charges))
    def add(self,t,em):
        t,em=np.asarray(t,float),np.asarray(em,float)
        require(t.ndim==1 and em.shape==(len(t),len(self.charges)) and
                np.isfinite(t).all() and (t>0).all() and np.isfinite(em).all() and (em>=0).all(),'state EM')
        x=np.log10(t)
        require(np.all((x>=self.logt[0])&(x<=self.logt[-1])),'temperature bounds')
        i=np.clip(np.searchsorted(self.logt,x,side='right')-1,0,len(self.logt)-2)
        w=(x-self.logt[i])/(self.logt[i+1]-self.logt[i])
        for j,v in enumerate(em.T):
            self.em[j]+=np.bincount(i,weights=v*(1-w),minlength=len(self.logt))
            self.em[j]+=np.bincount(i+1,weights=v*w,minlength=len(self.logt))
        self.total+=em.sum(0)
    def verify(self):
        require(np.allclose(self.em.sum(1),self.total,rtol=2e-12,atol=0),'EM conservation')

def ion_em(t,nh,ne,f,v,zs,ab,bare=False):
    t,nh,ne,f,v,ab=map(lambda a:np.asarray(a,float),(t,nh,ne,f,v,ab))
    require(t.ndim==1 and nh.shape==ne.shape==v.shape==t.shape and ab.shape==(len(zs),)
            and f.shape==(len(t),sum(z+1 for z in zs)) and all(np.isfinite(a).all() for a in (t,nh,ne,f,v,ab))
            and (t>0).all() and (nh>0).all() and (ne>=0).all() and (v>0).all()
            and (ab>0).all() and (f>=0).all(),'frozen state')
    out=np.zeros((len(t),len(zs) if bare else max(zs)))
    p=0; density=np.zeros(len(t)); scale=ne*nh*v
    for j,z in enumerate(zs):
        frac=f[:,p:p+z+1];p+=z+1
        require(np.allclose(frac.sum(1),1,rtol=0,atol=2e-10),'fraction closure')
        density+=nh*ab[j]*(frac@np.arange(z+1))
        if bare:out[:,j]=scale*ab[j]*frac[:,-1]
        else:out[:,:z]+=scale[:,None]*ab[j]*frac[:,1:]
    require(np.allclose(density,ne,rtol=2e-8,atol=1e-30),'electron closure')
    return out

def differential(moments,energies,models,merged):
    """erg/s/eV and covered charge-squared EM fraction at supplied energies."""
    e=np.asarray(energies,float)
    require(e.ndim==1 and np.isfinite(e).all() and (e>0).all(),'energy')
    moments.verify();power=np.zeros(len(e));support=np.zeros(len(e))
    total=sum(q*q*v for q,v in zip(moments.charges,moments.total))
    for q,em in zip(moments.charges,moments.em):
        keep=em>0
        if not keep.any():continue
        t=10**moments.logt[keep];w=em[keep]*q*q
        kt=K_EV*t;g=np.log10(RY_EV*q*q/kt)
        u=e[None,:]/kt[:,None];lu=np.log10(u)
        m=models[q] if merged else models
        if merged: lo,hi,glo,ghi=m.u[0],m.u[-1],m.g[0],m.g[-1]
        else: lo,hi,glo,ghi=np.log10(m.bounds)
        G=np.broadcast_to(g[:,None],u.shape)
        ok=(lu>=lo)&(lu<=hi)&(G>=glo)&(G<=ghi)
        val=np.zeros_like(u)
        raw=m.fn(np.column_stack((lu[ok],G[ok])))
        val[ok]=np.exp(raw) if merged else raw
        power+=np.sum((FF_CONSTANT*np.sqrt(t)/kt*w)[:,None]*np.exp(-u)*val,axis=0)
        support+=np.sum(w[:,None]*ok,axis=0)
    require(np.isfinite(power).all() and (power>=0).all(),'positive differential')
    return power,np.clip(support/total,0,1) if total>0 else np.ones(len(e))

def integrate(moments,edges,models,merged,order=4):
    edges=np.asarray(edges,float)
    require(edges.ndim==1 and len(edges)>1 and (edges>0).all() and (np.diff(edges)>0).all() and np.isfinite(edges).all(),'bin edges')
    x,w=np.polynomial.legendre.leggauss(order)
    mid=(edges[:-1]+edges[1:])/2;half=np.diff(edges)/2
    nodes=mid[:,None]+half[:,None]*x
    p,s=differential(moments,nodes.ravel(),models,merged)
    return half*(p.reshape(nodes.shape)@w),np.min(s.reshape(nodes.shape),axis=1)

def wavelength_product(energy_edges,continuum,line_energy,baseline,approx):
    """Conservative bin powers with exact reciprocal wavelength edges.
    Continuum NaNs remain unavailable; line-only powers stay independently usable.
    """
    x=np.asarray(energy_edges,float);c=np.asarray(continuum,float)
    require(c.shape==(len(x)-1,) and np.all(np.isnan(c)|((c>=0)&np.isfinite(c))),'continuum shape')
    b,l=bin_lines(line_energy,baseline,x);a,m=bin_lines(line_energy,approx,x)
    wave=HC_EV_A/x[::-1];width=np.diff(wave)
    return dict(wavelength_edges_A=wave,continuum_bin_power_erg_s=c[::-1],
                baseline_line_bin_power_erg_s=b[::-1],ceiling_line_increment_bin_power_erg_s=a[::-1],
                known_combined_bin_power_erg_s=(c+b)[::-1],
                continuum_density_erg_s_A=c[::-1]/width,
                known_combined_density_erg_s_A=(c+b)[::-1]/width,
                baseline_line_outside_erg_s=l,ceiling_line_outside_erg_s=m)
