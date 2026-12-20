"""Scoped pair-free thermal e-e free-free, Nozawa et al. (2009), A&A 499, 661.
Coefficients read from caller-supplied authenticated C25 source, not bundled.
No out-of-domain spectral extrapolation; no change to ion fractions or e-i.
"""
import re
import numpy as np
from scipy.special import exp1, gamma
from scipy.integrate import quad
from .bhw_prepare import require

K_EV=8.617333262145e-5
REST_EV=510998.95
EV_ERG=1.602176634e-12
FACTOR=REST_EV*EV_ERG*6.6524587321e-25*2.99792458e10/137.035999084
TMIN,TMAX=1e8,1e10
XMIN,XMAX=1e-4,10.
BANDS=((1.5,3.1),(3.1,13.6),(100.,10000.))

def read_coefficients(source_text):
    arrays={}
    for name,shape in [('aII',(9,3)),('bII',(9,2)),('cII',(7,5)),('aIII',(9,3)),('bIII',(9,2)),('Gf1',(3,5)),('Gf2',(2,5))]:
        dims=''.join(r'\['+str(n)+r'\]' for n in shape)
        found=re.findall(r'static const double '+name+dims+r'\s*=\s*\{(.*?)\};',source_text,re.S)
        require(len(found)==1,'unique coefficient '+name)
        st=re.sub(r'//[^\n]*','',found[0])
        vals=np.array([float(s) for s in re.findall(r'[+-]?\d+\.\d+e[+-]\d+',st,re.I)])
        require(vals.size==np.prod(shape) and np.isfinite(vals).all(),'coefficient shape')
        arrays[name]=vals.reshape(shape)
    return arrays

class ElectronElectron:
    def __init__(self,arrays):
        self.a=arrays
    def _params(self,t):
        t=np.asarray(t,float)
        require(np.isfinite(t).all() and np.all((t>=TMIN)&(t<=TMAX)),'temperature outside scoped domain')
        th=K_EV*t/REST_EV; region=K_EV*t<=300000.
        A=np.zeros(t.shape+(3,)); B=np.zeros(t.shape+(2,)); C=np.zeros(t.shape+(5,))
        for m,r in ((region,'II'),(~region,'III')):
            if m.any():
                A[m]=np.polynomial.polynomial.polyval(th[m]**.125,self.a['a'+r]).T
                B[m]=np.polynomial.polynomial.polyval(th[m]**.125,self.a['b'+r]).T
                if r=='II':C[m]=np.polynomial.polynomial.polyval(th[m]**(1/6), self.a['cII']).T
        return th,A,B,C
    @staticmethod
    def _shape(x,A,B,C):
        return ((A[...,2]*x+A[...,1])*x+A[...,0]+np.exp(x)*exp1(x)*(B[...,0]+B[...,1]*x))*(1+sum(C[...,i]*x**((i+2)/8) for i in range(5)))
    def spectrum(self,t,x):
        t,x=np.broadcast_arrays(np.asarray(t,float),np.asarray(x,float))
        require(np.isfinite(x).all() and np.all((x>=XMIN)&(x<=XMAX)),'photon window')
        th,A,B,C=self._params(t)
        y=FACTOR*th**1.5*np.exp(-x)*self._shape(x,A,B,C)
        require(np.isfinite(y).all() and np.all(y>0),'positive e-e spectrum')
        return y # d (power / ne^2) / dx
    def band(self,t,lo,hi,order=64):
        t=np.asarray(t,float)
        require(t.ndim==1 and 0<lo<hi,'band')
        th,A,B,C=self._params(t)
        rawlo=lo/(K_EV*t);rawhi=hi/(K_EV*t)
        l=np.maximum(rawlo,XMIN);h=np.minimum(rawhi,XMAX)
        valid=h>l; full=valid&(rawlo>=XMIN)&(rawhi<=XMAX)
        out=np.zeros(len(t))
        if valid.any():
            a=np.log(l[valid]);b=np.log(h[valid]);n,w=np.polynomial.legendre.leggauss(order)
            x=np.exp((a+b)[:,None]/2+(b-a)[:,None]/2*n)
            y=self._shape(x,A[valid,None,:],B[valid,None,:],C[valid,None,:])
            require(np.isfinite(y).all() and np.all(y>0),'positive quadrature')
            out[valid]=FACTOR*th[valid]**1.5*(b-a)/2*np.sum(w*x*np.exp(-x)*y,axis=1)
        return out,np.where(full,2,np.where(valid,1,0)).astype(np.uint8)
    def bolometric_fit(self,t):
        """Analytic 0..infinity integral of fit, not a validated spectrum outside window."""
        th,A,B,C=self._params(np.asarray(t,float))
        G=A[...,0]+A[...,1]+2*A[...,2]+B[...,0]+B[...,1]/2
        for j in range(5):
            s=(j+2)/8
            G+=C[...,j]*sum(A[...,i]*gamma(i+s+1) for i in range(3))
            G+=C[...,j]*sum(B[...,i]*gamma(i+s+1)/(i+s+1) for i in range(2))
        require(np.all(G>0),'positive total')
        return FACTOR*th**1.5*G
    def c25_total(self,t):
        th,A,B,C=self._params(np.asarray(t,float))
        G=A[...,0]+A[...,1]+2*A[...,2]+B[...,0]+B[...,1]/2
        G+=np.einsum('...i,ij,...j->...',A,self.a['Gf1'],C)+np.einsum('...i,ij,...j->...',B,self.a['Gf2'],C)
        return FACTOR*th**1.5*G
    def reference(self,t,lo,hi):
        l=max(lo/(K_EV*t),XMIN);h=min(hi/(K_EV*t),XMAX)
        if h<=l:return 0.
        return quad(lambda x:float(self.spectrum(t,x))/FACTOR,l,h,epsabs=1e-12,epsrel=1e-10)[0]*FACTOR

def accumulate(power,full,partial,unavailable,ids,t,ne,vol,model):
    ids,t,ne,vol=map(np.asarray,(ids,t,ne,vol))
    require(ids.shape==t.shape==ne.shape==vol.shape and ids.dtype.kind in 'iu' and np.all((ids>=0)&(ids<len(power))) and np.all(np.isfinite(ne)&(ne>=0)&np.isfinite(vol)&(vol>0)),'frozen inputs')
    totals=np.zeros(3)
    for j,(lo,hi) in enumerate(BANDS):
        rate,status=model.band(t,lo,hi)
        p=rate*ne**2*vol
        require(np.isfinite(p).all() and np.all(p>=0),'finite power')
        np.add.at(power[:,j],ids,p)
        np.add.at(full[:,j],ids[status==2],vol[status==2])
        np.add.at(partial[:,j],ids[status==1],vol[status==1])
        np.add.at(unavailable[:,j],ids[status==0],vol[status==0])
        totals[j]=p.sum()
    return totals
