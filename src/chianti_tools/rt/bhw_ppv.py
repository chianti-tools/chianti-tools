"""Spatially conservative intrinsic PPV cube deposition and analytic moments.

Array convention: two transverse axes in ascending Cartesian order, then
velocity. Powers are integrated per spatial pixel and velocity bin.
"""
import numpy as np
from scipy.special import ndtr
from .bhw_velocity_profiles import gaussian_bin
from .bhw_prepare import require

def pixel_ids(ids,n,axis):
    ids=np.asarray(ids)
    require(ids.ndim==1 and ids.dtype.kind in 'iu' and np.all((ids>=0)&(ids<n**3)) and axis in (0,1,2) and n>0,'pixel IDs')
    xyz=np.unravel_index(ids,(n,n,n));a,b=[i for i in range(3) if i!=axis]
    return xyz[a]*n+xyz[b]

def deposit(pixel,velocity,sigma,power,edges,pixels):
    """Gaussian CDF bin integrals, bulk histogram, exact window tails, exact moments."""
    j=np.asarray(pixel);v,s,p,e=map(lambda x:np.asarray(x,float),(velocity,sigma,power,edges));n=len(e)-1
    require(j.ndim==1 and j.dtype.kind in 'iu' and np.all((j>=0)&(j<pixels)) and v.shape==s.shape==p.shape==j.shape and
            e.ndim==1 and n>0 and np.all(np.diff(e)>0) and all(np.isfinite(x).all() for x in (v,s,p,e)) and np.all(s>=0) and np.all(p>=0),'PPV inputs')
    sel=p>0;j,v,s,p=j[sel],v[sel],s[sel],p[sel]
    def bc(w):return np.bincount(j,weights=w,minlength=pixels).astype(float)
    L=bc(p);M=bc(p*v);Q=bc(p*v*v);S=bc(p*s*s)
    def hist(j,v,p):
        cube=np.zeros((pixels,n));b=np.searchsorted(e,v,side='right')-1;b[v==e[-1]]=n-1
        ok=(b>=0)&(b<n);np.add.at(cube,(j[ok],b[ok]),p[ok])
        tails=np.stack([np.bincount(j[v<e[0]],weights=p[v<e[0]],minlength=pixels),np.bincount(j[v>e[-1]],weights=p[v>e[-1]],minlength=pixels)],axis=-1).astype(float)
        return cube,tails
    bulk,bt=hist(j,v,p);g=s>0;thermal,tt=hist(j[~g],v[~g],p[~g]);jj,w,u,q=j[g],v[g],s[g],p[g]
    np.add.at(tt[:,0],jj,q*ndtr((e[0]-w)/u));np.add.at(tt[:,1],jj,q*ndtr((w-e[-1])/u))
    lo=np.clip(np.searchsorted(e,w-9*u,side='right')-1,0,n);hi=np.clip(np.searchsorted(e,w+9*u,side='left'),0,n)
    for i in range(0,len(w),512):
        sl=slice(i,i+512);a=lo[sl];b=hi[sl]
        k=a[:,None]+np.arange(max(0,int(np.max(b-a,initial=0))));ok=k<b[:,None];k=np.minimum(k,n-1)
        prob=gaussian_bin((e[k]-w[sl,None])/u[sl,None],(e[k+1]-w[sl,None])/u[sl,None])
        np.add.at(thermal,(np.broadcast_to(jj[sl,None],k.shape)[ok],k[ok]),(q[sl,None]*prob)[ok])
    for cube,t in ((bulk,bt),(thermal,tt)):
        require(np.all(abs(cube.sum(1)+t.sum(1)-L)<=2e-10*np.maximum(L,1e-300)),'pixel luminosity closure')
    return dict(bulk=bulk,thermal=thermal,bulk_tails=bt,thermal_tails=tt,raw_moments=np.stack([L,M,Q,S]))

def moments(raw):
    """Full analytic (not channel-centre approximated) moments from additive sums."""
    L,M,Q,S=np.asarray(raw,float)
    mu=np.divide(M,L,out=np.full_like(L,np.nan),where=L>0)
    var=np.divide(Q,L,out=np.full_like(L,np.nan),where=L>0)-mu**2
    t=np.divide(S,L,out=np.full_like(L,np.nan),where=L>0)
    require(np.all(var[L>0]>=-1e-10*np.maximum(1,np.abs(Q[L>0]/L[L>0]))),'negative variance')
    var=np.maximum(var,0.)
    return np.stack([L,mu,np.sqrt(var),np.sqrt(t),np.sqrt(var+t)])

def channel_moments(cube,edges):
    """Finite-window, channel-centre estimates, separate from analytic moments."""
    x=(edges[:-1]+edges[1:])/2
    L=cube.sum(-1);M=cube@x;Q=cube@(x*x)
    return moments(np.stack([L,M,Q,np.zeros_like(L)]))[:3]

def load_cube(path,phase='combined',kind='thermal'):
    """Load a saved sparse PPV product as [sky0, sky1, velocity] bin power."""
    from scipy.sparse import csr_matrix
    require(kind in ('thermal','bulk') and phase in ('warm_PIE','hot_CIE','combined'),'cube selection')
    with np.load(path,allow_pickle=False) as z:
        shape=tuple(z['shape']);require(len(shape)==4 and shape[0]==2,'cube shape')
        nx,ny,nv=shape[1:]
        def one(key):
            prefix=kind+'_'+key
            a=csr_matrix((z[prefix+'_data'],z[prefix+'_indices'],z[prefix+'_indptr']),shape=(nx*ny,nv))
            a.check_format(full_check=True)
            require(np.isfinite(a.data).all() and np.all(a.data>=0),'cube power')
            return a.toarray().reshape(nx,ny,nv)
        if phase=='combined':return one('warm_PIE')+one('hot_CIE')
        return one(phase)
