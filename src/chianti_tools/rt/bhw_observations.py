"""Idealized, flux-conservative Gaussian response for frozen binned emission.

Inputs are bin-integrated additive powers/fluxes, modeled uniformly within
each input bin. No inference of unresolved emissivity, detector calibration,
foreground attenuation, redshift, or excluded intrinsic luminosity.
"""
import numpy as np
from scipy.special import ndtr
from numpy.polynomial.legendre import leggauss
from .bhw_prepare import require
from .bhw_velocity_profiles import gaussian_bin

MPC_CM=3.0856775814913673e24
ARCSEC_RAD=np.pi/(180*3600)
FWHM_SIGMA=2*np.sqrt(2*np.log(2))

def edges(x):
    a=np.asarray(x,float)
    require(a.ndim==1 and len(a)>1 and np.isfinite(a).all() and np.all(np.diff(a)>0),'valid bin edges')
    return a

def gaussian_response(source,target,sigma,order=16):
    """Output-bin x input-bin probabilities, plus low/high escaped fractions.

    Gaussian CDF integrals averaged over uniform input bins using composite
    Gauss-Legendre quadrature (subinterval width <= 2 sigma). Zero sigma
    uses exact interval overlap. No renormalization or periodic wrapping.
    """
    x,y=edges(source),edges(target)
    require(np.isfinite(sigma) and sigma>=0 and order in (8,16,32),'response width/order')
    if sigma==0:
        d=np.diff(x)
        m=np.maximum(0,np.minimum(y[1:,None],x[None,1:])-np.maximum(y[:-1,None],x[None,:-1]))/d
        tails=np.stack([np.clip((y[0]-x[:-1])/d,0,1),np.clip((x[1:]-y[-1])/d,0,1)])
    else:
        nodes,weights=leggauss(order);m=np.empty((len(y)-1,len(x)-1));tails=np.empty((2,len(x)-1))
        for j,(lo,hi) in enumerate(zip(x[:-1],x[1:])):
            ratio=(hi-lo)/sigma
            require(np.isfinite(ratio) and ratio<=4096,'unresolved narrow response; refine grid or use zero-width limit explicitly')
            sub=max(1,int(np.ceil(ratio/2)));q=np.linspace(lo,hi,sub+1)
            pos=((q[:-1,None]+q[1:,None])/2+(q[1:,None]-q[:-1,None])*nodes/2).ravel()
            wt=np.tile(weights/(2*sub),sub)
            t=(y[:,None]-pos)/sigma
            m[:,j]=gaussian_bin(t[:-1],t[1:])@wt
            tails[:,j]=[ndtr(t[0])@wt,ndtr(-t[-1])@wt]
    require(np.isfinite(m).all() and np.isfinite(tails).all() and np.all(m>=0) and np.all(tails>=0) and np.max(abs(m.sum(0)+tails.sum(0)-1))<=2e-12,'response probability closure')
    return m,tails

def flux_scale(distance_mpc):
    require(np.isfinite(distance_mpc) and distance_mpc>0,'positive distance')
    d=distance_mpc*MPC_CM
    require(np.isfinite(d) and np.isfinite(d*d) and d*d>0,'distance range')
    return 1/(4*np.pi*d*d)

def angular_edges(spatial_cm,distance_mpc):
    flux_scale(distance_mpc)
    return edges(spatial_cm)/(distance_mpc*MPC_CM*ARCSEC_RAD)

def spectral(p,response):
    p=np.asarray(p,float);m,t=response
    require(p.ndim>=1 and p.shape[-1]==m.shape[1] and np.isfinite(p).all() and np.all(p>=0),'spectral input')
    return p@m.T,p@t.T

def spatial(p,rx,ry):
    """Full field, zero outside; return convolved integrated map and escaped power."""
    p=np.asarray(p,float);x,tx=rx;y,ty=ry
    require(p.ndim==2 and p.shape==(x.shape[1],y.shape[1]) and np.isfinite(p).all() and np.all(p>=0),'spatial input')
    out=x@p@y.T
    # Disjoint escape: outside x (any y) plus inside x/outside y.
    sx=tx.sum(0);sy=ty.sum(0)
    loss=float(sx@p@np.ones(p.shape[1])+x.sum(0)@p@sy)
    return out,loss

def aperture_weights(rx,ry,window):
    x,_=rx;y,_=ry;b=np.asarray(window)
    require(b.shape==(2,2) and b.dtype.kind in 'iu' and np.all(b[:,0]>=0) and np.all(b[:,1]>b[:,0]) and b[0,1]<=x.shape[0] and b[1,1]<=y.shape[0],'aperture bounds')
    wx=x[slice(*b[0])].sum(0);wy=y[slice(*b[1])].sum(0)
    return wx[:,None]*wy[None,:]

def weighted_spectrum(cube,weights):
    c=np.asarray(cube,float);w=np.asarray(weights,float)
    require(c.ndim==3 and c.shape[:2]==w.shape and np.isfinite(c).all() and np.isfinite(w).all() and np.all(c>=0) and np.all((w>=0)&(w<=1+2e-12)),'weighted cube')
    return w.ravel()@c.reshape(-1,c.shape[-1])
