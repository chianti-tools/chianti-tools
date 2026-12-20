"""Independent published excitation anchors. Diagnostics only; no emitters."""
from math import sqrt, pi
import numpy as np
from . import hydrogenic_born as h, relativistic_excitation as r
from .excitation_asymptotics import model_parameters
from .bhw_prepare import require

def magnetic_total(values, J):
    """Sum explicit M=0 and M=±1,…,±J in units of the source."""
    a=np.asarray(values,float)
    require(type(J) is int and J>=0 and a.ndim>=1 and a.shape[-1]==J+1
            and np.all(np.isfinite(a)&(a>=0)), 'magnetic sublevel data')
    return a[...,0]+2*np.sum(a[...,1:],axis=-1)

def upsilon_rate(T, threshold_eV, upsilon, ground_g=2):
    """Excitation only, classical Maxwellian, cm³/s, no branching."""
    t,d,y=np.broadcast_arrays(np.asarray(T,float),np.asarray(threshold_eV,float),np.asarray(upsilon,float))
    require(np.all(np.isfinite(t)&(t>0)&np.isfinite(d)&(d>0)&np.isfinite(y)&(y>=0))
            and type(ground_g) is int and ground_g>0,'effective collision strength domain')
    return 8.629e-6*y/(ground_g*np.sqrt(t))*np.exp(-d/(h.K_EV*t))

def finite_mb_diagnostic(z,l,T,order=128,scatter_order=128):
    """MB speed/energy weight on relativistic-projectile L+T proxy.
    Only a matched-weight diagnostic, not a relativistically consistent rate.
    No extrapolation of published data; finite 48 kT window.
    """
    D,*_=model_parameters('hydrogenic',z,2,l)
    kt=h.K_EV*T
    require(np.isfinite(T) and 0<T<=3.2e7 and D+48*kt<=r.MAX_E_EV
            and type(order) is int and 16<=order<=256,'MB benchmark domain')
    x,w=h._nodes(order);s=(x+1)/2;u=48*s*s;d=D/kt
    L,R=r.cross_sections('hydrogenic',z,2,l,D+kt*u,scatter_order)
    pref=2/sqrt(pi)*sqrt(2*kt/h.HARTREE_EV)*h.V_AU_CM_S*np.exp(-d)
    return float(pref*np.dot(w,(L+R)*(d+u)*np.exp(-u)*48*s))

def compare(candidate, reference):
    require(np.isfinite(candidate) and candidate>=0 and np.isfinite(reference) and reference>0,'comparison domain')
    ratio=candidate/reference
    require(np.isfinite(ratio),'comparison ratio')
    return dict(candidate=float(candidate),reference=float(reference),ratio=float(ratio),
                relative=float(ratio-1),within_diagnostic_20pct=bool(abs(ratio-1)<=.2),
                production_activation=False)
