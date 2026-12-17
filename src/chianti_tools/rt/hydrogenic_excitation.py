"""Scoped hydrogen neutral electron-impact, ground-state, spontaneous Case A.

Anderson et al. 2000/2002 effective collision strengths; n<=5 only.
No extrapolation, He II scaling, collisional redistribution, or ion solve.
"""
import math
import numpy as np
from . import hydrogenic_cascade as c, hydrogenic_radiative as rad, hydrogenic_recombination as rr
from .hydrogenic_data import require
EV=1.602176634e-12
C=8.629132e-6
AXIS_EV=np.array([.5,1.,3.,5.,10.,15.,20.,25.])
T_AXIS=AXIS_EV*EV/rr.K

def rates(T,upper,lower,upsilon):
    """Maxwellian rate pair (up, down), cm3/s, LS statistical weights."""
    nu,lu=upper; nl,ll=lower
    rad.level(nu,lu);rad.level(nl,ll)
    require(nl<nu<=5 and math.isfinite(T) and T_AXIS[0]<=T<=T_AXIS[-1],"H I excitation support")
    require(math.isfinite(upsilon) and upsilon>=0,"effective collision strength")
    delta=c.photon_energy_erg(1,nu,nl)
    pref=C*upsilon/math.sqrt(T)
    return pref/(2*(2*ll+1))*math.exp(-delta/(rr.K*T)),pref/(2*(2*lu+1))

def strength(T,values):
    """Linear in T interpolation within original axis; exact node returns exact value."""
    v=np.asarray(values,dtype=float)
    require(v.shape==(8,) and np.all(np.isfinite(v)) and np.all(v>=0),"collision strength row")
    require(math.isfinite(T) and T_AXIS[0]<=T<=T_AXIS[-1],"H I excitation temperature")
    return float(np.interp(T,T_AXIS,v))

def injection(T,rows):
    """Ground-state impact population source per electron and neutral H, n<=5."""
    expected={(n,l,1,0) for n in range(2,6) for l in range(n)}
    require(expected<=set(rows),"incomplete ground collision rows")
    a=np.zeros(15)
    for n,l,_,_ in sorted(expected):
        a[c.index(n,l)]=rates(T,(n,l),(1,0),strength(T,rows[n,l,1,0]))[0]
    return a

def coeffs(T,rows,graph):
    require(graph.z==1 and graph.nmax==5,"excitation requires H I n=5 graph")
    return c.solve(graph,injection(T,rows))

def component_power(ne,n_parent,n_neutral,rr_coeff,exc_coeff):
    """Separate line volume emissivities [erg cm^-3 s^-1], no ion populations modified."""
    a=np.broadcast_arrays(*[np.asarray(x,float) for x in (ne,n_parent,n_neutral,rr_coeff,exc_coeff)])
    require(all(np.all(np.isfinite(x)) and np.all(x>=0) for x in a),"component input unsupported")
    e,p,g,r,q=a
    return e*p*r,e*g*q
