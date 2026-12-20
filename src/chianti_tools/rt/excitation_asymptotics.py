"""Formal high-energy nonrelativistic direct PWB diagnostics, not a rate backend.

A dimensionless momentum-space limit is not a relativistic scattering model.
No cross-section extrapolation beyond the predecessor energy ceiling, no
exchange/intercombination/cascade model and no thermal-rate integration.
"""
from math import log, sqrt, pi, fsum
from functools import lru_cache
import numpy as np
from scipy.special import beta
from scipy.integrate import quad
from . import hydrogenic_born as h
from . import heliumlike_born as he
from .bhw_prepare import require

@lru_cache(None)
def moments(n,l):
    """J = integral I(q)^2 / q^3 dq. Dipoles: J = -C² ln q_min + K.
    Others: J -> K. Infinite-upper-limit analytic beta moments.
    q is scaled dimensionless momentum, not projectile kinetic energy.
    """
    a,N,p=h._rational(n,l);m=2*(n+1);p2=np.convolve(p,p)
    c2=float(N*N*p2[0]/a**(2*m)) if l==1 else 0.
    terms=[]
    if l==1:terms.append(c2*(log(a)-.5*fsum(1/j for j in range(1,m))))
    for j,v in enumerate(p2):
        if v==0:continue
        s=l-1+j
        if s==0 and l==1:continue
        require(0<s<m,'integrable beta moment')
        terms.append(.5*N*N*float(v)*a**(2*(s-m))*beta(s,m-s))
    k=fsum(terms)
    require(np.isfinite(k) and (l==1 or k>0) and (c2>0 if l==1 else c2==0),'invalid moment')
    return c2,k

def reference_moments(n,l):
    """Independent subtracted momentum integral, stable dipole residual at zero."""
    a,N,p=h._rational(n,l);m=2*(n+1)
    c2=float((N*p[0]/a**(2*(n+1)))**2) if l==1 else 0.
    def residual(q):
        if l!=1:return float(h.radial_form(n,l,q))**2/q**3
        # I²/q² = N² P(q²)²/(a²+q²)^m; expm1 prevents cancellation.
        t=q*q;delta=np.polynomial.polynomial.polyval(t,p[1:])*t if len(p)>1 else 0.
        fac=np.exp(-m*np.log1p(t/(a*a)))
        return N*N/a**(2*m)*((2*p[0]*delta+delta*delta)*fac+p[0]**2*np.expm1(-m*np.log1p(t/(a*a))))/q
    lo=quad(residual,0,1,epsabs=1e-13,epsrel=1e-10)[0]
    hi=quad(lambda q:float(h.radial_form(n,l,q))**2/q**3,1,np.inf,epsabs=1e-13,epsrel=1e-10)[0]
    return c2,lo+hi

def dimensionless_integral(n,l,R):
    """Formal exact PWB momentum integral at incident/threshold ratio R.
    Not an energy-resolved physical cross section. Similarity threshold
    d_scaled=(1-1/n²)/2 in Hartree units.
    """
    h._term(n,l);require(np.isfinite(R) and 1<R<=1e7,'formal ratio domain')
    d=.5*(1-1/n**2);ki=sqrt(2*d*R);kf=sqrt(2*d*(R-1))
    hi=ki+kf;lo=2*d/hi
    return quad(lambda u:(float(h.radial_form(n,l,np.exp(u)))/np.exp(u))**2,log(lo),log(hi),epsabs=1e-13,epsrel=1e-10,limit=300)[0]

def formal_limit(n,l,R):
    h._term(n,l);require(np.isfinite(R) and 1<R<=1e7,'formal ratio domain')
    c,k=moments(n,l);d=.5*(1-1/n**2)
    # q_min ~ sqrt(d/(2R)); leading dipole log plus constant.
    return k+c*.5*log(2*R/d)

def model_parameters(family,z,n,l):
    h._term(n,l)
    if family=='hydrogenic':a=float(z);D=h.threshold_ev(z,n);N=1;g=2
    elif family=='helium_like':a=he.charge(z);D=he.threshold_ev(z,n);N=2;g=1
    else:raise ValueError('unsupported family')
    c,k=moments(n,l);d=D/h.HARTREE_EV
    f=2*d*(2*l+1)*N*c/a**2
    # Omega = g * 2E/Eh * sigma/(pi a0²). Slope in ln(E/D).
    slope=4*g*(2*l+1)*N*c/a**2
    omega_const=8*g*(2*l+1)*N/a**2*(k+c*.5*log(2/(d/a**2)))
    return D,a,N,g,f,slope,omega_const

def hydrogen_oscillator(n):
    """Independent closed-form 1s->np optical f for infinite-mass H."""
    require(type(n) is int and 2<=n<=5,'shell')
    return 256*n**5*(n-1)**(2*n-4)/(3*(n+1)**(2*n+4))

def asymptotic_sigma(family,z,n,l,E):
    """Compare the formal asymptote ONLY at E within accepted diagnostic ceiling."""
    D,a,N,g,f,slope,const=model_parameters(family,z,n,l)
    require(np.isfinite(E) and D<E<=h.E_LIMIT_EV,'outside predecessor diagnostic energy window')
    omega=slope*log(E/D)+const
    require(np.isfinite(omega) and omega>0,'asymptote not positive at this energy')
    return omega*pi*h.A0_CM**2*h.HARTREE_EV/(2*g*E)

def scups_endpoint(row):
    """Audit source metadata only. Do not evaluate scaled interpolation beyond knots.
    The allowed-type logarithmic slope is 4gf/delta_E_Ryd per CHIANTI TR13.
    Type 2/3 source limits are not dipole slopes; triplet exchange stays held.
    """
    k=row.spline_type;d=row.delta_e_ryd;gf=row.gf;high=row.high_t_limit
    require(np.isfinite([d,gf,high]).all() and d>0,'invalid header')
    end=float(row.scaled_y[-1]) if row.scaled_x[-1]==1 else None
    expected=4*gf/d if k in (1,4) and gf>0 else None
    meaningful=expected is not None and high>=0
    rel=abs(high-expected)/max(abs(high),expected) if meaningful else None
    err=abs(end-high)/max(abs(end),abs(high),1e-300) if end is not None and high>=0 and k in (1,4) else None
    return dict(lower=row.lower,upper=row.upper,delta_e_ryd=d,gf=gf,high_t_limit=high,spline_type=k,
                scaled_endpoint=end,bethe_slope_from_gf=expected,header_relative=rel,knot_header_relative=err,
                status='allowed_header_consistent' if rel is not None and rel<=.005 else 'held_allowed_header_mismatch' if rel is not None else 'held_missing_allowed_limit' if k in (1,4) else 'non_dipole_or_exchange_source_only')
