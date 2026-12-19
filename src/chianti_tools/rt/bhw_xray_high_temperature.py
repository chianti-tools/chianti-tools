"""D5e: coverage attribution and bounded high-temperature diagnostics.

No ionization solver. Classical source-supported extension is a diagnostic,
not a relativistic correction or production coefficient. Unknown is not zero.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import kve
from . import bhw_xray_lines as x
from .bhw_prepare import require

REASONS = ('known', 'source_range_unverified', 'below_source',
           'above_source', 'density_policy', 'classical_policy_only',
           'coefficient_table_gap')

def classify(label, t, ne, status):
    """Exclusive primary reason per cell/component, with density before policy.

    Source bounds are strict as in D2. Known support dominates only if it
    lies within the original D2 policy. Combined violations use the stated
    priority; separate diagnostics can inspect the original state.
    """
    t,ne,s = np.asarray(t,float),np.asarray(ne,float),np.asarray(status)
    require(t.ndim==1 and ne.shape==t.shape and s.ndim==2 and s.shape[0]==len(t)
            and np.all(np.isfinite(t)&(t>0)&np.isfinite(ne)&(ne>=0))
            and np.isin(s,[0,1,2]).all(),'invalid state/status')
    r=np.full(s.shape,6,np.uint8)
    b=x.SOURCE_BOUNDS[label]
    if b is None:
        require(not np.any(s),'held line marked known')
        return np.full(s.shape,1,np.uint8)
    lo,hi=np.nextafter(b[0],np.inf),np.nextafter(b[1],0.)
    limit=x.temperature_bounds(label)[1]
    r[t>limit]=5
    r[ne>x.NE_MAX]=4
    r[t>hi]=3
    r[t<lo]=2
    ok=s>0
    require(not np.any(ok & (r!=6)),'known outside D5d support')
    r[ok]=0
    return r

def diagnostic_bounds(label):
    """Only new temperatures within documented source, and frozen hot phase."""
    b=x.SOURCE_BOUNDS[label]
    if b is None:return None
    lo=np.nextafter(x.temperature_bounds(label)[1],np.inf)
    hi=min(1e9,np.nextafter(b[1],0.))
    return (float(lo),float(hi)) if hi>lo else None

def juttner_partial_rate(energy_keV, sigma_cm2, temperature_K, threshold_keV):
    """Tabulated sigma*v Maxwell-Juttner average over supplied energy support.

    Log-energy linear interpolation of cross section, no invented tail.
    Return partial rate, probability above the last node (NOT a bound on
    omitted rate), and quadrature error. First energy must equal physical
    threshold. Stationary heavy target; isotropic thermal electrons.
    """
    e,s=np.asarray(energy_keV,float),np.asarray(sigma_cm2,float)
    require(e.ndim==1 and e.size>=2 and s.shape==e.shape
            and np.all(np.isfinite(e)&(e>0)) and np.all(np.diff(e)>0)
            and np.all(np.isfinite(s)&(s>=0)) and e[0]==threshold_keV
            and np.isfinite(temperature_K) and temperature_K>0,'cross section/temperature')
    mec2_keV=8.1871057769e-7/1.602176634e-9
    theta=x.K*temperature_K/8.1871057769e-7
    norm=kve(2,1/theta)
    require(np.isfinite(norm) and norm>0,'Juttner normalization')
    # u = kinetic energy / kT; density = gamma*p/(mc) exp(-u)/K2_scaled.
    def pdf(u):
        g=1+theta*u
        return g*np.sqrt(theta*u*(2+theta*u))*np.exp(-u)/norm
    u=e/(mec2_keV*theta)
    def integrand(v):
        g=1+theta*v
        beta=np.sqrt(theta*v*(2+theta*v))/g
        return pdf(v)*beta*2.99792458e10*np.interp(np.log(v),np.log(u),s)
    scale=float(s.max())*2.99792458e10
    parts=[quad(lambda v:integrand(v)/scale,a,b,epsabs=1e-12,epsrel=1e-9,limit=100)
           for a,b in zip(u[:-1],u[1:])] if scale else []
    tail=quad(pdf,u[-1],np.inf,epsabs=1e-12,epsrel=1e-9)[0]
    return dict(partial_rate_cm3_s=scale*sum(p[0] for p in parts),
                quadrature_error_cm3_s=scale*sum(p[1] for p in parts),
                omitted_above_grid_probability=tail,complete_rate=False)
