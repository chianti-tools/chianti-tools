"""M12.10.6 candidate: narrowly scoped atomic-support recovery.

No extension of the qualified domain. An approximate finite cascade is not
a relativistic cross section, and a total recombination rate is not a line.
"""
import numpy as np
from scipy.special import logsumexp
from . import high_temperature_policy as hp

# Mutually exclusive coefficient paths (population provenance is independent).
COEFFICIENT_PATHS = ("unavailable", "inherited_known", "inherited_endpoint",
                     "inherited_source_diagnostic", "classical_knot_model",
                     "cold_endpoint_strength_actual_T")


def midpoint_interpolation(t, nodes, values, *, tolerance=.02):
    """Interpolate only within adjacent even nodes checked by a direct midpoint.

    Odd samples lie at the geometric midpoint. All three must be positive
    finite; a bad sample or failed error gate invalidates its entire interval.
    This is numerical validation, not source-temperature qualification.
    """
    t,n,v=map(lambda x:np.asarray(x,float),(t,nodes,values))
    if (t.ndim!=1 or n.ndim!=1 or v.shape!=n.shape or len(n)<3 or len(n)%2!=1
            or not np.all(np.isfinite(t)&(t>0)) or not np.all(np.isfinite(n)&(n>0))
            or not np.all(np.diff(n)>0) or not 0<tolerance<1):
        raise ValueError("invalid checked sample grid")
    if not np.allclose(np.log(n[1::2]),(np.log(n[:-2:2])+np.log(n[2::2]))/2,rtol=0,atol=1e-12):
        raise ValueError("non-geometric midpoint")
    a,b,c=v[:-2:2],v[1::2],v[2::2]
    good=np.isfinite(a)&np.isfinite(b)&np.isfinite(c)&(a>0)&(b>0)&(c>0)
    err=np.full(a.shape,np.inf)
    err[good]=np.abs(np.expm1((np.log(a[good])+np.log(c[good]))/2-np.log(b[good])))
    good &= err<=tolerance
    coarse=n[::2]
    i=np.searchsorted(coarse,t,side="right")-1
    i=np.clip(i,0,len(coarse)-2)
    ok=(t>=coarse[i])&(t<=coarse[i+1])&good[i]
    out=np.full(t.shape,np.nan)
    k=i[ok];w=np.log(t[ok]/coarse[k])/np.log(coarse[k+1]/coarse[k])
    out[ok]=np.exp((1-w)*np.log(a[k])+w*np.log(c[k]))
    return out,good,err


class MixedIron:
    """Use restored D5e6e links at actual T; only incomplete links use frozen rates.

    This is a sensitivity model, NOT new high-T total rate qualification.
    Incomplete links with no positive finite endpoint pair DEMAND original
    whole-element fallback. No rates invented from zero fractions.
    """
    def __init__(self, model, warm):
        if model.layout!=warm.layout:
            raise ValueError("rate layout mismatch")
        self.model=model
        self.endpoint_K=float(min(warm.temperature_K[-1],hp.SEAM))
        c,r=warm.evaluate_balance(np.array([self.endpoint_K]))
        i=model.layout.stage_index(26,0)
        self.c=c[0,i:i+26];self.r=r[0,i+1:i+27]
        self.complete=tuple(q for q in range(26) if (26,q) in model.links)
        self.missing=tuple(q for q in range(26) if q not in self.complete)
        ix=list(self.missing)
        self.usable=bool(np.all(np.isfinite(self.c[ix])&(self.c[ix]>0)&np.isfinite(self.r[ix])&(self.r[ix]>0)))
        self.max_log_flux_error=0.
        self.rows=0

    def evaluate(self,t):
        t=np.asarray(t,float)
        if t.ndim!=1 or not np.all(np.isfinite(t)&(t>hp.SEAM)&(t<=hp.LIMIT)):
            raise ValueError("mixed Fe outside declared temperature range")
        if not self.usable:
            raise ValueError("incomplete endpoint link; use inherited fallback")
        a=np.empty((len(t),26));b=np.empty_like(a)
        for q in range(26):
            if q in self.complete:
                a[:,q],b[:,q]=hp.logs(t,*self.model.links[26,q])[:2]
            else:
                a[:,q]=np.log(self.c[q]);b[:,q]=np.log(self.r[q])
        w=np.column_stack((np.zeros(len(t)),np.cumsum(a-b,axis=1)))
        w-=logsumexp(w,axis=1,keepdims=True)
        err=float(np.max(np.abs(w[:,:-1]+a-w[:,1:]-b),initial=0))
        if err>5e-10:raise ValueError("mixed Fe adjacent flux closure")
        f=np.exp(w)
        if not np.allclose(f.sum(1),1,rtol=0,atol=2e-12):
            raise ValueError("mixed Fe population normalization")
        self.max_log_flux_error=max(self.max_log_flux_error,err);self.rows+=len(t)
        return f

    def audit(self):
        return dict(analytical_lower_charges=list(self.complete),endpoint_lower_charges=list(self.missing),
                    frozen_rate_endpoint_K=self.endpoint_K,endpoint_pairs_positive=self.usable,
                    rows=self.rows,max_log_flux_error=self.max_log_flux_error,
                    new_qualified_links=0)


def cold_forbidden(op,t,ne,ni):
    """Use actual kinetic T in detailed balance, endpoint Upsilon only.

    The input ion populations are not changed. An approximate collision
    strength cannot establish true cold PIE, charge exchange, or neutrals.
    """
    t,ne,ni=map(lambda v:np.asarray(v,float),(t,ne,ni))
    if (t.ndim!=1 or ne.shape!=t.shape or ni.shape!=t.shape or
        not np.all(np.isfinite(t)&(t>0)&(t<op.bounds[0])&np.isfinite(ne)&(ne>=0)&np.isfinite(ni)&(ni>=0))):
        raise ValueError("cold forbidden domain")
    p,good,res=op.populations(t,ne)
    good &= np.isfinite(res)&(res<=1e-9)
    power=np.column_stack([ni*p[:,u]*photon for _,u,photon,_ in op.matches])
    ok=good[:,None]&np.isfinite(power)&(power>=0)
    ok[ni==0]=True;power[ni==0]=0.
    return np.where(ok,power,0.),ok
