"""Private BHW integration of accepted *approximate* D5e.6e/f atomic data.

No new qualified total rates, no automatic promotion of finite relativistic
diagnostics. The pre-existing strict populations and coefficients are immutable.
"""
import numpy as np
from chianti_tools.rt import high_temperature_data as data
from chianti_tools.rt import high_temperature_policy as policy


class ResidualPopulation:
    def __init__(self, root, cie, layout, abundance):
        self.cie = cie
        self.model = data.load(root, confirm_private_approximate=True).model(layout, abundance)
        cap = min(cie.bounds[1], policy.SEAM)
        # Interpolate the actual frozen reference, not the last arbitrary node.
        f = np.array([np.interp(np.log10(cap), cie.logt, x) for x in cie.frac.T])
        self.endpoint = cap, f
        self.status_names = ("tabulated_or_cold_endpoint", "capped", "analytical")
        self.counts = np.zeros((3, len(layout.atomic_numbers)), np.int64)

    def evaluate(self, t, nh):
        t,nh = np.asarray(t,float),np.asarray(nh,float)
        if t.shape != nh.shape or t.ndim != 1 or not np.all(np.isfinite(t)&(t>0)&np.isfinite(nh)&(nh>0)):
            raise ValueError("invalid residual population state")
        f = np.column_stack([np.interp(np.log10(t), self.cie.logt, x) for x in self.cie.frac.T])
        hot = t > policy.SEAM
        status = np.zeros((len(t), len(self.model.ab)), np.uint8)
        if hot.any():
            r = self.model.evaluate(t[hot],nh[hot],"extended",self.endpoint,above_limit_cap=True)
            f[hot] = r.fractions
            status[hot] = r.status
        for k in range(3):
            self.counts[k] += (status==k).sum(0)
        for a,b in zip(self.cie.layout.offsets[:-1],self.cie.layout.offsets[1:]):
            if not np.allclose(f[:,a:b].sum(1),1,rtol=0,atol=2e-12):
                raise ValueError("residual charge closure")
        ne=nh*(f@self.cie.weights)
        if not np.all(np.isfinite(f)&(f>=0)) or not np.all(np.isfinite(ne)&(ne>=0)):
            raise ValueError("invalid residual charge fractions")
        return f,ne

    def audit(self):
        return dict(approximate_complete_elements=list(self.model.complete),
                    missing_links=[x for x in self.model.ledger if not x["approximate_link_available"]],
                    physical_extended_links_qualified=0,
                    atomic_numbers=list(self.model.layout.atomic_numbers),
                    status_names=self.status_names,endpoint_K=self.endpoint[0],
                    high_temperature_manifest_sha256=data.MANIFEST_SHA256,
                    rate_policy="D5e.6e/f analytical to 1e10 K, whole-element frozen endpoint for incomplete chains or above limit",
                    relativistic_total_rates_promoted=False)


def supported_interpolation(t, nodes, values):
    """Log interpolation only between adjacent positive source samples.
    
    These are source-domain classical finite-cascade estimates, not a new
    relativistic qualification; no interpolation across a failed sample.
    """
    t,nodes,values=map(lambda v:np.asarray(v,float),(t,nodes,values))
    if nodes.ndim!=1 or values.shape!=nodes.shape or len(nodes)<2 or not np.all(np.diff(nodes)>0):
        raise ValueError("source sample grid")
    result=np.full(t.shape,np.nan)
    j=np.minimum(np.searchsorted(nodes,t),len(nodes)-1)
    ok=(t==nodes[j])&np.isfinite(values[j])&(values[j]>0)
    result[ok]=values[j[ok]]
    i=np.clip(j-1,0,len(nodes)-2)
    use=(t>nodes[i])&(t<nodes[i+1])&np.isfinite(values[i])&np.isfinite(values[i+1])&(values[i]>0)&(values[i+1]>0)
    w=np.log(t[use]/nodes[i[use]])/np.log(nodes[i[use]+1]/nodes[i[use]])
    result[use]=np.exp((1-w)*np.log(values[i[use]])+w*np.log(values[i[use]+1]))
    return result


def source_extension_nodes(chianti, build, sample):
    """Reuse D5e source-domain diagnostic intervals and bound cascade kernel."""
    from chianti_tools.rt.bhw_xray_high_temperature import diagnostic_bounds
    from chianti_tools.rt.bhw_xray_lines import SOURCE_BOUNDS
    out={}
    for label in SOURCE_BOUNDS:
        bounds=diagnostic_bounds(label)
        if bounds is None:continue
        print("Extended coverage: source-domain finite cascade",label,flush=True)
        t=np.geomspace(*bounds,33)
        out[label]=sample(build(chianti,label),t)
    return out
