"""M12.8d: matched direct one-zone thermal diagnostics, not complete cooling."""
from dataclasses import dataclass
import math
import numpy as np

@dataclass(frozen=True)
class ThermalPoint:
    temperature_K: float
    heating: float
    cooling: float
    def __post_init__(self):
        if not all(math.isfinite(x) for x in (self.temperature_K,self.heating,self.cooling)) or self.temperature_K<=0 or min(self.heating,self.cooling)<0 or self.heating+self.cooling<=0:
            raise ValueError("invalid or degenerate thermal point")
    @property
    def net(self):return self.heating-self.cooling
    @property
    def residual(self):return abs(self.net)/(self.heating+self.cooling)

def scan_roots(evaluate, temperatures, *, tolerance=1e-6, maxiter=64):
    """Find detected sign changes only; no claim of tangent-root completeness.
    Evaluate each trial afresh via caller, propagate failures, retain no-root
    status and classify isochoric sign crossings (instantaneous PIE).
    """
    grid=np.asarray(temperatures,float)
    if grid.ndim!=1 or len(grid)<3 or not np.isfinite(grid).all() or np.any(grid<=0) or np.any(np.diff(grid)<=0) or not 0<tolerance<=1e-6 or maxiter<1:
        raise ValueError("invalid root scan controls")
    cache={}
    def get(t):
        t=float(t)
        if t not in cache:
            h,c=evaluate(t);cache[t]=ThermalPoint(t,float(h),float(c))
        return cache[t]
    def root(p,a,b,kind):
        return dict(temperature_K=p.temperature_K,bracket_K=[a,b],crossing=kind,residual=p.residual)
    rows=[get(t) for t in grid];roots=[]
    if all(p.net==0 for p in rows):raise ValueError("indeterminate zero plateau")
    for i,p in enumerate(rows):
        if p.net==0:
            kind="unclassified_sampled_zero"
            if 0<i<len(rows)-1:
                l,r=rows[i-1],rows[i+1]
                if l.net*r.net<0:kind="stable" if l.net>0 else "unstable"
            roots.append(root(p,p.temperature_K,p.temperature_K,kind))
    for a,b in zip(rows[:-1],rows[1:]):
        if a.net==0 or b.net==0 or (a.net>0)==(b.net>0):continue
        low,high=a,b;kind="stable" if a.net>0 else "unstable"
        for _ in range(maxiter):
            m=get(math.sqrt(low.temperature_K*high.temperature_K))
            if m.residual<=tolerance:
                roots.append(root(m,a.temperature_K,b.temperature_K,kind));break
            if not low.temperature_K<m.temperature_K<high.temperature_K:raise ValueError("root resolution exhausted")
            if (m.net>0)==(low.net>0):low=m
            else:high=m
        else:raise ValueError("thermal root iteration budget exhausted")
    return dict(status="detected_roots" if roots else "no_detected_root",
        roots=sorted(roots,key=lambda x:x["temperature_K"]),
        trials=[dict(temperature_K=p.temperature_K,heating=p.heating,cooling=p.cooling,net=p.net,residual=p.residual) for p in sorted(cache.values(),key=lambda x:x.temperature_K)])

def root_agreement(coarse,fine,*,rtol=.01):
    """Convergence of detected roots only; empty scans are not validation."""
    a,b=coarse["roots"],fine["roots"]
    return bool(a) and len(a)==len(b) and all(x["crossing"]==y["crossing"] and x["crossing"] in ("stable","unstable") and abs(x["temperature_K"]/y["temperature_K"]-1)<=rtol for x,y in zip(a,b))

def thermal_powers(primary,auger,compton_heat,cooling,compton_cool):
    """Add only disjoint accepted thermal channels, never binding or excitation."""
    p=np.asarray([primary,auger,compton_heat,compton_cool],float);c=np.asarray(cooling,float)
    if c.shape!=(6,) or np.any(~np.isfinite(p)) or np.any(~np.isfinite(c)) or np.any(p<0) or np.any(c<0):
        raise ValueError("invalid thermal channels")
    return float(p[:3].sum()),float(c.sum()+p[3])
