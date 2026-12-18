"""D.2 fixed-ion, electron-impact + spontaneous cascade line coefficients.

No ionic equilibrium, radiation pumping, recombination, satellites, or
ionization-age calculation.  Output is erg cm^3 s^-1 per n_e*n_Zq (4pi).
An unqualified or out-of-domain coefficient is NaN, never a physical zero.
"""
from dataclasses import dataclass
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import solve
from .bhw_prepare import require
from .chianti_cooling import _validate_scups

K = 1.380649e-16
HC_A = 6.62607015e-27 * 2.99792458e18
RYD_ERG = 13.605693122994 * 1.602176634e-12
CM_ERG = HC_A / 1e8
COLL = 8.629132e-6
# Conservative policy, NOT a measured relativistic error bound.
T_CLASSICAL_MAX = .05 * 8.1871057769e-7 / K
NE_MAX = 100.
DENSITY_TOL = 1e-4
# Explicit source comments captured in the D1 accepted inventory.
SOURCE_BOUNDS = {
    "SiXIII": (3.38e4, 3.38e8), "SiXIV": (1e4, 10**6.4),
    "SXV": (4.50e4, 4.50e8), "SXVI": None,
    "FeXXV": (1.25e5, 1.25e9), "FeXXVI": (1e6, 10**8.5),
}
HE_COMPONENTS = (("w", "1s.2p", "1P", 1.),
                 ("x", "1s.2p", "3P", 2.),
                 ("y", "1s.2p", "3P", 1.),
                 ("z", "1s.2s", "3S", 1.))
H_COMPONENTS = (("Lyalpha1", "2p", "2P", 1.5),
                ("Lyalpha2", "2p", "2P", .5))


def temperature_bounds(label):
    bounds = SOURCE_BOUNDS[label]
    if bounds is None:
        return None
    # Stay strictly inside reported ranges (some comments use strict <).
    return float(np.nextafter(bounds[0], np.inf)), float(np.nextafter(min(bounds[1], T_CLASSICAL_MAX), 0.))


@dataclass(frozen=True)
class Component:
    label: str
    lower: int
    upper: int
    wavelength_A: float
    A_s_1: float


def identify(label, levels, radiative):
    """Match configurations, terms and J, never nearest wavelength alone."""
    helium = label in ("SiXIII", "SXV", "FeXXV")
    ground = ("1s2", "1S", 0.) if helium else ("1s", "2S", .5)
    def find(key):
        matches = [x.level for x in levels if (x.configuration, x.term, x.j) == key]
        require(len(matches) == 1, f"{label}: ambiguous or missing level {key}")
        return matches[0]
    lo = find(ground)
    require(lo == 1, "unexpected ground ID")
    result = []
    for name, *key in HE_COMPONENTS if helium else H_COMPONENTS:
        up = find(tuple(key))
        rr = [r for r in radiative if r.lower == lo and r.upper == up
              and r.wavelength > 0 and r.a_value > 0]
        require(len(rr) == 1, f"{label}: ambiguous/missing principal line {name}")
        r = rr[0]
        result.append(Component(label+"_"+name, lo, up, r.wavelength, r.a_value))
    return tuple(result)


def effective_strength(row, t):
    """BT inverse scaling; strict knot support, no endpoint clamping."""
    _validate_scups(row)
    t = np.asarray(t, float)
    require(np.all(np.isfinite(t) & (t > 0)), "invalid temperature")
    u = K*t/(RYD_ERG*row.delta_e_ryd)
    c, k = row.c_param, row.spline_type
    s = 1-np.log(c)/np.log(u+c) if k in (1,4) else u/(u+c)
    require(np.all((s >= row.scaled_x[0]) & (s <= row.scaled_x[-1])), "outside SCUPS knots")
    y = CubicSpline(row.scaled_x, row.scaled_y, extrapolate=False)(s)
    if k == 6:
        y = 10**y
    else:
        require(np.all(y >= 0), "negative interpolated collision strength")
        if k == 1: y *= np.log(u+np.e)
        if k == 3: y /= (u+1)
        if k == 4: y *= np.log(u+c)
        if k == 5: y /= u
    require(np.isfinite(y).all() and (y >= 0).all(), "invalid collision strength")
    return y


class BoundCascade:
    """Full supplied bound network, with explicit excluded autoionizing states.

    All bound-bound A channels (including zero-wavelength two-photon sinks)
    are counted in the branching denominator. Only selected positive-wave
    lines are returned. Missing collisional records are not invented.
    """
    def __init__(self, levels, radiative, collisions, components, ip_cm, auto=()):
        lv = {r.level:r for r in levels}
        require(len(lv)==len(levels) and 1 in lv and np.isfinite(ip_cm) and ip_cm>0,
                "invalid level IDs or threshold")
        require(all(np.isfinite(r.g) and r.g>0 for r in levels), "invalid weights")
        e = {i: (r.energy_obs if np.isfinite(r.energy_obs) and
                 (r.energy_obs>0 or i==1 and r.energy_obs==0)
                 else r.energy_theory) for i,r in lv.items()}
        require(all(np.isfinite(v) and v>=e[1] for v in e.values()), "invalid energy")
        explicit_auto = set(auto)
        require(1 not in explicit_auto and explicit_auto.issubset(lv), "invalid AUTO IDs")
        # Ground-relative threshold, plus explicit AUTO list.
        keep = {i for i in lv if i not in explicit_auto and e[i]-e[1]<ip_cm}
        require(all(c.upper in keep and c.lower==1 for c in components), "target not bound")
        self.ids = np.array(sorted(keep))
        self.index = {i:j for j,i in enumerate(self.ids)}
        self.energy = np.array([e[i]-e[1] for i in self.ids])*CM_ERG
        self.g = np.array([lv[i].g for i in self.ids])
        n = len(keep)
        self.A = np.zeros((n,n))  # source, destination
        excluded_rad = 0
        for r in radiative:
            require(r.upper in lv and (r.lower in lv or r.lower<=0)
                    and r.upper!=r.lower and np.isfinite([r.a_value,r.wavelength]).all()
                    and r.a_value>=0, "invalid radiative row")
            if r.upper not in keep:
                excluded_rad += 1
                continue
            require(r.a_value==0 or r.lower in keep, "bound level has excluded decay sink")
            if r.lower in keep:
                self.A[self.index[r.upper],self.index[r.lower]] += r.a_value
        require(not np.any(self.A[0]), "ground radiative outflow")
        self.out = self.A.sum(1)
        self.rows = []
        self.pairs = []
        seen = set()
        excluded_col = 0
        for r in collisions:
            _validate_scups(r)
            require(r.lower in lv and r.upper in lv and r.lower!=r.upper, "invalid collision pair")
            key = tuple(sorted((r.lower,r.upper)))
            require(key not in seen, "duplicate collision pair")
            seen.add(key)
            if not set(key).issubset(keep):
                excluded_col += 1
                continue
            a,b = self.index[r.lower],self.index[r.upper]
            if self.energy[b]<self.energy[a]:
                a,b=b,a
            self.rows.append(r)
            self.pairs.append((a,b))
        require(bool(self.rows), "no bound collision rows")
        # Reachability from ground along measured collision and radiative edges.
        reachable={0}
        while True:
            more=reachable | {int(j) for i in reachable for j in np.flatnonzero(self.A[i])}
            for a,b in self.pairs:
                if a in reachable or b in reachable: more.update((a,b))
            if more==reachable: break
            reachable=more
        self.active = np.array(sorted(reachable-{0}),int)
        require(all(self.index[c.upper] in reachable and
                    tuple(sorted((c.lower,c.upper))) in seen for c in components), "unfed target")
        # Topological radiative order, verified no reachable metastable trap.
        # Starting at the ground, emit into previously processed destinations.
        done={0}
        order=[]
        while True:
            batch=[i for i in self.active if i not in done and self.out[i]>0
                   and set(np.flatnonzero(self.A[i])).issubset(done)]
            if not batch:break
            done.update(batch)
            order.extend(batch)
        require(done==reachable, "radiative cycle or non-decaying fed level")
        self.order = tuple(reversed(order))
        self.components=tuple(components)
        self.targets=np.array([self.index[c.upper] for c in components])
        self.photon=np.array([c.A_s_1*HC_A/c.wavelength_A for c in components])
        require(np.isfinite(self.photon).all() and (self.photon>0).all(),"invalid line energy")
        self.audit=dict(bound_levels=n,reachable_levels=len(reachable),
             excluded_level_ids=sorted(set(lv)-keep),auto_upper_ids=sorted(explicit_auto),
             excluded_radiative_rows=excluded_rad,excluded_collision_rows=excluded_col,
             bound_collision_rows=len(self.rows),two_photon_rows=sum(r.wavelength==0 and r.upper in keep and r.lower in keep for r in radiative),
             inverted_observed_energy_A_rows=sum(r.a_value>0 and r.lower in keep and r.upper in keep and e[r.upper]<e[r.lower] for r in radiative),
             missing_collision_records_not_filled=True)

    def collision_matrix(self,t):
        require(np.isscalar(t) and np.isfinite(t) and t>0,"invalid temperature")
        C=np.zeros_like(self.A)
        for r,(a,b) in zip(self.rows,self.pairs):
            v=COLL*float(effective_strength(r,t))/np.sqrt(t)
            C[a,b]=v/self.g[a]*np.exp(-(self.energy[b]-self.energy[a])/(K*t))
            C[b,a]=v/self.g[b]
        return C

    def cascade(self,C,allowed=None):
        """Explicit photon cascades in the n_e -> 0 limit (ground fed)."""
        allowed=set(self.active) if allowed is None else set(allowed)
        feed=C[0].copy()
        feed[[i for i in range(len(feed)) if i not in allowed]]=0
        x=np.zeros_like(feed)
        for u in self.order:
            if u not in allowed: continue
            x[u]=feed[u]/self.out[u]
            # Do not renormalize lost branches in the truncation diagnostic.
            feed += x[u]*self.A[u]
        return x[self.targets]*self.photon

    def stationary(self,C,ne):
        """Independent finite-density linear solve, ground-referenced scaling.

        Solve excited populations per ne before normalization. A column
        scaling avoids loss of precision for tiny excited populations.
        """
        require(np.isfinite(ne) and ne>=0,"invalid density")
        R=self.A+ne*C
        j=self.active
        M=np.diag(R.sum(1)[j])-R[np.ix_(j,j)].T
        scale=np.diag(M).copy()
        require(np.all(scale>0),"bad departure rate")
        x=solve(M/scale[None,:],C[0,j])/scale
        require(np.isfinite(x).all() and (x>=0).all(),"negative stationary solution")
        full=np.zeros(len(R));full[j]=x
        ground=1/(1+ne*x.sum())
        # Per ne event balance, also valid at zero density.
        gain=R.T@full+C[0]
        loss=R.sum(1)*full
        denom=np.maximum(gain[j]+loss[j],1e-300)
        res=float(np.max(abs(gain[j]-loss[j])/denom))
        require(res<=1e-9,"stationarity failed")
        return full[self.targets]*ground*self.photon,res

    def evaluate(self,label,temperature_K,electron_density_cm3):
        """Exact finite-network low-density coefficients, with local density check.

        Separate unsupported masks; the source range and finite-network scope
        do not establish external physical accuracy or high-n completeness.
        """
        t,ne=np.broadcast_arrays(np.asarray(temperature_K,float),np.asarray(electron_density_cm3,float))
        require(np.all(np.isfinite(t)&(t>0)&np.isfinite(ne)&(ne>=0)),"invalid supplied state")
        output=np.full(t.shape+(len(self.targets),),np.nan)
        bounds=temperature_bounds(label)
        if bounds is None:return output
        for i in np.ndindex(t.shape):
            if not bounds[0]<=t[i]<=bounds[1] or ne[i]>NE_MAX:continue
            try:
                C=self.collision_matrix(float(t[i]))
            except ValueError:
                continue
            a=self.cascade(C);b,_=self.stationary(C,float(ne[i]))
            ok=(a>0)&(np.abs(a-b)<=DENSITY_TOL*np.maximum(a,b))
            output[i]=np.where(ok,a,np.nan)
        return output
