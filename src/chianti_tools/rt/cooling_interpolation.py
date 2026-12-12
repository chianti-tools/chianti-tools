"""M12.5k.2: policy-aware warm ionic cooling interpolation.

No change to the accepted direct atomic kernels. No extrapolation, abundance
contraction, persistent runtime cache or native evaluator is supplied here.
Mao et al. (2017, A&A 599 A10) validity and Sutherland (1998, MNRAS 300 321)
coverage follow the exact predicates in continuum_losses.py.
"""
from dataclasses import dataclass
import numpy as np
from .cooling_table import ModernCoolingNodes, WARM_LAYOUT
from .continuum_losses import RY_EV
from .thermal_losses import _K, _EV

METHODS = ('linear', 'log_linear', 'log_log')
_STATIC = ('missing_cel', 'partial_cel', 'missing_moment', 'total_override')
_DYNAMIC = ('mao_used', 'gaunt_outside')
_GUARD_REL = 1e-10
_MAX_GUARD_GAP = 3e-10
_Z = np.repeat(WARM_LAYOUT.atomic_numbers, np.diff(WARM_LAYOUT.offsets))
_Q = np.concatenate([np.arange(z+1) for z in WARM_LAYOUT.atomic_numbers])


def _transition_boundary(kind, ion, lo, hi):
    """Locate a known physical policy boundary, not an interpolated mask."""
    z, q = _Z[ion], _Q[ion]
    if not q:
        raise ValueError('unexpected neutral policy transition')
    if kind == 'mao_used':
        candidates = (10.*z*z, 1e7*z*z)
    else:
        candidates = tuple(RY_EV*_EV*q*q/(_K*10.**x) for x in (4., -4.))
    hits = [b for b in candidates if lo*(1-2e-14) <= b <= hi*(1+2e-14)]
    if len(hits) != 1:
        raise ValueError(f'unrecognized {kind} transition for Z={z}, q={q}')
    return hits[0]


def _policy_at(kind, ion, t):
    z, q = _Z[ion], _Q[ion]
    if kind == 'mao_used':
        # A changed mask implies the Mao record exists and is eligible.
        return (t >= 10*z*z) & (t <= 1e7*z*z)
    x = np.log10(RY_EV*_EV*q**2/(_K*t))
    return (x < -4) | (x > 4)


def merge_modern_cooling_nodes(*tables):
    """Merge disjoint directly evaluated grids without recomputing any node.

    Every table must have identical source hashes and static atomic masks.
    Exact duplicates are rejected rather than silently overwriting evidence.
    The result is sorted by temperature and preserves the original values.
    """
    if not tables or any(not isinstance(x,ModernCoolingNodes) for x in tables):
        raise TypeError('require one or more ModernCoolingNodes tables')
    first = tables[0]
    for x in tables[1:]:
        if x.source_sha256 != first.source_sha256 or any(not np.array_equal(getattr(x,k),getattr(first,k)) for k in _STATIC):
            raise ValueError('inconsistent direct table provenance or static masks')
    t = np.concatenate([x.temperature_K for x in tables]); order = np.argsort(t)
    if np.any(np.diff(t[order])<=0):
        raise ValueError('duplicate direct temperature in merged grid')
    return ModernCoolingNodes(t[order],np.concatenate([x.coefficients for x in tables])[order],
        *(getattr(first,k) for k in _STATIC),
        *(np.concatenate([getattr(x,k) for x in tables])[order] for k in _DYNAMIC),first.source_sha256)


def modern_cooling_guard_temperatures(nodes):
    """Return sorted, missing direct guard temperatures for policy changes.

    Include the analytic boundary and relative +/-1e-10 bracketing points.
    Guard temperatures must be evaluated by the direct node provider; this
    function never generates coefficients. Existing exact nodes are reused.
    """
    if not isinstance(nodes,ModernCoolingNodes):
        raise TypeError('expected ModernCoolingNodes')
    t = nodes.temperature_K
    guards = set()
    for kind in _DYNAMIC:
        mask = getattr(nodes, kind)
        for row, ion in np.argwhere(mask[1:] != mask[:-1]):
            b = _transition_boundary(kind, ion, t[row], t[row+1])
            if (_policy_at(kind,ion,t[row])!=mask[row,ion] or
                _policy_at(kind,ion,t[row+1])!=mask[row+1,ion]):
                raise ValueError(f'inconsistent {kind} transition masks')
            guards.update(v for v in (b*(1-_GUARD_REL), b, b*(1+_GUARD_REL))
                          if t[0] <= v <= t[-1])
    return np.setdiff1d(np.array(sorted(guards), dtype=float), t)


@dataclass(frozen=True)
class ModernCoolingInterpolation:
    """Query-order, read-only coefficients and coverage masks.

    Coefficients have shape (nquery,112,6), in erg cm^3 s^-1 per electron
    and ion. Duplicate and unordered temperatures are retained. A mask is
    policy metadata, not a numeric interpolation weight.
    """
    temperature_K: np.ndarray
    coefficients: np.ndarray
    missing_cel: np.ndarray
    partial_cel: np.ndarray
    missing_moment: np.ndarray
    total_override: np.ndarray
    mao_used: np.ndarray
    gaunt_outside: np.ndarray
    source_sha256: object
    method: str

    @property
    def layout(self):
        return WARM_LAYOUT

    @property
    def processes(self):
        return ('cel', 'di', 'ea', 'rr', 'dr', 'ff')


def _read_only(a):
    a = np.array(a, copy=True)
    a.setflags(write=False)
    return a


def interpolate_modern_cooling_nodes(nodes, temperature_K, *, method='log_log'):
    """Interpolate warm coefficients at a scalar or nonempty 1-D query.

    ``linear`` uses T and coefficient, ``log_linear`` uses log(T) and
    coefficient, ``log_log`` uses log(T) and log(coefficient) for two
    positive endpoints; otherwise it uses log-linear interpolation.
    Exact node values and masks are copied bit-for-bit. Structural zeros
    remain zero; no artificial positive floor is used.

    Changed Mao or Gaunt masks require directly evaluated guards. In a
    guarded transition interval (relative width <=3e-10), only the affected
    process uses the endpoint on the correct physical branch. This tiny
    one-sided constant approximation avoids blending discontinuous RR
    prescriptions and is explicitly tested by boundary probes. Without
    guards the affected off-grid query raises ValueError. All other
    processes continue to interpolate normally. No extrapolation outside
    the supplied temperature domain is allowed.
    """
    if not isinstance(nodes, ModernCoolingNodes):
        raise TypeError('expected ModernCoolingNodes')
    if method not in METHODS:
        raise ValueError('unknown interpolation method')
    t = np.atleast_1d(np.asarray(temperature_K, dtype=float))
    grid = nodes.temperature_K
    if t.ndim != 1 or not t.size or not np.isfinite(t).all():
        raise ValueError('require finite nonempty scalar or 1-D temperature query')
    if np.any((t < grid[0]) | (t > grid[-1])):
        raise ValueError('temperature extrapolation prohibited')
    upper = np.searchsorted(grid, t, side='left')
    exact = grid[upper] == t
    hi = np.maximum(upper, 1)
    lo = hi-1
    a, b = nodes.coefficients[lo], nodes.coefficients[hi]
    if method == 'linear':
        w = (t-grid[lo])/(grid[hi]-grid[lo])
    else:
        # log1p avoids cancellation for close guard nodes.
        w = np.log1p((t-grid[lo])/grid[lo])/np.log1p((grid[hi]-grid[lo])/grid[lo])
    w = np.clip(w, 0., 1.)[:,None,None]
    c = (1-w)*a + w*b
    if method == 'log_log':
        pos = (a > 0) & (b > 0)
        # Avoid evaluating log(0), even in a discarded branch.
        loga = np.zeros_like(a); logb = np.zeros_like(b)
        np.log(a, out=loga, where=pos); np.log(b, out=logb, where=pos)
        np.exp((1-w)*loga+w*logb, out=c, where=pos)
    masks = {}
    for kind, process in zip(_DYNAMIC, (3,5)):
        original = getattr(nodes, kind)
        m = original[lo].copy()
        changed = (original[lo] != original[hi]) & ~exact[:,None]
        for i, j in np.argwhere(changed):
            left, right = grid[lo[i]], grid[hi[i]]
            _transition_boundary(kind, j, left, right)
            if (_policy_at(kind,j,left)!=original[lo[i],j] or
                _policy_at(kind,j,right)!=original[hi[i],j]):
                raise ValueError(f'inconsistent {kind} transition masks')
            if (right-left)/left > _MAX_GUARD_GAP:
                raise ValueError(f'unguarded {kind} transition: prepare direct guard nodes')
            selected = _policy_at(kind,j,t[i])
            m[i,j] = selected
            c[i,j,process] = a[i,j,process] if selected == original[lo[i],j] else b[i,j,process]
        m[exact] = original[upper[exact]]
        masks[kind] = _read_only(m)
    c[exact] = nodes.coefficients[upper[exact]]
    if not np.isfinite(c).all() or np.any(c < 0):
        raise ValueError('invalid interpolated coefficients')
    return ModernCoolingInterpolation(_read_only(t), _read_only(c),
        *(getattr(nodes,k) for k in _STATIC), *(masks[k] for k in _DYNAMIC),
        nodes.source_sha256, method)
