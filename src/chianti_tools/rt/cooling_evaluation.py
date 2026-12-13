"""M12.5k.4 bounded NumPy contraction of warm six-process cooling.

Uses the unchanged k.2 interpolator and supplied charge populations, not
an equilibrium solve. Missing contributions remain explicitly masked.
"""
from dataclasses import dataclass
import operator
import numpy as np
from .state import PlasmaState
from .cooling_table import ModernCoolingNodes
from .cooling_interpolation import interpolate_modern_cooling_nodes, METHODS


@dataclass(frozen=True)
class ModernCoolingEvaluation:
    """Read-only cell-ordered powers in erg cm^-3 s^-1 and electron density.

    Process columns are CEL, DI, EA, RR, DR, ff. Static masks are ionic;
    optional dynamic masks are cell by ion (None if explicitly omitted).
    Omitting mask output does not disable policy-aware interpolation.
    ``backend`` identifies the numerical evaluator; ``chunk_size`` is the
    requested NumPy chunk size, unused by the fused native kernel.
    These are partial electron thermal losses, not emitted luminosity.
    """
    total_cooling: np.ndarray
    process_cooling: np.ndarray
    electron_density_cm3: np.ndarray
    missing_cel: np.ndarray
    partial_cel: np.ndarray
    missing_moment: np.ndarray
    total_override: np.ndarray
    mao_used: object
    gaunt_outside: object
    source_sha256: object
    method: str
    layout: object
    processes: tuple
    chunk_size: int
    backend: str = "numpy"


def evaluate_modern_cooling_table(nodes, plasma, *, method='log_log',
                                  chunk_size=1024, return_dynamic_masks=True,
                                  backend="numpy", threads=1, library=None):
    """Evaluate supplied PlasmaState with bounded coefficient intermediates.

    Compute charge-neutral ne from exactly the supplied ten elements. No
    external EOS electron density, implicit extra elements or renormalization.
    Each chunk uses the qualified interpolator, then contracts ionic abundance
    weights with all six processes. Output powers and ne retain input order.
    Dynamic masks can be omitted to reduce output memory; static masks and
    provenance are always retained. Inputs and outputs themselves scale with
    cell count; only temporary coefficient buffers are bounded by chunk_size.
    No extrapolation, heating, finite-density or cold cooling is performed.
    Loading/validating the cache is a separate one-time caller responsibility.
    ``backend='numpy'`` remains the default. ``backend='native'`` requires
    the additive cooling ABI in libctrt and accepts threads (1..1024;
    serial builds require 1) and an optional explicit library path. It
    fuses interpolation and contraction, ignoring chunk_size, with no
    cell-by-ion-by-process coefficient buffer or silent NumPy fallback.
    Both backends return the same units, ordering and masks.
    """
    if not isinstance(nodes, ModernCoolingNodes) or not isinstance(plasma, PlasmaState):
        raise TypeError('require ModernCoolingNodes and PlasmaState')
    if plasma.layout != nodes.layout:
        raise ValueError('plasma and cooling layouts differ')
    if isinstance(chunk_size, (bool, np.bool_)):
        raise ValueError('chunk_size must be a positive integer')
    try:
        chunk_size = operator.index(chunk_size)
    except TypeError as exc:
        raise ValueError('chunk_size must be a positive integer') from exc
    if chunk_size <= 0 or method not in METHODS:
        raise ValueError('invalid chunk_size or interpolation method')
    if not isinstance(return_dynamic_masks, (bool, np.bool_)):
        raise ValueError('return_dynamic_masks must be boolean')
    t, nh, f, abundance = (plasma.temperature_K, plasma.hydrogen_density_cm3,
                           plasma.fractions, plasma.abundance_per_H)
    n = t.size; layout = nodes.layout; ni = layout.nstages
    if (t.shape != (n,) or not n or nh.shape != (n,) or f.shape != (n,ni)
            or abundance.shape != (len(layout.atomic_numbers),)):
        raise ValueError('invalid plasma dimensions')
    if (not np.isfinite(t).all() or np.any(t < nodes.temperature_K[0])
            or np.any(t > nodes.temperature_K[-1]) or not np.isfinite(abundance).all()
            or np.any(abundance < 0) or abundance[0] != 1):
        raise ValueError('invalid temperature or abundance')
    if backend == "native":
        from .cooling_native import _evaluate_native
        return _evaluate_native(nodes,plasma,method,chunk_size,return_dynamic_masks,threads,library)
    if backend != "numpy" or threads != 1 or library is not None:
        raise ValueError("invalid backend or native-only options")
    a = np.repeat(abundance, np.diff(layout.offsets))
    q = np.concatenate([np.arange(z+1) for z in layout.atomic_numbers])
    ne = np.empty(n); p = np.empty((n,6)); total = np.empty(n)
    mao = np.empty((n,ni),bool) if return_dynamic_masks else None
    gaunt = np.empty((n,ni),bool) if return_dynamic_masks else None
    with np.errstate(over='raise', invalid='raise'):
        for start in range(0,n,chunk_size):
            sl = slice(start,min(start+chunk_size,n)); fs = f[sl]; h = nh[sl]
            if (not np.isfinite(fs).all() or np.any(fs<0) or np.any(fs>1)
                    or not np.isfinite(h).all() or np.any(h<0)):
                raise ValueError('invalid plasma density or fractions')
            for lo,hi in zip(layout.offsets[:-1],layout.offsets[1:]):
                if np.any(np.abs(fs[:,lo:hi].sum(axis=1)-1)>1e-10):
                    raise ValueError('fractions must sum to one per element')
            weights = fs*a
            ne[sl] = h*np.einsum('ij,j->i',weights,q,optimize=False)
            interp = interpolate_modern_cooling_nodes(nodes,t[sl],method=method)
            # Contract coefficients before multiplying by the density factor.
            # Sequential multiplication avoids forming an unnecessary ne*nH
            # intermediate that might overflow before a small coefficient.
            p[sl] = (np.einsum('ij,ijk->ik',weights,interp.coefficients,optimize=False)*h[:,None])*ne[sl,None]
            total[sl] = p[sl].sum(axis=1)
            if mao is not None:
                mao[sl] = interp.mao_used; gaunt[sl] = interp.gaunt_outside
            del interp, weights
    if not all(np.isfinite(x).all() and not np.any(x<0) for x in (ne,p,total)):
        raise ValueError('nonfinite or negative cooling result')
    for x in (ne,p,total,mao,gaunt):
        if x is not None: x.setflags(write=False)
    return ModernCoolingEvaluation(total,p,ne,nodes.missing_cel,nodes.partial_cel,
        nodes.missing_moment,nodes.total_override,mao,gaunt,nodes.source_sha256,
        method,layout,nodes.processes,chunk_size)
