"""M12.13.1: opt-in shared ion-level populations and direct Voigt extinction.

No inferred ground population, maser, resonant re-emission or PIE feedback.
Supplied level fractions are relative to the entire ion, never the selected
subset. Stationary networks are explicitly scoped electron/radiative models.
"""
from dataclasses import dataclass
from pathlib import Path
from collections import Counter
import hashlib
import json
import numpy as np
from .state import _integer
from .amr_geometry import _readonly
from .amr_spectral import FixedIonicState, AbsorptionTransition, HC_EV_A
from .amr_scattering import VoigtLine
from .moving_absorption import population_line
from .amr_rays import RayPath
from .cooling_stationary import stationary_level_populations
from .energy import EnergyGrid

TOL = 2e-12


def _positive_ids(seq):
    ids = tuple(map(_integer, seq))
    if not ids or min(ids) < 1 or len(set(ids)) != len(ids):
        raise ValueError("unique positive level IDs required")
    return ids


@dataclass(frozen=True, eq=False)
class AbsorberLevels:
    """Shared level fractions for one identified ion and exact leaf order.

    A false mask is unavailable, not zero. An incomplete table can give
    known fractions for a subset of levels without renormalizing them.
    'normalized' asserts completeness within the explicitly declared model.
    """
    state: FixedIonicState
    Z: int
    q: int
    level_ids: tuple
    weights: np.ndarray
    fractions: np.ndarray
    supported: np.ndarray
    leaf_ids: np.ndarray
    provenance: str
    normalized: bool = False

    def __post_init__(self):
        z, q = map(_integer, (self.Z, self.q))
        if not isinstance(self.state, FixedIonicState) or not 1 <= z <= 118 or not 0 <= q < z:
            raise ValueError("identified bound ion and fixed state required")
        s = self.state
        s.plasma.layout.stage_index(z, q)
        ids = _positive_ids(self.level_ids)
        g = np.asarray(self.weights, float)
        f = np.asarray(self.fractions, float)
        ok = np.asarray(self.supported)
        shape = (s.mesh.nleaf, len(ids))
        rows = np.asarray(self.leaf_ids)
        if rows.dtype.kind not in "iu" or not np.array_equal(rows, s.mesh.ids):
            raise ValueError("population leaf IDs/order")
        if g.shape != (len(ids),) or not np.isfinite(g).all() or np.any(g <= 0):
            raise ValueError("positive statistical weights required")
        if f.shape != shape or ok.shape != shape or ok.dtype.kind != "b" or not isinstance(self.normalized, (bool, np.bool_)) or not isinstance(self.provenance, str) or not self.provenance.strip():
            raise ValueError("level population table shape/support/provenance")
        if not np.isfinite(f[ok]).all() or np.any((f[ok] < 0) | (f[ok] > 1)):
            raise ValueError("invalid supported fraction")
        if np.any(ok & ~s.supported[:, None]):
            raise ValueError("population supported outside ionic state")
        total = np.where(ok, f, 0).sum(axis=1)
        if np.any(total > 1 + TOL):
            raise ValueError("shared level fractions exceed ion population")
        if self.normalized and (np.any(ok.any(1) & ~ok.all(1)) or np.any(abs(total[ok.all(1)] - 1) > TOL)):
            raise ValueError("normalized network requires complete unit-sum rows")
        for k, v in (("Z", z), ("q", q), ("level_ids", ids), ("weights", _readonly(g)),
                     ("fractions", _readonly(np.where(ok, f, np.nan))), ("supported", _readonly(ok)),
                     ("leaf_ids", _readonly(rows))):
            object.__setattr__(self, k, v)

    @property
    def known_fraction(self):
        return np.where(self.supported, self.fractions, 0).sum(axis=1)


@dataclass(frozen=True)
class AbsorberTransition:
    """Exact directed level pair, vacuum wavelength and total damping."""
    transition: AbsorptionTransition
    damping_s: float
    provenance: str

    def __post_init__(self):
        t = self.transition
        if not isinstance(t, AbsorptionTransition):
            raise TypeError("AbsorptionTransition required")
        z, q, lo, up = map(_integer, (t.Z, t.q, t.lower, t.upper))
        if not 1 <= z <= 118 or not 0 <= q < z or not 1 <= lo < up:
            raise ValueError("invalid bound transition identity")
        if not np.isfinite(self.damping_s) or self.damping_s < 0 or not isinstance(self.provenance, str) or not self.provenance.strip():
            raise ValueError("nonnegative damping and provenance required")

    @property
    def key(self):
        t = self.transition
        return (t.Z, t.q, t.lower, t.upper)


def solve_absorber_network(state, Z, q, level_ids, weights, source_level, target_level,
                           rates_s, *, leaf_ids, supported, provenance):
    """Stationary supplied rate network, row-aligned rates in s^-1.

    Rates must cover the declared network, with explicit ground-reachable
    initial state. Reject competing closed classes (including disconnected
    ones) rather than choose arbitrary historical populations. No LTE assumed.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    if not isinstance(state, FixedIonicState):
        raise TypeError("FixedIonicState required")
    rows = np.asarray(leaf_ids)
    if rows.dtype.kind not in "iu" or not np.array_equal(rows, state.mesh.ids):
        raise ValueError("rate-network leaf IDs/order")
    ids = _positive_ids(level_ids)
    if ids[0] != 1:
        raise ValueError("first network level must be ground ID 1")
    lookup = {v: i for i, v in enumerate(ids)}
    try:
        src = np.array([lookup[_integer(v)] for v in source_level], dtype=int)
        dst = np.array([lookup[_integer(v)] for v in target_level], dtype=int)
    except KeyError as exc:
        raise ValueError("unknown rate-network level") from exc
    if src.shape != dst.shape or np.any(src == dst):
        raise ValueError("invalid rate edges")
    r = np.asarray(rates_s, float)
    mask = np.asarray(supported)
    n = state.mesh.nleaf
    if mask.shape != (n,) or mask.dtype.kind != "b" or r.shape != (n, len(src)) or n*max(len(src), len(ids)) > 4_000_000:
        raise ValueError("network rate shape/support or workspace cap")
    if np.any(mask & ~state.supported) or not np.isfinite(r[mask]).all() or np.any(r[mask] < 0):
        raise ValueError("invalid supported network rates")
    out = np.full((n, len(ids)), np.nan)
    for i in np.flatnonzero(mask):
        active = r[i] > 0
        graph = coo_matrix((np.ones(active.sum()), (dst[active], src[active])), shape=(len(ids),)*2).tocsc()
        nc, labels = connected_components(graph, directed=True, connection="strong")
        closed = np.ones(nc, bool)
        cross = labels[src[active]] != labels[dst[active]]
        closed[labels[src[active][cross]]] = False
        if closed.sum() != 1:
            raise ValueError("multiple closed stationary classes in declared network")
        out[i] = stationary_level_populations(len(ids), src, dst, r[i])
    return AbsorberLevels(state, Z, q, ids, weights, out,
                          np.broadcast_to(mask[:, None], out.shape), state.mesh.ids,
                          provenance, normalized=True)


def build_absorber_lines(levels, transitions, velocity_cm_s, leaf_ids, *,
                         mass_u, turbulent_b_cm_s=0., velocity_provenance):
    """Build a coherent blend from a single shared level ledger.

    No pairwise independent fractions, duplicate level pair (even if its
    wavelength differs), or missing level identity. Explicit atomic mass
    enables elements outside the original ten-element default mass table.
    """
    if not isinstance(levels, AbsorberLevels) or not isinstance(velocity_provenance, str) or not velocity_provenance.strip():
        raise ValueError("shared level ledger and velocity provenance required")
    rows = np.asarray(leaf_ids)
    if rows.dtype.kind not in "iu" or not np.array_equal(rows, levels.leaf_ids):
        raise ValueError("velocity leaf IDs/order")
    if mass_u is None or not np.isscalar(mass_u) or not np.isfinite(mass_u) or mass_u <= 0:
        raise ValueError("explicit positive atomic mass required")
    lookup = {v: i for i, v in enumerate(levels.level_ids)}
    seen = set()
    lines = []
    for line in transitions:
        if not isinstance(line, AbsorberTransition):
            raise TypeError("identified absorber transition required")
        t = line.transition
        if line.key[:2] != (levels.Z, levels.q) or t.lower not in lookup or t.upper not in lookup:
            raise ValueError("transition not identified in shared ion-level ledger")
        if line.key in seen:
            raise ValueError("duplicate absorber level pair")
        seen.add(line.key)
        i, j = lookup[t.lower], lookup[t.upper]
        if t.g_lower != levels.weights[i] or t.g_upper != levels.weights[j]:
            raise ValueError("transition statistical weights differ from ledger")
        ok = levels.supported[:, i] & levels.supported[:, j]
        lo, up = levels.fractions[:, i], levels.fractions[:, j]
        # Reject inversion even when the ion is absent or velocity unsupported.
        if np.any(lo[ok] - t.g_lower/t.g_upper*up[ok] < 0):
            raise ValueError("population inversion not supported")
        lines.append(population_line(levels.state, t, line.damping_s,
                     line.provenance+"; "+levels.provenance+"; "+velocity_provenance,
                     velocity_cm_s, lo, up, turbulent_b_cm_s=turbulent_b_cm_s,
                     mass_u=mass_u, supported=ok))
    if not lines:
        raise ValueError("at least one absorber line required")
    return tuple(lines)


@dataclass(frozen=True, eq=False)
class ChiantiAbsorberModel:
    Z: int
    q: int
    level_ids: tuple
    transitions: tuple
    provenance: str
    _model: object
    network_policy: str
    _network_audit_json: str

    @property
    def network_audit(self):
        """Full exclusion ledger, returned as a fresh JSON-compatible mapping."""
        return json.loads(self._network_audit_json)


def _require_threshold_only(levels, rows, collisions, ip_eV, audit):
    """Fail closed unless the retained network is exactly the bound set.

    No internal bound-state channel may have been discarded, including a
    zero-A record. Excluded unbound channels remain explicitly unmodeled.
    """
    from .chianti_cooling import _CM_EV
    by_id = {r.level:r for r in levels}
    if audit["auto_upper_ids"] or audit["inverted_radiative_count"] or audit["preferred_inversions"]:
        raise ValueError("autoionizing or inverted network not supported by bound-threshold policy")
    def preferred(r):
        if not np.isfinite(r.energy_obs) or r.energy_obs < 0 or (r.level != 1 and r.energy_obs == 0):
            return r.energy_theory
        return r.energy_obs
    # The original selector uses preferred energies for membership even when
    # it selects a theoretical map to orient retained transitions.
    energy = {i:preferred(r) for i,r in by_id.items()}
    if not np.isfinite(list(energy.values())).all():
        raise ValueError("invalid bound-threshold energies")
    kept = set(audit["retained_level_ids"])
    excluded = set(audit["excluded_level_ids"])
    bound = {i for i,e in energy.items() if (e-energy[1])*_CM_EV < ip_eV}
    if kept != bound or excluded != set(by_id)-bound or 1 not in kept or not excluded:
        raise ValueError("exclusions not exactly the ionization-threshold complement")
    # Compare the complete actual exclusion list with the provider's ledger,
    # not just counts. No unidentified endpoints are permitted.
    if any(r.lower not in by_id or r.upper not in by_id for r in (*rows,*collisions)):
        raise ValueError("unidentified bound-threshold channel")
    rad = [[r.lower,r.upper,r.a_value,r.wavelength] for r in rows
           if r.lower in excluded or r.upper in excluded]
    col = [[r.lower,r.upper,r.delta_e_ryd] for r in collisions
           if r.lower in excluded or r.upper in excluded]
    if rad != audit["excluded_radiative"] or col != audit["excluded_collision"]:
        raise ValueError("excluded channel within retained bound network or audit mismatch")
    if audit["original_radiative_count"] != len(rows) or audit["original_collision_count"] != len(collisions):
        raise ValueError("bound-threshold record count mismatch")
    return kept


def chianti_absorber_model(root, Z, q, *, network_policy="strict"):
    """Pinned CHIANTI bound electron-impact + spontaneous radiative network.

    Strict default rejects any partial network. Explicit "bound_threshold"
    permits only an exact ionization-threshold truncation; all internal
    bound channels must remain. The fixed ion density is assigned to that
    conditional bound-only model, with no continuum coupling or cascades
    from excluded levels. Autoionizing networks and inverted radiative
    repairs remain rejected. Positive vacuum WGFA wavelengths <2000 A only.
    Returns the existing rate model, exact transition list and audit.
    """
    from ._cooling_cache_reference import REFERENCE
    from .electron_rates import _SYMBOLS, ChiantiElectronRates
    from .cooling_compat import (_modern_levels, _modern_radiative, _diagnostic_scups,
                                prepare_bound_cooling_model)
    if network_policy not in ("strict","bound_threshold"):
        raise ValueError("unknown absorber network policy")
    z, q = map(_integer, (Z, q))
    if not 1 <= z <= 30 or not 0 <= q < z:
        raise ValueError("CHIANTI H-Zn bound ion required")
    root = Path(root)
    atom = _SYMBOLS[z]
    base = f"{atom}/{atom}_{q+1}/{atom}_{q+1}"
    names = [base+e for e in (".elvlc", ".wgfa", ".scups")] + ["ip/chianti.ip"]
    hashes = {}
    for name in names:
        h = hashlib.sha256((root/name).read_bytes()).hexdigest()
        if h != REFERENCE["source_sha256"].get(name):
            raise ValueError("unqualified CHIANTI file: "+name)
        hashes[name] = h
    if (root/(base+".auto")).exists() or base+".auto" in REFERENCE["source_sha256"]:
        raise ValueError("autoionizing network not supported")
    levels = _modern_levels(root/names[0])
    rows = _modern_radiative(root/names[1])
    collisions = _diagnostic_scups(root/names[2])
    ip = ChiantiElectronRates(root)._ip[z, q]
    model, audit = prepare_bound_cooling_model(levels, rows, collisions, ip)
    ids = tuple(audit["retained_level_ids"])
    kept = set(ids)
    if audit["partial_network"]:
        if network_policy != "bound_threshold":
            raise ValueError("partial CHIANTI level network not supported")
        kept = _require_threshold_only(levels, rows, collisions, ip, audit)
        if model.n != len(kept) or len(model.a) != len(rows)-len(audit["excluded_radiative"]) or len(model.rows) != len(collisions)-len(audit["excluded_collision"]):
            raise ValueError("retained bound model channel count mismatch")
    retained_rows = [r for r in rows if r.lower in kept and r.upper in kept]
    lookup = {r.level: r for r in levels}
    provenance = "pinned CHIANTI electron-only CR; " + "; ".join(f"{k}={v}" for k,v in hashes.items())
    if audit["partial_network"]:
        provenance += (f"; explicit conditional bound_threshold model: IP={ip:.17g} eV; "
                       f"{len(ids)}/{audit['original_levels']} levels; "
                       f"{len(audit['excluded_radiative'])} radiative and "
                       f"{len(audit['excluded_collision'])} collision records excluded; "
                       "fixed ion abundance assigned to retained bound levels; no continuum coupling")
    catalog = []
    seen = set()
    counts = Counter((r.lower,r.upper) for r in retained_rows)
    for r in retained_rows:
        if not (0 < r.wavelength < 2000 and r.gf > 0 and r.a_value > 0):
            continue
        if not 1 <= r.lower < r.upper or (r.lower,r.upper) in seen:
            raise ValueError("invalid or ambiguous WGFA absorber identity")
        # No duplicate pair even if the other row fails the profile filter.
        if counts[r.lower,r.upper] != 1:
            raise ValueError("ambiguous WGFA absorber identity")
        seen.add((r.lower,r.upper))
        gl, gu = lookup[r.lower].g, lookup[r.upper].g
        gamma = sum(x.a_value for x in retained_rows if x.upper in (r.lower,r.upper))
        t = AbsorptionTransition(r.wavelength, r.gf/gl, gl, gu, provenance, z,q,r.lower,r.upper)
        catalog.append(AbsorberTransition(t,gamma,provenance+"; sum of downward A from both levels"))
    if not catalog:
        raise ValueError("no eligible vacuum absorption transitions")
    # Recheck all source bytes after parsing, before returning a usable model.
    if any(hashlib.sha256((root/k).read_bytes()).hexdigest()!=h for k,h in hashes.items()):
        raise ValueError("CHIANTI input changed during parsing")
    return ChiantiAbsorberModel(z, q, ids, tuple(catalog), provenance, model, network_policy,
                                json.dumps(audit,sort_keys=True,allow_nan=False))


def chianti_absorber_levels(state, catalog):
    """Solve the explicit pinned CR model at fixed T and charge-derived ne.

    Temperature scope 100..1e8 K; ne=0 and out-of-scope rows unavailable.
    No proton collisions, photon pumping, recombination cascades or LTE.
    For a threshold-truncated catalog, unit-sum fractions are conditional
    on the fixed ion being represented entirely by the retained bound levels.
    """
    if not isinstance(state, FixedIonicState) or not isinstance(catalog, ChiantiAbsorberModel):
        raise TypeError("fixed state and pinned CHIANTI absorber model required")
    model, ids = catalog._model, catalog.level_ids
    s = state.plasma
    s.layout.stage_index(catalog.Z, catalog.q)
    T = s.temperature_K
    charge = np.concatenate([np.arange(z+1) for z in s.layout.atomic_numbers])
    abundance = np.repeat(s.abundance_per_H, np.diff(s.layout.offsets))
    ne = s.hydrogen_density_cm3*(s.fractions@(charge*abundance))
    ok = state.supported & (T >= 100) & (T <= 1e8) & (ne > 0) & np.isfinite(ne)
    src = np.r_[model.cl,model.cu,model.ru]
    dst = np.r_[model.cu,model.cl,model.rl]
    if len(ids) != model.n or len(T)*max(len(src),len(ids)) > 4_000_000:
        raise ValueError("CR model identity or workspace cap")
    # Restrict to the intersection of each recorded scaled fit domain.
    # Do not feed endpoint-clamped or negative spline values into the
    # existing provider. Type 6 is log10(Upsilon), so negative is legal.
    from scipy.interpolate import CubicSpline
    from .chianti_cooling import _K, _EV, _RYD
    use = np.flatnonzero(ok)
    for row in model.rows:
        if not len(use):
            break
        u = _K*T[use]/(_EV*_RYD*row.delta_e_ryd)
        c, k = row.c_param, row.spline_type
        x = 1-np.log(c)/np.log(u+c) if k in (1,4) else u/(u+c)
        within = np.isfinite(x) & (x >= row.scaled_x[0]) & (x <= row.scaled_x[-1])
        y = CubicSpline(row.scaled_x,row.scaled_y,extrapolate=False)(x)
        within &= np.isfinite(y) & ((y >= 0) | (k == 6))
        ok[use[~within]] = False
        use = use[within]
    rates = np.full((len(T),len(src)),np.nan)
    if ok.any():
        u,d = model.coefficients(T[ok])
        rates[ok] = np.column_stack((ne[ok,None]*u,ne[ok,None]*d,
                                    np.broadcast_to(model.a,(ok.sum(),len(model.a)))))
    ids = np.asarray(ids)
    return solve_absorber_network(state,catalog.Z,catalog.q,ids,model.g,ids[src],ids[dst],rates,
                                  leaf_ids=state.mesh.ids,supported=ok,provenance=catalog.provenance)


def absorber_profile(path, grid, lines, *, backend="reference", library=None, threads=1):
    """Direct pure screen, grouped representative Voigt tau and finite EW.

    Unknown path material makes full transmission/EW unavailable. Known tau
    is a partial diagnostic only. No extinction counted as thermal heating.
    """
    if not isinstance(grid, EnergyGrid) or not isinstance(path, RayPath):
        raise TypeError("RayPath and EnergyGrid required")
    lines = tuple(lines)
    if not lines:
        raise ValueError("at least one line required")
    n, g = len(path.rows), len(grid.edges_eV)-1
    if n*g > 4_000_000 or len(lines)*g > 4_000_000 or 2*len(lines)*n > 4_000_000:
        raise ValueError("profile workspace cap")
    keys, tau = [], []
    shared = {}
    ok = np.ones(n,bool)
    for line in lines:
        if not isinstance(line, VoigtLine):
            raise TypeError("VoigtLine required")
        key = AbsorberTransition(line.line.transition,line.damping_s,line.provenance).key
        if key in keys:
            raise ValueError("duplicate absorber level pair")
        keys.append(key)
        # Protect shared level identity even if a caller combines multiple
        # line batches before observer transfer.
        dl=line.line
        if dl.mesh is not path.mesh:
            raise ValueError("line/path mesh mismatch")
        valid=dl.supported[path.rows]
        for lid,weight,values in ((key[2],dl.transition.g_lower,dl.lower_cm3),
                                  (key[3],dl.transition.g_upper,dl.upper_cm3)):
            lk=key[:2]+(lid,)
            current=values[path.rows]
            if lk in shared:
                oldw,old,known=shared[lk]
                both=known & valid
                if oldw!=weight or not np.allclose(old[both],current[both],rtol=TOL,atol=0):
                    raise ValueError("inconsistent shared absorber level")
                shared[lk]=(weight,np.where(valid,current,old),known | valid)
            else:
                shared[lk]=(weight,current,valid)
        k, mask = line.opacity(path,grid,backend=backend,library=library,threads=threads)
        ok &= mask
        tau.append(np.sum(np.where(mask[:,None],k,0)*path.length_cm[:,None],axis=0))
    tau = np.asarray(tau)
    total = tau.sum(0)
    if not np.isfinite(total).all() or np.any(total<0):
        raise ValueError("nonrepresentable optical depth")
    complete = bool(ok.all())
    deficit = -np.expm1(-total) if complete else np.full(g,np.nan)
    e = grid.edges_eV
    return dict(keys=tuple(keys),known_line_tau=tau,known_tau=total,
                complete=complete,missing_length_cm=float(path.length_cm[~ok].sum()),
                transmission=np.exp(-total) if complete else np.full(g,np.nan),
                ew_eV=float(deficit@np.diff(e)),
                ew_A=float(deficit@(HC_EV_A*(1/e[:-1]-1/e[1:]))),
                energy_edges_eV=e)
