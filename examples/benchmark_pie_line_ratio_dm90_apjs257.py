"""Benchmark flux-ratio and PIE Teff estimators against DM90 for ApJS 257, 58.

The script reads Danehkar (2021, ApJS, 257, 58) CDS tables.  The default
benchmark is a PIE-derived flux-proxy Teff--logU estimator: the reported Teff is
obtained by fitting observed [O III] 5007/Hbeta and He II 4686/Hbeta ratios with
a calibrated one-zone PIE proxy model.  The default estimator intentionally
ignores ionic fractions and abundance columns, because regional ionic fractions
can depend on geometry and aperture effects.

A pure DM90 flux-ratio table and the older abundance-dependent one-zone
blackbody PIE inverse solver remain available through command-line options for
comparison and diagnostics.

Example:

    python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
        table4.dat table6.dat table13.dat

The CDS/VizieR machine-readable tables associated with Danehkar (2021,
ApJS, 257, 58) can be downloaded from:

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58
"""

from __future__ import annotations

import argparse
import math
import time
from pathlib import Path
import numpy as np
import sys
from typing import Dict, Iterable, Optional, Tuple

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from chianti_tools import diagnostics, pie


# -----------------------------------------------------------------------------
# Lightweight Python cache for PIE Teff/logU proxy evaluations.
#
# The benchmark repeatedly asks for the same one-zone PIE fractions, especially
# during scale calibration, split-line diagnostics, and local optimizer probes.
# Caching here avoids repeated scalar calls to pie.calc_ion_fractions while
# preserving the pure-Python fallback path.  The key is rounded in log-space so
# nearby optimizer calls can share values without changing benchmark-level
# precision materially.
# -----------------------------------------------------------------------------
_PIE_EVAL_CACHE: dict[tuple[object, ...], float] = {}
_PIE_EVAL_CACHE_STATS = {"hits": 0, "misses": 0, "disabled": 0}
_PIE_EVAL_CACHE_ENABLED = True
_PIE_EVAL_CACHE_DIGITS = 5

# v0.3.82: reusable coarse Teff-grid cache for flux-proxy solvers.
# The grid cache avoids recomputing the same O++/He++ arrays for joint and
# split-line solves at the same (Te, ne, logU, Teff bounds).
_PIE_GRID_CACHE: dict[tuple[object, ...], tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
_PIE_GRID_CACHE_STATS = {"hits": 0, "misses": 0}
_PIE_BACKEND_USED = {"requested": "python", "effective": "python", "cpp_fallbacks": 0}
_PIE_GRID_PROFILE: dict[tuple[object, ...], dict[str, object]] = {}
_PROFILE_TIMERS: dict[str, list[float]] = {}
_ROW_TIMINGS: list[tuple[str, float]] = []


class _ProfileTimer:
    """Tiny context manager used by --profile-timing."""

    def __init__(self, name: str):
        self.name = str(name)
        self.t0 = 0.0

    def __enter__(self):
        self.t0 = time.perf_counter()
        return self

    def __exit__(self, exc_type, exc, tb):
        elapsed = time.perf_counter() - self.t0
        calls, total = _PROFILE_TIMERS.get(self.name, [0.0, 0.0])
        _PROFILE_TIMERS[self.name] = [calls + 1.0, total + elapsed]
        return False


def _profile_timer(name: str) -> _ProfileTimer:
    return _ProfileTimer(name)


def _reset_profile_timers() -> None:
    _PROFILE_TIMERS.clear()
    _ROW_TIMINGS.clear()


def _reset_pie_eval_cache(*, enabled: bool = True, digits: int = 5) -> None:
    global _PIE_EVAL_CACHE_ENABLED, _PIE_EVAL_CACHE_DIGITS
    _PIE_EVAL_CACHE.clear()
    _PIE_GRID_CACHE.clear()
    _PIE_GRID_CACHE_STATS["hits"] = 0
    _PIE_GRID_CACHE_STATS["misses"] = 0
    _PIE_GRID_PROFILE.clear()
    _PIE_EVAL_CACHE_STATS["hits"] = 0
    _PIE_EVAL_CACHE_STATS["misses"] = 0
    _PIE_EVAL_CACHE_STATS["disabled"] = 0
    _PIE_EVAL_CACHE_ENABLED = bool(enabled)
    _PIE_EVAL_CACHE_DIGITS = max(2, int(digits))


def _pie_eval_cache_info() -> tuple[int, int, int, int]:
    """Return cache hits, misses, disabled evaluations, and current size."""
    return (
        int(_PIE_EVAL_CACHE_STATS["hits"]),
        int(_PIE_EVAL_CACHE_STATS["misses"]),
        int(_PIE_EVAL_CACHE_STATS["disabled"]),
        len(_PIE_EVAL_CACHE),
    )


def _rounded_log10(value: float, digits: int) -> float:
    try:
        v = float(value)
        if v <= 0.0 or not math.isfinite(v):
            return math.nan
        return round(math.log10(v), digits)
    except Exception:
        return math.nan


def _pie_eval_cache_key(
    ion: str,
    *,
    te: float,
    ne: float,
    teff: float,
    logu: float,
    atomic_data_root: Path,
) -> tuple[object, ...]:
    digits = _PIE_EVAL_CACHE_DIGITS
    return (
        str(ion),
        _rounded_log10(te, max(3, digits - 1)),
        _rounded_log10(ne, max(3, digits - 1)),
        _rounded_log10(teff, digits),
        round(float(logu), digits),
        str(Path(atomic_data_root)),
    )


def _print_timing_report(args, start_time: float) -> None:
    if not bool(getattr(args, "timing", False)):
        return
    elapsed = time.perf_counter() - start_time
    hits, misses, disabled, size = _pie_eval_cache_info()
    ghits = int(_PIE_GRID_CACHE_STATS.get("hits", 0))
    gmisses = int(_PIE_GRID_CACHE_STATS.get("misses", 0))
    total = hits + misses
    hit_rate = hits / total if total else 0.0
    print()
    print("Timing / PIE cache")
    print("------------------")
    print(f"elapsed wall time : {elapsed:.3f} s")
    print(f"PIE cache enabled : {bool(_PIE_EVAL_CACHE_ENABLED)}")
    print(f"PIE cache digits  : {_PIE_EVAL_CACHE_DIGITS}")
    print(f"PIE cache hits    : {hits}")
    print(f"PIE cache misses  : {misses}")
    print(f"PIE cache size    : {size}")
    print(f"PIE cache hit rate: {hit_rate:.3f}")
    print(f"PIE grid hits     : {ghits}")
    print(f"PIE grid misses   : {gmisses}")
    print(f"PIE grid size     : {len(_PIE_GRID_CACHE)}")
    print(f"solver requested  : {_PIE_BACKEND_USED.get('requested', 'python')}")
    print(f"solver effective  : {_PIE_BACKEND_USED.get('effective', 'python')}")
    print(f"cpp fallbacks     : {_PIE_BACKEND_USED.get('cpp_fallbacks', 0)}")
    if disabled:
        print(f"PIE evals uncached: {disabled}")
    if bool(getattr(args, "profile_timing", False)) and _PROFILE_TIMERS:
        print()
        print("Profile timing")
        print("--------------")
        for name, (calls, seconds) in sorted(_PROFILE_TIMERS.items(), key=lambda kv: kv[1][1], reverse=True):
            avg = seconds / calls if calls else 0.0
            print(f"{name:32s} {seconds:10.3f} s  calls={int(calls):5d}  avg={avg:.5f} s")
    if bool(getattr(args, "profile_row_timing", False)) and _ROW_TIMINGS:
        print()
        print("Per-row timing")
        print("--------------")
        for name, seconds in sorted(_ROW_TIMINGS, key=lambda item: item[1], reverse=True):
            print(f"{name:20s} {seconds:10.3f} s")

    if bool(getattr(args, "profile_by_logu", False)) and _PIE_GRID_PROFILE:
        print()
        print("PIE Teff-grid keys by rounded logU")
        print("-----------------------------------")
        print("columns: hits, misses, logU_key, Te, ne, n_grid, solver")
        def _sort_key(item):
            k, v = item
            return (float(v.get("logu", 999.0)), float(v.get("te", 0.0)), float(v.get("ne", 0.0)))
        for _key, info in sorted(_PIE_GRID_PROFILE.items(), key=_sort_key):
            print(f"{int(info.get('hits',0)):5d} {int(info.get('misses',0)):6d} {float(info.get('logu',math.nan)):9.4f} {float(info.get('te',math.nan)):8.1f} {float(info.get('ne',math.nan)):9.1f} {int(info.get('n_grid',0)):6d} {info.get('solver','')}")


def _parts(line: str) -> list[str]:
    return [p.strip() for p in line.rstrip("\n").split("|")]


def _read_lines_table4(path: Path) -> Dict[str, Dict[str, float]]:
    out: Dict[str, Dict[str, float]] = {}
    for row in path.read_text().splitlines():
        p = _parts(row)
        if len(p) < 9:
            continue
        name = p[1]
        try:
            lab = float(p[3])
            inten = float(p[8])
        except Exception:
            continue
        d = out.setdefault(name, {})
        if p[4] == "[O III]" and abs(lab - 5006.84) <= 1.5:
            d["oiii_5007"] = inten
        elif p[4] == "He II" and abs(lab - 4685.68) <= 2.0:
            d["heii_4686"] = inten
    return out


def _read_conditions_table6(path: Path) -> Dict[str, Dict[str, float]]:
    out: Dict[str, Dict[str, float]] = {}
    for row in path.read_text().splitlines():
        p = _parts(row)
        if len(p) < 6:
            continue
        name, typ, ion = p[1], p[2], p[3]
        try:
            val = float(p[5])
        except Exception:
            continue
        d = out.setdefault(name, {})
        if typ == "Te" and ion == "[O III]":
            d["te"] = val
        elif typ == "Te" and ion == "[N II]" and "te" not in d:
            d["te"] = val
        elif typ == "Ne" and ion == "[S II]":
            d["ne"] = val
        elif typ == "Ne" and ion == "[Ar IV]" and "ne" not in d:
            d["ne"] = val
    return out


def _read_abundances_table13(path: Path) -> Dict[str, Dict[str, float]]:
    out: Dict[str, Dict[str, float]] = {}
    for row in path.read_text().splitlines():
        p = _parts(row)
        if len(p) < 6:
            continue
        name, ion, typ, icf = p[1], p[2], p[3], p[4]
        try:
            abund = float(p[5])
        except Exception:
            continue
        d = out.setdefault(name, {})
        if ion == "He^+/H" and typ == "ORL":
            d["he_plus"] = abund
        elif ion == "He^2+/H" and typ == "ORL":
            d["he_plusplus"] = abund
        elif ion == "He/H" and typ == "ORL":
            d["he_h"] = abund
        elif ion == "O^+/H" and typ == "CEL":
            d["o_plus"] = abund
        elif ion == "O^2+/H" and typ == "CEL":
            d["o_plusplus"] = abund
        elif ion == "O/H" and typ == "CEL" and icf == "KB94":
            d["o_h"] = abund
        elif ion == "O/H" and typ == "CEL" and "o_h" not in d:
            d["o_h"] = abund
    return out



def _adopt_abundances(
    a: Dict[str, float],
    *,
    o_h_mode: str,
    he_h_mode: str,
    o_h_default: float,
    he_h_default: float,
    o_h_fixed: float,
    he_h_fixed: float,
) -> tuple[Optional[float], Optional[float], Optional[float], Optional[float], Optional[float], Optional[float]]:
    """Return adopted O/H and He/H plus the underlying ionic abundances."""
    o_plus = a.get("o_plus")
    o_plusplus = a.get("o_plusplus")
    he_plus = a.get("he_plus")
    he_plusplus = a.get("he_plusplus")

    if he_h_mode == "ionic_sum":
        if he_plus is not None and he_plusplus is not None:
            he_h: Optional[float] = he_plus + he_plusplus
        else:
            he_h = a.get("he_h", he_h_default)
    elif he_h_mode == "auto":
        he_h = None
    elif he_h_mode == "fixed":
        he_h = he_h_fixed
    else:
        he_h = a.get("he_h", he_h_default)

    if o_h_mode == "ionic_icf":
        if o_plus is not None and o_plusplus is not None and he_plus is not None and he_h is not None and he_plus > 0.0:
            o_h: Optional[float] = (o_plus + o_plusplus) * (he_h / he_plus) ** (2.0 / 3.0)
        else:
            o_h = a.get("o_h", o_h_default)
    elif o_h_mode == "auto":
        o_h = None
    elif o_h_mode == "fixed":
        o_h = o_h_fixed
    else:
        o_h = a.get("o_h", o_h_default)

    return o_h, he_h, o_plus, o_plusplus, he_plus, he_plusplus


def _fit_logu_o3_relation(points: list[tuple[float, float]]) -> tuple[float, float, float]:
    """Fit logU = a + b log10([O III]5007/Hbeta)."""
    if len(points) < 2:
        return math.nan, math.nan, math.nan
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    xbar = sum(xs) / len(xs)
    ybar = sum(ys) / len(ys)
    den = sum((x - xbar) ** 2 for x in xs)
    if den <= 0.0:
        return math.nan, math.nan, math.nan
    b = sum((x - xbar) * (y - ybar) for x, y in points) / den
    a = ybar - b * xbar
    rms = math.sqrt(sum((y - (a + b * x)) ** 2 for x, y in points) / max(1, len(points) - 2)) if len(points) > 2 else 0.0
    return float(a), float(b), float(rms)

def _iter_objects(lines: Dict[str, Dict[str, float]], *, include_zero_heii: bool = True) -> Iterable[str]:
    """Iterate benchmark objects.

    By default, include objects with no He II 4686 entry (treated as He II=0)
    or a non-positive He II value.  Positive-He II rows use the two-ratio
    Teff/logU inverse solver.  Zero-He II rows are included by default for the
    DM90 comparison table.  The default benchmark uses a DM90-anchored PIE
    calibration for those rows: set Teff to the empirical DM90 value and solve
    logU from [O III]/Hbeta.  This returns a benchmark logU but not an
    independent PIE Teff.  Set include_zero_heii=False to benchmark only the
    positive-He II sample.
    """
    for name in sorted(lines):
        d = lines[name]
        if "oiii_5007" not in d:
            continue
        heii = float(d.get("heii_4686", 0.0))
        if heii > 0.0 or include_zero_heii:
            yield name


def _required_o2_abundance(*, te: float, ne: float, oiii_hbeta: float) -> float:
    """Return O++/H+ required by [O III] 5007/Hbeta using public API."""
    try:
        return float(diagnostics.calc_abundance(
            "o_iii",
            temperature=float(te),
            density=float(ne),
            line_flux=float(oiii_hbeta) * 100.0,
            hbeta_flux=100.0,
            wave="5007",
            level_num=5,
        ))
    except TypeError:
        return float(diagnostics.calc_abundance(
            "o_iii",
            temperature=float(te),
            density=float(ne),
            line_flux=float(oiii_hbeta) * 100.0,
            wave="5007",
            level_num=5,
        ))


def _required_he2_abundance(*, te: float, ne: float, heii_hbeta: float) -> float:
    """Return He++/H+ required by He II 4686/Hbeta using package emissivities."""
    if heii_hbeta <= 0.0:
        return 0.0
    try:
        eps_hb, _eps_o3, eps_he2, _info = pie._resolve_o3_he2_emissivities(  # type: ignore[attr-defined]
            te=float(te),
            ne=float(ne),
            eps_hbeta=None,
            eps_oiii_5007=None,
            eps_heii_4686=None,
            chianti_root=None,
            pop_solver=None,
        )
        return float(heii_hbeta) * float(eps_hb) / float(eps_he2)
    except Exception:
        return math.nan


def _solve_o3_only_pie_fixed_logu(
    *,
    te: float,
    ne: float,
    oiii_hbeta: float,
    o_h: float,
    logu: float,
    teff_bounds: tuple[float, float],
    atomic_data_root: Path,
    n_energy: int,
    branch: str = "softest",
) -> tuple[float, float, bool, float]:
    """Solve Teff from [O III]/Hbeta at fixed logU.

    This is a conditional conditional OIII-only PIE solve used when He II 4686 is absent.
    It is not a two-unknown inverse solution: logU is fixed by the caller, and
    the reported Teff is conditional on that choice.

    The O++ fraction as a function of Teff at fixed logU can be non-monotonic.
    For zero-He II rows the physically appropriate default is the *softest*
    branch: the lowest-temperature solution that reaches the required O++
    fraction.  This avoids selecting an artificially hot, high-Teff branch when
    the same [O III]/Hbeta constraint can be matched by a cooler ionizing source.
    Use branch="best" to recover the previous global closest-fit behavior.
    """
    if o_h <= 0.0:
        return math.nan, math.nan, False, math.nan
    o2_req = _required_o2_abundance(te=te, ne=ne, oiii_hbeta=oiii_hbeta)
    f_req = o2_req / float(o_h)
    if not math.isfinite(f_req) or f_req <= 0.0 or f_req > 1.0:
        return math.nan, f_req, False, math.nan

    lo, hi = math.log10(float(teff_bounds[0])), math.log10(float(teff_bounds[1]))
    log_f_req = math.log10(f_req)

    def f_model(logt: float) -> float:
        try:
            return float(pie.calc_ion_fractions(
                "O III",
                te=float(te),
                ne=float(ne),
                logu=float(logu),
                teff=10.0 ** float(logt),
                atomic_data_root=atomic_data_root,
                solver="python",
            ))
        except Exception:
            return math.nan

    def g(logt: float) -> float:
        fm = f_model(logt)
        if not math.isfinite(fm) or fm <= 0.0:
            return math.nan
        return math.log10(fm) - log_f_req

    def score(logt: float) -> float:
        gg = g(logt)
        if not math.isfinite(gg):
            return 1.0e6
        return gg * gg

    # Coarse scan first, because f(O++) can be non-monotonic with Teff.
    # The default softest-branch mode chooses the first valid crossing in
    # increasing Teff, rather than the global closest minimum on a hotter branch.
    n_scan = 140
    xs = [lo + (hi - lo) * i / (n_scan - 1) for i in range(n_scan)]
    gs = [(x, g(x)) for x in xs]
    valid = [(x, y) for x, y in gs if math.isfinite(y)]
    if not valid:
        return math.nan, f_req, False, math.nan

    best_x = None
    if branch == "softest":
        # First sign change gives the lowest-temperature PIE branch.  Do not
        # pre-select a near-exact grid point anywhere in the scan: f(O++) at
        # fixed logU can be non-monotonic with Teff, and a hot branch can land
        # closer to the requested fraction than the physically softer crossing.
        # For HeII non-detections the appropriate default is therefore the
        # first crossing reached as Teff increases from the lower bound.
        for (x0, y0), (x1, y1) in zip(valid[:-1], valid[1:]):
            if y0 == 0.0:
                best_x = x0
                break
            if y0 * y1 < 0.0:
                try:
                    from scipy.optimize import brentq
                    best_x = float(brentq(g, x0, x1, xtol=2.0e-4, maxiter=80))
                except Exception:
                    # Linear interpolation in log-Teff is sufficient as a fallback.
                    frac = abs(y0) / (abs(y0) + abs(y1))
                    best_x = x0 + (x1 - x0) * frac
                break
        # If the lower-bound grid point itself is already a valid match, keep it.
        if best_x is None and valid and abs(valid[0][1]) <= 5.0e-3:
            best_x = valid[0][0]

    # Previous/global behavior, or fallback if the softest branch was not found.
    if best_x is None:
        vals = [(score(x), x) for x in xs]
        vals = [(v, x) for v, x in vals if math.isfinite(v)]
        if not vals:
            return math.nan, f_req, False, math.nan
        vals.sort()
        best_score, best_x = vals[0]
        try:
            from scipy.optimize import minimize_scalar
            step = (hi - lo) / (n_scan - 1)
            a = max(lo, best_x - 2.0 * step)
            b = min(hi, best_x + 2.0 * step)
            opt = minimize_scalar(score, bounds=(a, b), method="bounded", options={"xatol": 2e-4})
            if opt.success and float(opt.fun) <= best_score:
                best_x = float(opt.x)
        except Exception:
            pass

    fm = f_model(best_x)
    resid = math.log10(fm) - math.log10(f_req) if fm > 0.0 else math.nan
    success = bool(math.isfinite(resid) and abs(resid) <= 5.0e-3)
    return 10.0 ** best_x, f_req, success, resid



def _solve_logu_at_fixed_teff_from_o3(
    *,
    te: float,
    ne: float,
    oiii_hbeta: float,
    o_h: float,
    teff: float,
    logu_bounds: tuple[float, float],
    atomic_data_root: Path,
    n_energy: int,
) -> tuple[float, float, bool, float]:
    """Solve logU from [O III]/Hbeta at a fixed Teff.

    This is used for zero-HeII benchmark rows in the DM90-anchored mode.  The
    empirical DM90 Teff provides the missing closure, and the PIE model solves
    only the ionization parameter required to reproduce the O++ fraction implied
    by [O III] 5007/Hbeta and the adopted O/H.
    """
    if o_h <= 0.0 or teff <= 0.0:
        return math.nan, math.nan, False, math.nan
    o2_req = _required_o2_abundance(te=te, ne=ne, oiii_hbeta=oiii_hbeta)
    f_req = o2_req / float(o_h)
    if not math.isfinite(f_req) or f_req <= 0.0 or f_req > 1.0:
        return math.nan, f_req, False, math.nan

    log_f_req = math.log10(f_req)
    lo, hi = float(logu_bounds[0]), float(logu_bounds[1])

    def f_model(logu: float) -> float:
        try:
            return float(pie.calc_ion_fractions(
                "O III",
                te=float(te),
                ne=float(ne),
                logu=float(logu),
                teff=float(teff),
                atomic_data_root=atomic_data_root,
                solver="python",
            ))
        except Exception:
            return math.nan

    def g(logu: float) -> float:
        fm = f_model(logu)
        if not math.isfinite(fm) or fm <= 0.0:
            return math.nan
        return math.log10(fm) - log_f_req

    # Scan logU because f(O++) can be non-monotonic in extreme cases.  Prefer
    # the lowest-|residual| solution, and refine sign-change intervals when possible.
    n_scan = 160
    xs = [lo + (hi - lo) * i / (n_scan - 1) for i in range(n_scan)]
    vals = [(x, g(x)) for x in xs]
    valid = [(x, y) for x, y in vals if math.isfinite(y)]
    if not valid:
        return math.nan, f_req, False, math.nan

    candidates: list[tuple[float, float]] = []
    for (x0, y0), (x1, y1) in zip(valid[:-1], valid[1:]):
        if y0 == 0.0:
            candidates.append((0.0, x0))
        elif y0 * y1 < 0.0:
            try:
                from scipy.optimize import brentq
                xr = float(brentq(g, x0, x1, xtol=2.0e-5, maxiter=80))
                gr = g(xr)
                candidates.append((abs(gr) if math.isfinite(gr) else 1.0e6, xr))
            except Exception:
                frac = abs(y0) / (abs(y0) + abs(y1))
                xr = x0 + (x1 - x0) * frac
                gr = g(xr)
                candidates.append((abs(gr) if math.isfinite(gr) else 1.0e6, xr))
    if not candidates:
        candidates = [(abs(y), x) for x, y in valid]

    resid, logu_best = min(candidates, key=lambda t: t[0])
    ok = math.isfinite(resid) and resid <= 5.0e-3
    return float(logu_best), f_req, bool(ok), float(resid)


def _solve_o3_heii_upper_limit_pie(
    *,
    te: float,
    ne: float,
    hbeta: float,
    oiii_5007: float,
    heii_upper_hbeta: float,
    o_h: float,
    he_h: float,
    o_plus: Optional[float],
    o_plusplus: Optional[float],
    he_plus: Optional[float],
    he_plusplus: Optional[float],
    teff_guess: float,
    logu_guess: float,
    teff_bounds: tuple[float, float],
    atomic_data_root: Path,
    n_energy: int,
    max_nfev: int,
) -> pie.TeffLogULineRatioSolution:
    """Solve zero-HeII rows as a PIE upper-limit/non-detection problem.

    A tabulated He II intensity of zero should not force logU to a fixed value.
    It is better treated as a non-detection.  The public two-ratio PIE solver
    is therefore called with a small positive He II/Hbeta upper-limit target.
    This gives the optimizer two constraints and lets both Teff and logU move.

    The returned Teff/logU are still conditional on the adopted upper limit,
    but they are produced by the same PIE line-ratio solver used for positive
    He II rows, not by a separate fixed-logU OIII-only inversion.
    """
    upper = max(float(heii_upper_hbeta), 1.0e-12)
    return pie.solve_teff_logu_from_o3_he2_lines(
        te=float(te),
        ne=float(ne),
        hbeta=float(hbeta),
        oiii_5007=float(oiii_5007),
        heii_4686=float(upper) * float(hbeta),
        o_h=float(o_h),
        he_h=float(he_h),
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
        abundance_mode="fixed",
        sed="blackbody",
        teff_guess=float(teff_guess),
        logu_guess=float(logu_guess),
        teff_bounds=teff_bounds,
        atomic_data_root=atomic_data_root,
        n_energy=int(n_energy),
        max_nfev=int(max_nfev),
    )




def _pie_fraction(
    ion: str,
    *,
    te: float,
    ne: float,
    teff: float,
    logu: float,
    atomic_data_root: Path,
    solver: str = "python",
    pie_cpp_lib: str | Path | None = None,
) -> float:
    """Return a one-zone PIE ion fraction for the proxy estimator.

    This function is the hot scalar kernel for the flux-proxy Teff benchmark.
    v0.3.81 adds a lightweight Python cache keyed by ion, Te, ne, Teff, logU,
    and atomic-data root.  The cache is deliberately local to one script run so
    changing atomic data or solver options cannot leave stale values on disk.
    """
    if not _PIE_EVAL_CACHE_ENABLED:
        _PIE_EVAL_CACHE_STATS["disabled"] += 1
    else:
        key = _pie_eval_cache_key(ion + ":" + str(solver), te=te, ne=ne, teff=teff, logu=logu, atomic_data_root=atomic_data_root)
        cached = _PIE_EVAL_CACHE.get(key)
        if cached is not None:
            _PIE_EVAL_CACHE_STATS["hits"] += 1
            return cached

    try:
        requested = (solver or "python").lower()
        if requested not in {"python", "cpp", "auto"}:
            requested = "python"
        call_solver = "cpp" if requested in {"cpp", "auto"} else "python"
        try:
            val = pie.calc_ion_fractions(
                ion,
                te=float(te),
                ne=float(ne),
                logu=float(logu),
                teff=float(teff),
                atomic_data_root=atomic_data_root,
                solver=call_solver,
                pie_cpp_lib=pie_cpp_lib,
            )
            out = float(val)
            if requested in {"cpp", "auto"}:
                _PIE_BACKEND_USED["effective"] = "cpp"
        except Exception:
            if requested == "auto":
                _PIE_BACKEND_USED["cpp_fallbacks"] = int(_PIE_BACKEND_USED.get("cpp_fallbacks", 0)) + 1
                val = pie.calc_ion_fractions(
                    ion,
                    te=float(te),
                    ne=float(ne),
                    logu=float(logu),
                    teff=float(teff),
                    atomic_data_root=atomic_data_root,
                    solver="python",
                )
                out = float(val)
                if _PIE_BACKEND_USED.get("effective") != "cpp":
                    _PIE_BACKEND_USED["effective"] = "python"
            elif requested == "cpp":
                raise
            else:
                out = math.nan
    except Exception:
        out = math.nan

    if _PIE_EVAL_CACHE_ENABLED:
        _PIE_EVAL_CACHE[key] = out
        _PIE_EVAL_CACHE_STATS["misses"] += 1
    return out



def _pie_fraction_grid(
    *,
    te: float,
    ne: float,
    logu: float,
    teff_bounds: tuple[float, float],
    atomic_data_root: Path,
    n_grid: int,
    solver: str = "python",
    pie_cpp_lib: str | Path | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return cached coarse arrays of log10(Teff), f(O++), and f(He++).

    This is the main v0.3.82 speed path for the flux-proxy Teff solvers.  The
    expensive PIE ion-fraction calls are performed once per rounded
    (Te, ne, logU, Teff bounds, grid size, atomic root) combination, then the
    joint, OIII-only, and HeII-only solvers use vectorized NumPy residuals on
    the cached arrays.  Optional local refinement still calls the scalar kernel
    near the best grid point.
    """
    n_grid = max(24, int(n_grid))
    lo = math.log10(float(teff_bounds[0]))
    hi = math.log10(float(teff_bounds[1]))
    digits = _PIE_EVAL_CACHE_DIGITS
    key = (
        round(_rounded_log10(te, max(3, digits - 1)), max(3, digits - 1)),
        round(_rounded_log10(ne, max(3, digits - 1)), max(3, digits - 1)),
        round(float(logu), digits),
        round(lo, digits),
        round(hi, digits),
        int(n_grid),
        str(Path(atomic_data_root)),
        str(solver or "python"),
    )
    # Per-key diagnostics for --profile-by-logu.  The key is already rounded,
    # so this also exposes whether tiny logU differences are preventing grid reuse.
    prof = _PIE_GRID_PROFILE.setdefault(key, {
        "hits": 0, "misses": 0, "logu": round(float(logu), digits),
        "te": float(te), "ne": float(ne), "n_grid": int(n_grid),
        "solver": str(solver or "python"),
    })
    cached = _PIE_GRID_CACHE.get(key)
    if cached is not None:
        _PIE_GRID_CACHE_STATS["hits"] += 1
        prof["hits"] = int(prof.get("hits", 0)) + 1
        return cached

    with _profile_timer("build PIE Teff grid"):
        logt = np.linspace(lo, hi, int(n_grid), dtype=float)
        teffs = np.power(10.0, logt)
        requested = (solver or "python").lower()
        if requested not in {"python", "cpp", "auto"}:
            requested = "python"
        used_cpp_grid = False
        if requested in {"cpp", "auto"}:
            try:
                with _profile_timer("build PIE Teff grid cpp kernel"):
                    fo_list, fhe_list = pie.eval_ohe_teff_grid_cpp(
                        [float(t) for t in teffs],
                        te=float(te), ne=float(ne), logu=float(logu),
                        atomic_data_root=atomic_data_root, pie_cpp_lib=pie_cpp_lib,
                    )
                fo = np.asarray(fo_list, dtype=float)
                fhe = np.asarray(fhe_list, dtype=float)
                _PIE_BACKEND_USED["effective"] = "cpp"
                used_cpp_grid = True
            except Exception:
                if requested == "cpp":
                    raise
                _PIE_BACKEND_USED["cpp_fallbacks"] = int(_PIE_BACKEND_USED.get("cpp_fallbacks", 0)) + 1
                if _PIE_BACKEND_USED.get("effective") != "cpp":
                    _PIE_BACKEND_USED["effective"] = "python"
                used_cpp_grid = False
        if not used_cpp_grid:
            with _profile_timer("build PIE Teff grid python kernel"):
                fo = np.array([
                    _pie_fraction("O III", te=te, ne=ne, teff=float(t), logu=logu, atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib)
                    for t in teffs
                ], dtype=float)
                fhe = np.array([
                    _pie_fraction("He III", te=te, ne=ne, teff=float(t), logu=logu, atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib)
                    for t in teffs
                ], dtype=float)
    out = (logt, fo, fhe)
    _PIE_GRID_CACHE[key] = out
    _PIE_GRID_CACHE_STATS["misses"] += 1
    prof["misses"] = int(prof.get("misses", 0)) + 1
    return out


def _fit_pie_proxy_scales(args, lines, cond, wanted) -> tuple[float, float, int, int, float, float, float]:
    """Calibrate flux-proxy scale factors from DM90-anchored temperatures.

    The proxy model intentionally ignores ionic abundances.  It approximates
    the observable flux ratios as

        [O III]5007/Hbeta ~= A_O3 * f(O++)_PIE
        He II4686/Hbeta   ~= A_He2 * f(He++)_PIE

    where the proportionality constants absorb abundance, geometry, and
    emissivity effects.  A single global He II scale is too crude for the
    high-He II objects, so v0.3.69 can optionally use a log-linear He II scale
    calibration, log10(A_He2)=c+d log10(HeII/Hbeta), while still using only the
    observed flux ratios as inputs.
    """
    a = float(args.flux_logu_a)
    b = float(args.flux_logu_b)
    o_scales = []
    he_scales = []
    he_scale_points = []
    for name in _iter_objects(lines, include_zero_heii=args.include_zero_heii):
        with _profile_timer("solve benchmark row"):
            if wanted and name not in wanted:
                continue
        d = lines[name]
        cnd = cond.get(name, {})
        te = cnd.get("te", args.te_default)
        ne = cnd.get("ne", args.ne_default)
        oiii_hb = float(d["oiii_5007"]) / 100.0
        if oiii_hb <= 0.0:
            continue
        heii_hb = float(d.get("heii_4686", 0.0)) / 100.0
        heii_fit_hb = heii_hb if heii_hb >= float(args.proxy_heii_detection_limit) else 0.0
        dm_ec = diagnostics.calc_ec(hbeta=100.0, oiii_5007=d["oiii_5007"], heii_4686=float(d.get("heii_4686", 0.0)), method="DM90")
        dm_teff = diagnostics.calc_teff(ec=dm_ec, method="DM90")
        logu = _flux_proxy_logu(args, oiii_hb=oiii_hb, heii_hb=heii_fit_hb)
        f_o2 = _pie_fraction("O III", te=te, ne=ne, teff=dm_teff, logu=logu, atomic_data_root=args.atomic_data_root, solver=args.solver, pie_cpp_lib=args.pie_cpp_lib)
        if math.isfinite(f_o2) and f_o2 > 1.0e-12:
            o_scales.append(oiii_hb / f_o2)
        if heii_fit_hb > 0.0:
            f_he2 = _pie_fraction("He III", te=te, ne=ne, teff=dm_teff, logu=logu, atomic_data_root=args.atomic_data_root, solver=args.solver, pie_cpp_lib=args.pie_cpp_lib)
            if math.isfinite(f_he2) and f_he2 > 1.0e-12:
                scale = heii_fit_hb / f_he2
                he_scales.append(scale)
                if scale > 0.0:
                    he_scale_points.append((math.log10(heii_fit_hb), math.log10(scale)))
    def med(vals, default):
        vals = sorted(v for v in vals if math.isfinite(v) and v > 0.0)
        if not vals:
            return default
        return vals[len(vals)//2]
    he_med = med(he_scales, 1.0)
    he_c = math.log10(he_med) if he_med > 0 else 0.0
    he_d = 0.0
    he_rms = math.nan
    if len(he_scale_points) >= 3:
        xs = [x for x, _y in he_scale_points]
        ys = [y for _x, y in he_scale_points]
        xb = sum(xs)/len(xs); yb = sum(ys)/len(ys)
        den = sum((x-xb)**2 for x in xs)
        if den > 0.0:
            he_d = sum((x-xb)*(y-yb) for x,y in he_scale_points)/den
            he_c = yb - he_d*xb
            he_rms = math.sqrt(sum((y-(he_c+he_d*x))**2 for x,y in he_scale_points)/max(1,len(he_scale_points)-2))
    return med(o_scales, 10.0), he_med, len(o_scales), len(he_scales), float(he_c), float(he_d), float(he_rms)


def _heii_proxy_scale(heii_hb: float, *, median_scale: float, c: float, d: float, mode: str) -> float:
    """Return the He II flux-proxy scale for the requested calibration mode."""
    if heii_hb > 0.0 and mode == "logfit" and math.isfinite(c) and math.isfinite(d):
        return 10.0 ** (c + d * math.log10(heii_hb))
    return median_scale




def _apply_proxy_scales(
    fo_grid: np.ndarray,
    fhe_grid: np.ndarray,
    *,
    scale_o3: float,
    scale_he2: float,
    solver: str,
    pie_cpp_lib: str | Path | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Apply proxy scales, using optional C++ vector helper when requested."""
    requested = (solver or "python").lower()
    if requested in {"cpp", "auto"}:
        try:
            o_list, h_list = pie.eval_teff_logu_proxy_many_cpp(
                [float(x) for x in fo_grid],
                [float(x) for x in fhe_grid],
                scale_o3=float(scale_o3),
                scale_he2=float(scale_he2),
                pie_cpp_lib=pie_cpp_lib,
            )
            if requested == "cpp" or _PIE_BACKEND_USED.get("effective") == "cpp":
                _PIE_BACKEND_USED["effective"] = "cpp"
            return np.asarray(o_list, dtype=float), np.asarray(h_list, dtype=float)
        except Exception:
            if requested == "cpp":
                raise
            _PIE_BACKEND_USED["cpp_fallbacks"] = int(_PIE_BACKEND_USED.get("cpp_fallbacks", 0)) + 1
            if _PIE_BACKEND_USED.get("effective") != "cpp":
                _PIE_BACKEND_USED["effective"] = "python"
    return scale_o3 * fo_grid, scale_he2 * fhe_grid




def _interpolate_logt_crossing(x0: float, y0: float, x1: float, y1: float) -> float:
    """Linearly interpolate a residual crossing in log10(Teff).

    The Teff proxy residuals are smoother in log(Teff) than in Teff.  This
    helper is used by the OIII-only and HeII-only solvers so a coarse grid can
    still return a sub-grid crossing estimate without invoking a scalar root
    finder.
    """
    x0 = float(x0); x1 = float(x1); y0 = float(y0); y1 = float(y1)
    if not all(math.isfinite(v) for v in (x0, x1, y0, y1)) or y1 == y0:
        return x0 if abs(y0) <= abs(y1) else x1
    t = -y0 / (y1 - y0)
    if not math.isfinite(t):
        return x0 if abs(y0) <= abs(y1) else x1
    t = min(1.0, max(0.0, t))
    return x0 + t * (x1 - x0)


def _parabolic_minimum_logt(xm: float, ym: float, x0: float, y0: float, xp: float, yp: float) -> float:
    """Return the three-point parabolic minimum in log10(Teff).

    Used for the joint OIII+HeII proxy objective.  If the quadratic fit is
    ill-conditioned or its minimum lies outside the bracket, the central grid
    point is retained.
    """
    vals = (xm, ym, x0, y0, xp, yp)
    if not all(math.isfinite(v) for v in vals):
        return float(x0)
    try:
        coeff = np.polyfit([xm, x0, xp], [ym, y0, yp], 2)
        a = float(coeff[0]); b = float(coeff[1])
        if a <= 0.0:
            return float(x0)
        xv = -b / (2.0 * a)
        lo = min(float(xm), float(xp)); hi = max(float(xm), float(xp))
        if not math.isfinite(xv) or xv < lo or xv > hi:
            return float(x0)
        return float(xv)
    except Exception:
        return float(x0)


def _flux_proxy_logu(args, *, oiii_hb: float, heii_hb: float) -> float:
    """Return the flux-only logU closure used by the PIE proxy estimator.

    The OIII-only part is retained for objects without He II.  When He II is
    detected, v0.3.70 adds a positive hardness term so high-HeII objects are not
    forced to compensate solely by increasing Teff.  The closure still uses only
    the observed flux ratios, not table13 ionic fractions or abundances.
    """
    if oiii_hb <= 0.0:
        return math.nan
    logu = float(args.flux_logu_a) + float(args.flux_logu_b) * math.log10(float(oiii_hb))
    if heii_hb >= float(args.proxy_heii_detection_limit):
        logu += float(args.flux_logu_heii_c) * math.log10(1.0 + float(heii_hb))
    return float(logu)


def _pie_proxy_model_at_teff(
    *,
    te: float,
    ne: float,
    teff: float,
    logu: float,
    scale_o3: float,
    scale_he2: float,
    use_he: bool,
    atomic_data_root: Path,
    solver: str = "python",
    pie_cpp_lib: str | Path | None = None,
) -> tuple[float, float]:
    """Return proxy [O III]/Hbeta and He II/Hbeta at one Teff/logU point."""
    f_o = _pie_fraction("O III", te=te, ne=ne, teff=teff, logu=logu, atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib)
    ro = scale_o3 * f_o if math.isfinite(f_o) else math.nan
    if use_he:
        f_he = _pie_fraction("He III", te=te, ne=ne, teff=teff, logu=logu, atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib)
        rhe = scale_he2 * f_he if math.isfinite(f_he) else math.nan
    else:
        rhe = math.nan
    return ro, rhe


def _solve_pie_proxy_teff(
    *,
    te: float,
    ne: float,
    oiii_hb: float,
    heii_hb: float,
    logu: float,
    scale_o3: float,
    scale_he2: float,
    teff_bounds: tuple[float, float],
    atomic_data_root: Path,
    grid_size: int = 120,
    local_refine: bool = True,
    solver: str = "python",
    pie_cpp_lib: str | Path | None = None,
) -> tuple[float, bool, float, float, float]:
    """Solve Teff in the calibrated flux-proxy PIE model.

    v0.3.82 uses a cached coarse Teff grid plus optional local refinement.  The
    coarse grid is shared by the joint solver and the split-line diagnostics,
    so each row usually pays for one O++/He++ grid evaluation at the row logU
    rather than several independent scalar scans.
    """
    lo, hi = math.log10(float(teff_bounds[0])), math.log10(float(teff_bounds[1]))
    use_he = heii_hb > 0.0 and scale_he2 > 0.0
    if oiii_hb <= 0.0 or scale_o3 <= 0.0 or not math.isfinite(logu):
        return math.nan, False, math.nan, math.nan, math.nan
    log_o_obs = math.log10(oiii_hb)
    log_he_obs = math.log10(heii_hb) if use_he else math.nan

    logt_grid, fo_grid, fhe_grid = _pie_fraction_grid(
        te=te, ne=ne, logu=logu, teff_bounds=teff_bounds,
        atomic_data_root=atomic_data_root, n_grid=int(grid_size), solver=solver, pie_cpp_lib=pie_cpp_lib,
    )

    ro_grid, rhe_grid_all = _apply_proxy_scales(
        fo_grid, fhe_grid, scale_o3=scale_o3, scale_he2=scale_he2,
        solver=solver, pie_cpp_lib=pie_cpp_lib,
    )
    valid_o = np.isfinite(ro_grid) & (ro_grid > 0.0)
    if not np.any(valid_o):
        return math.nan, False, math.nan, math.nan, math.nan

    def pred(logt: float) -> tuple[float, float, float]:
        teff = 10.0 ** float(logt)
        f_o = _pie_fraction("O III", te=te, ne=ne, teff=teff, logu=logu, atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib)
        f_he = _pie_fraction("He III", te=te, ne=ne, teff=teff, logu=logu, atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib) if use_he else math.nan
        ro = scale_o3 * f_o if math.isfinite(f_o) else math.nan
        rhe = scale_he2 * f_he if use_he and math.isfinite(f_he) else math.nan
        return ro, rhe, teff

    def score(logt: float) -> float:
        ro, rhe, _ = pred(logt)
        if not math.isfinite(ro) or ro <= 0.0:
            return 1.0e12
        sc = (math.log10(ro) - log_o_obs) ** 2
        if use_he:
            if not math.isfinite(rhe) or rhe <= 0.0:
                return 1.0e12
            sc += (math.log10(rhe) - log_he_obs) ** 2
        return sc

    if not use_he:
        # OIII-only rows choose the first low-temperature crossing rather than
        # a hotter global minimum.  The crossing is found on the vectorized
        # coarse grid and optionally refined with brentq using the cached scalar
        # kernel.
        g = np.full_like(logt_grid, np.nan, dtype=float)
        g[valid_o] = np.log10(ro_grid[valid_o]) - log_o_obs
        valid_idx = np.flatnonzero(np.isfinite(g))
        if len(valid_idx) == 0:
            return math.nan, False, math.nan, math.nan, math.nan
        best_idx = valid_idx[np.nanargmin(np.abs(g[valid_idx]))]
        root_x = None
        for i0, i1 in zip(valid_idx[:-1], valid_idx[1:]):
            g0 = float(g[i0]); g1 = float(g[i1])
            if g0 == 0.0:
                root_x = float(logt_grid[i0]); break
            if g0 * g1 <= 0.0:
                if bool(local_refine):
                    def gg(x: float) -> float:
                        ro, _rhe, _teff = pred(x)
                        if not math.isfinite(ro) or ro <= 0.0:
                            return math.nan
                        return math.log10(ro) - log_o_obs
                    try:
                        from scipy.optimize import brentq
                        root_x = float(brentq(gg, float(logt_grid[i0]), float(logt_grid[i1]), xtol=2e-4, rtol=2e-4, maxiter=80))
                    except Exception:
                        root_x = _interpolate_logt_crossing(float(logt_grid[i0]), g0, float(logt_grid[i1]), g1)
                else:
                    root_x = _interpolate_logt_crossing(float(logt_grid[i0]), g0, float(logt_grid[i1]), g1)
                break
        best_x = root_x if root_x is not None else float(logt_grid[best_idx])
        best_score = score(best_x)
        ro, rhe, teff = pred(best_x)
        ok = math.isfinite(best_score) and best_score <= 2.5e-3
        return teff, bool(ok), best_score, ro, rhe

    rhe_grid = scale_he2 * fhe_grid
    valid_he = np.isfinite(rhe_grid) & (rhe_grid > 0.0)
    valid = valid_o & valid_he
    if not np.any(valid):
        return math.nan, False, math.nan, math.nan, math.nan
    residual = np.full_like(logt_grid, np.inf, dtype=float)
    residual[valid] = (np.log10(ro_grid[valid]) - log_o_obs) ** 2 + (np.log10(rhe_grid[valid]) - log_he_obs) ** 2
    best_idx = int(np.nanargmin(residual))
    best_score = float(residual[best_idx])
    best_x = float(logt_grid[best_idx])

    # v0.3.89: with local refinement disabled by default, use a cheap
    # three-point parabolic interpolation in log10(Teff) around the coarse-grid
    # minimum.  This gives sub-grid Teff estimates without invoking scipy.
    if not bool(local_refine) and 0 < best_idx < (len(logt_grid) - 1):
        px = _parabolic_minimum_logt(
            float(logt_grid[best_idx - 1]), float(residual[best_idx - 1]),
            float(logt_grid[best_idx]), float(residual[best_idx]),
            float(logt_grid[best_idx + 1]), float(residual[best_idx + 1]),
        )
        pscore = score(px)
        if math.isfinite(pscore) and pscore <= best_score:
            best_x = float(px)
            best_score = float(pscore)

    # v0.3.84: local scalar refinement is optional and is skipped when the
    # coarse-grid minimum is on a Teff bound.  Bound minima are typically
    # capped/no-solution cases, so refining them only wastes time.
    if bool(local_refine) and 0 < best_idx < (len(logt_grid) - 1):
        with _profile_timer("local scalar refinement"):
            try:
                from scipy.optimize import minimize_scalar
                step = float((hi - lo) / max(1, len(logt_grid) - 1))
                a = max(lo, best_x - 2.5 * step)
                b = min(hi, best_x + 2.5 * step)
                opt = minimize_scalar(score, bounds=(a, b), method="bounded", options={"xatol": 2e-4})
                if opt.success and float(opt.fun) <= best_score:
                    best_score, best_x = float(opt.fun), float(opt.x)
            except Exception:
                pass
    ro, rhe, teff = pred(best_x)
    ok = math.isfinite(best_score) and best_score <= 2.5e-3
    return teff, bool(ok), best_score, ro, rhe




def _solve_heii_only_proxy_teff(
    *,
    te: float,
    ne: float,
    heii_hb: float,
    logu: float,
    scale_he2: float,
    teff_bounds: tuple[float, float],
    atomic_data_root: Path,
    grid_size: int = 120,
    local_refine: bool = True,
    solver: str = "python",
    pie_cpp_lib: str | Path | None = None,
) -> tuple[float, bool, float, float]:
    """Solve Teff from He II alone at fixed logU using the cached Teff grid."""
    if heii_hb <= 0.0 or scale_he2 <= 0.0 or not math.isfinite(logu):
        return math.nan, False, math.nan, math.nan
    lo, hi = math.log10(float(teff_bounds[0])), math.log10(float(teff_bounds[1]))
    log_obs = math.log10(float(heii_hb))
    logt_grid, _fo_grid, fhe_grid = _pie_fraction_grid(
        te=te, ne=ne, logu=logu, teff_bounds=teff_bounds,
        atomic_data_root=atomic_data_root, n_grid=int(grid_size), solver=solver, pie_cpp_lib=pie_cpp_lib,
    )
    _ro_unused, rhe_grid = _apply_proxy_scales(
        np.zeros_like(fhe_grid), fhe_grid, scale_o3=0.0, scale_he2=scale_he2,
        solver=solver, pie_cpp_lib=pie_cpp_lib,
    )
    valid = np.isfinite(rhe_grid) & (rhe_grid > 0.0)
    if not np.any(valid):
        return math.nan, False, math.nan, math.nan
    g_grid = np.full_like(logt_grid, np.nan, dtype=float)
    g_grid[valid] = np.log10(rhe_grid[valid]) - log_obs
    valid_idx = np.flatnonzero(np.isfinite(g_grid))
    if len(valid_idx) == 0:
        return math.nan, False, math.nan, math.nan

    def pred(logt: float) -> tuple[float, float]:
        teff = 10.0 ** float(logt)
        f_he = _pie_fraction("He III", te=te, ne=ne, teff=teff, logu=logu, atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib)
        rhe = scale_he2 * f_he if math.isfinite(f_he) else math.nan
        return rhe, teff

    def g(logt: float) -> float:
        rhe, _teff = pred(logt)
        if not math.isfinite(rhe) or rhe <= 0.0:
            return math.nan
        return math.log10(rhe) - log_obs

    root_x = None
    for i0, i1 in zip(valid_idx[:-1], valid_idx[1:]):
        y0 = float(g_grid[i0]); y1 = float(g_grid[i1])
        if y0 == 0.0:
            root_x = float(logt_grid[i0]); break
        if y0 * y1 <= 0.0:
            if bool(local_refine):
                try:
                    from scipy.optimize import brentq
                    root_x = float(brentq(g, float(logt_grid[i0]), float(logt_grid[i1]), xtol=2e-4, rtol=2e-4, maxiter=80))
                except Exception:
                    root_x = _interpolate_logt_crossing(float(logt_grid[i0]), y0, float(logt_grid[i1]), y1)
            else:
                root_x = _interpolate_logt_crossing(float(logt_grid[i0]), y0, float(logt_grid[i1]), y1)
            break
    if root_x is None:
        best_idx = valid_idx[np.nanargmin(np.abs(g_grid[valid_idx]))]
        root_x = float(logt_grid[best_idx])
    rhe, teff = pred(root_x)
    gg = g(root_x)
    score = gg * gg if math.isfinite(gg) else math.inf
    ok = math.isfinite(score) and score <= 2.5e-3
    return teff, bool(ok), score, rhe



def _solve_pie_proxy_teff_twozone_low_o3(
    *,
    te: float,
    ne: float,
    oiii_hb: float,
    heii_hb: float,
    logu_low: float,
    scale_o3: float,
    scale_he2: float,
    teff_bounds: tuple[float, float],
    logu_high_bounds: tuple[float, float],
    atomic_data_root: Path,
) -> tuple[float, float, bool, float, float, float]:
    """Two-zone proxy for strong-HeII, low-OIII objects.

    The standard one-zone proxy can force very high Teff when He II is strong
    but [O III]/Hbeta is modest, as in M 3-30.  In this diagnostic branch the
    [O III] ratio is matched by a low-ionization zone with logU fixed by the
    OIII closure, while He II is matched by a separate higher-ionization zone
    whose logU is solved together with Teff.  The estimator still uses only the
    two observed flux ratios as inputs; it does not use table13 ionic fractions.
    """
    if oiii_hb <= 0.0 or heii_hb <= 0.0 or scale_o3 <= 0.0 or scale_he2 <= 0.0:
        return math.nan, math.nan, False, math.nan, math.nan, math.nan
    log_o_obs = math.log10(oiii_hb)
    log_he_obs = math.log10(heii_hb)
    logt_lo, logt_hi = math.log10(float(teff_bounds[0])), math.log10(float(teff_bounds[1]))
    u_lo, u_hi = float(logu_high_bounds[0]), float(logu_high_bounds[1])
    # The high-ionization zone should not have lower U than the OIII zone.
    u_lo = max(u_lo, float(logu_low))
    if u_lo >= u_hi:
        u_lo = float(logu_high_bounds[0])

    def pred(logt: float, logu_high: float) -> tuple[float, float, float]:
        teff = 10.0 ** float(logt)
        f_o = _pie_fraction("O III", te=te, ne=ne, teff=teff, logu=logu_low, atomic_data_root=atomic_data_root)
        f_he = _pie_fraction("He III", te=te, ne=ne, teff=teff, logu=logu_high, atomic_data_root=atomic_data_root)
        ro = scale_o3 * f_o if math.isfinite(f_o) else math.nan
        rhe = scale_he2 * f_he if math.isfinite(f_he) else math.nan
        return ro, rhe, teff

    def score(logt: float, logu_high: float) -> float:
        ro, rhe, _teff = pred(logt, logu_high)
        if not math.isfinite(ro) or ro <= 0.0 or not math.isfinite(rhe) or rhe <= 0.0:
            return 1.0e12
        s = (math.log10(ro) - log_o_obs) ** 2 + (math.log10(rhe) - log_he_obs) ** 2
        # Weak regularization: prefer the smallest high-zone separation that works.
        if math.isfinite(logu_low):
            s += 2.5e-3 * max(0.0, logu_high - logu_low) ** 2
        return s

    # Coarse 2-D search followed by local optimization if scipy is available.
    nt, nu = 70, 60
    best = (math.inf, math.nan, math.nan)
    for i in range(nt):
        lt = logt_lo + (logt_hi - logt_lo) * i / max(1, nt - 1)
        for j in range(nu):
            lu = u_lo + (u_hi - u_lo) * j / max(1, nu - 1)
            sc = score(lt, lu)
            if math.isfinite(sc) and sc < best[0]:
                best = (sc, lt, lu)
    best_score, best_logt, best_logu = best
    if not math.isfinite(best_score):
        return math.nan, math.nan, False, math.nan, math.nan, math.nan
    try:
        from scipy.optimize import minimize
        step_t = (logt_hi - logt_lo) / max(1, nt - 1)
        step_u = (u_hi - u_lo) / max(1, nu - 1)
        bounds = [
            (max(logt_lo, best_logt - 3.0 * step_t), min(logt_hi, best_logt + 3.0 * step_t)),
            (max(u_lo, best_logu - 3.0 * step_u), min(u_hi, best_logu + 3.0 * step_u)),
        ]
        opt = minimize(lambda x: score(float(x[0]), float(x[1])), x0=[best_logt, best_logu], bounds=bounds, method="Nelder-Mead")
        if opt.success and float(opt.fun) <= best_score:
            best_score, best_logt, best_logu = float(opt.fun), float(opt.x[0]), float(opt.x[1])
    except Exception:
        pass
    ro, rhe, teff = pred(best_logt, best_logu)
    ok = math.isfinite(best_score) and best_score <= 2.5e-3
    return teff, float(best_logu), bool(ok), best_score, ro, rhe



def _solve_pie_proxy_teff_twozone_weighted_on_fail(
    *,
    te: float,
    ne: float,
    oiii_hb: float,
    heii_hb: float,
    logu_low: float,
    scale_o3: float,
    scale_he2: float,
    teff_bounds: tuple[float, float],
    atomic_data_root: Path,
    max_nfev: int = 120,
) -> tuple[float, float, float, bool, float, float, float]:
    """Weighted two-zone flux proxy used when the one-zone proxy fails.

    The low/intermediate zone has logU fixed by the monotonic OIII closure.
    The fallback solves only

        Teff, logU_high, weight_high

    with bounds

        teff_bounds[0] <= Teff <= teff_bounds[1]
        logU_low <= logU_high <= 0
        0 <= weight_high <= 1

    and models the observed flux ratios as Hbeta-weighted sums of two PIE
    zones.  This keeps the estimator flux-ratio based and avoids the slow,
    unconstrained two-zone experiments used in earlier test versions.

    The fallback is accepted by the benchmark only when it gives an actual
    two-ratio match.  Approximate low-temperature local minima are intentionally
    rejected because they are misleading for M 3-30-like cases.
    """
    if oiii_hb <= 0.0 or heii_hb <= 0.0 or scale_o3 <= 0.0 or scale_he2 <= 0.0:
        return math.nan, math.nan, math.nan, False, math.nan, math.nan, math.nan
    if not math.isfinite(logu_low):
        return math.nan, math.nan, math.nan, False, math.nan, math.nan, math.nan

    log_o_obs = math.log10(float(oiii_hb))
    log_he_obs = math.log10(float(heii_hb))
    logt_lo = math.log10(float(teff_bounds[0]))
    logt_hi = math.log10(float(teff_bounds[1]))
    u_lo = float(logu_low)
    u_hi = 0.0
    if u_lo >= u_hi:
        return math.nan, math.nan, math.nan, False, math.nan, math.nan, math.nan

    # Small per-call cache: optimization repeatedly evaluates nearby points.
    cache: dict[tuple[str, float, float], float] = {}

    def frac(ion: str, logt: float, logu: float) -> float:
        key = (ion, round(float(logt), 5), round(float(logu), 5))
        if key in cache:
            return cache[key]
        val = _pie_fraction(ion, te=te, ne=ne, teff=10.0 ** float(logt), logu=float(logu), atomic_data_root=atomic_data_root)
        cache[key] = val
        return val

    def pred_from_x(x) -> tuple[float, float, float, float, float]:
        logt = float(x[0])
        logu_high = float(x[1])
        w = float(x[2])
        w = min(1.0, max(0.0, w))
        f_o_low = frac("O III", logt, u_lo)
        f_o_high = frac("O III", logt, logu_high)
        f_he_low = frac("He III", logt, u_lo)
        f_he_high = frac("He III", logt, logu_high)
        if not all(math.isfinite(v) for v in (f_o_low, f_o_high, f_he_low, f_he_high)):
            return math.nan, math.nan, 10.0 ** logt, logu_high, w
        ro = scale_o3 * ((1.0 - w) * f_o_low + w * f_o_high)
        rhe = scale_he2 * ((1.0 - w) * f_he_low + w * f_he_high)
        return ro, rhe, 10.0 ** logt, logu_high, w

    def residuals(x) -> list[float]:
        ro, rhe, _teff, logu_high, w = pred_from_x(x)
        if not math.isfinite(ro) or ro <= 0.0 or not math.isfinite(rhe) or rhe <= 0.0:
            return [1.0e3, 1.0e3, 1.0, 1.0]
        res = [
            math.log10(ro) - log_o_obs,
            math.log10(rhe) - log_he_obs,
        ]
        # Mild regularization to keep the fallback stable, not dominant.
        # Prefer a modest high-zone contribution and avoid unnecessarily high U.
        res.append(0.06 * w)
        res.append(0.03 * max(0.0, logu_high - u_lo))
        return res

    # Try several deterministic starts.  This is much faster than a full 3-D grid
    # and avoids one bad local minimum dominating M 3-30-like rows.
    starts = []
    for teff0 in (70000.0, 100000.0, 150000.0, 220000.0):
        lt = min(logt_hi, max(logt_lo, math.log10(teff0)))
        for du in (0.4, 1.0, 2.0):
            lu = min(u_hi, max(u_lo, u_lo + du))
            for w in (0.15, 0.35, 0.65):
                starts.append([lt, lu, w])

    best_x = None
    best_score = math.inf
    try:
        from scipy.optimize import least_squares
        bounds = ([logt_lo, u_lo, 0.0], [logt_hi, u_hi, 1.0])
        for x0 in starts:
            opt = least_squares(
                residuals,
                x0=x0,
                bounds=bounds,
                max_nfev=int(max_nfev),
                xtol=2.0e-4,
                ftol=2.0e-4,
                gtol=2.0e-4,
            )
            score = float(sum(r * r for r in residuals(opt.x)))
            if math.isfinite(score) and score < best_score:
                best_score = score
                best_x = [float(v) for v in opt.x]
    except Exception:
        # Lightweight fallback grid, intentionally coarse.
        for lt in [logt_lo + (logt_hi - logt_lo) * i / 24 for i in range(25)]:
            for lu in [u_lo + (u_hi - u_lo) * j / 20 for j in range(21)]:
                for w in (0.1, 0.25, 0.5, 0.75):
                    x = [lt, lu, w]
                    score = float(sum(r * r for r in residuals(x)))
                    if math.isfinite(score) and score < best_score:
                        best_score = score
                        best_x = x

    if best_x is None:
        return math.nan, math.nan, math.nan, False, math.nan, math.nan, math.nan
    ro, rhe, teff, logu_high, w = pred_from_x(best_x)
    # Use the actual two fitted flux residuals for success, not the regularizers.
    fit_score = math.inf
    if math.isfinite(ro) and ro > 0.0 and math.isfinite(rhe) and rhe > 0.0:
        fit_score = (math.log10(ro) - log_o_obs) ** 2 + (math.log10(rhe) - log_he_obs) ** 2
    ok = bool(math.isfinite(fit_score) and fit_score <= 2.5e-3)
    return float(teff), float(logu_high), float(w), ok, float(fit_score), float(ro), float(rhe)


def _prebuild_pie_proxy_grids(args, lines, cond, wanted) -> None:
    """Optionally prebuild Teff grids for benchmark-wide profiling.

    v0.3.86 disables benchmark-wide prebuilding by default.  This avoids a long
    pause before the first row is printed and matches the API/single-object use
    case, where only the grid for the current object should be built lazily.
    Enable --prebuild-pie-grids only when profiling whole-benchmark grid reuse.
    """
    if getattr(args, "estimator_mode", "pie-proxy") != "pie-proxy":
        return
    if not bool(getattr(args, "prebuild_pie_grids", False)):
        return
    keys: dict[tuple[float, float, float], tuple[float, float, float]] = {}
    digits = max(2, int(getattr(args, "pie_cache_digits", 3)))
    for name in _iter_objects(lines, include_zero_heii=args.include_zero_heii):
        if wanted and name not in wanted:
            continue
        row_t0 = time.perf_counter()
        d = lines[name]
        c = cond.get(name, {})
        te = float(c.get("te", args.te_default))
        ne = float(c.get("ne", args.ne_default))
        oiii_hb = float(d["oiii_5007"]) / 100.0
        if not math.isfinite(oiii_hb) or oiii_hb <= 0.0:
            continue
        heii_hb = float(d.get("heii_4686", 0.0)) / 100.0
        heii_fit_hb = heii_hb if heii_hb >= float(args.proxy_heii_detection_limit) else 0.0
        logu = _flux_proxy_logu(args, oiii_hb=oiii_hb, heii_hb=heii_fit_hb)
        if not math.isfinite(logu):
            continue
        key = (round(te, max(0, digits - 1)), round(ne, max(0, digits - 1)), round(float(logu), digits))
        keys[key] = (te, ne, float(logu))
    with _profile_timer("prebuild grouped PIE grids"):
        for te, ne, logu in keys.values():
            _pie_fraction_grid(
                te=te, ne=ne, logu=logu,
                teff_bounds=(30000.0, float(args.proxy_teff_max)),
                atomic_data_root=args.atomic_data_root,
                n_grid=int(args.proxy_grid_size),
                solver=args.solver,
                pie_cpp_lib=args.pie_cpp_lib,
            )

def _print_pie_proxy_benchmark(args, lines, cond, abund, wanted):
    """Print a flux-only, PIE-derived proxy Teff benchmark."""
    a = float(args.flux_logu_a)
    b = float(args.flux_logu_b)
    with _profile_timer("calibrate proxy scales"):
        scale_o3, scale_he2_median, n_o, n_he, he_c, he_d, he_rms = _fit_pie_proxy_scales(args, lines, cond, wanted)
    _prebuild_pie_proxy_grids(args, lines, cond, wanted)
    rows = []
    print("ApJS 257, 58 PIE-derived flux-proxy Teff/logU benchmark")
    print("------------------------------------------------")
    if args.show_twozone_details:
        print("columns: object, HeII/Hb, OIII/Hb, DM90_Teff, PIE_Teff, PIE/DM90, logU, logU_high, weight_high, Teff_O3, Teff_HeII, OIII_model, HeII_model, success, status")
    else:
        print("columns: object, HeII/Hb, OIII/Hb, DM90_Teff, PIE_Teff, PIE/DM90, logU, Teff_O3, Teff_HeII, OIII_model, HeII_model, success, status")
    print("note: default PIE-derived mode uses only [O III]5007/Hbeta and He II4686/Hbeta as estimator inputs.")
    print("note: table13 ionic abundances and ionic fractions are not used in this default estimator.")
    print(f"note: monotonic OIII logU closure uses logU = a + b log10([O III]5007/Hbeta), a={a:.5g}, b={b:.5g} for HeII=0.")
    print(f"note: weak He II detections with HeII/Hbeta < {args.proxy_heii_detection_limit:.5g} are treated as OIII-only in the default proxy; this avoids over-weighting marginal He II lines.")
    print(f"note: for HeII detections above that limit, logU adds + c log10(1+HeII/Hbeta), c={args.flux_logu_heii_c:.5g}.")
    print(f"note: proxy Teff upper bound is {args.proxy_teff_max:.0f} K; hotter minima are marked approximate/capped rather than accepted as physical fits.")
    if args.proxy_strong_heii_twozone:
        print(f"note: experimental strong-HeII/low-OIII two-zone proxy is enabled for HeII/Hbeta >= {args.proxy_strong_heii_limit:.5g} and [O III]/Hbeta <= {args.proxy_low_oiii_strong_heii_limit:.5g}; it is slow and diagnostic only.")
    else:
        if args.proxy_twozone_on_fail:
            print("note: --proxy-twozone-on-fail is available as a strict diagnostic fallback for capped HeII rows; two-zone details are hidden unless --show-twozone-details is set.")
        if args.proxy_split_on_fail:
            print(f"note: HeII rows get split-line diagnostics: Teff_O3 from [O III] alone and Teff_HeII from He II alone. These diagnostics do not replace the joint PIE_Teff/logU.")
            if args.proxy_early_split_shortcut:
                print(f"note: strong-HeII/modest-OIII rows can use an early split-line shortcut when Teff_HeII reaches the cap and differs from Teff_O3 by >= {args.proxy_early_split_dex:.3g} dex; this avoids slow impossible one-zone fits such as M 3-30.")
    print(f"note: proxy scales calibrated from the benchmark sample: OIII_scale={scale_o3:.5g} (n={n_o}), HeII_scale_median={scale_he2_median:.5g} (n={n_he}).")
    if args.proxy_local_refine:
        print("note: local scalar refinement is enabled after the coarse Teff grid; capped/bound-grid minima skip refinement automatically.")
    else:
        print("note: coarse Teff grid uses interpolation by default: one-line diagnostics interpolate residual crossings and joint fits use a 3-point parabolic minimum in log Teff.")
        print("note: local scalar refinement is disabled by default; use --proxy-local-refine for slower local polishing near grid minima.")
    if args.prebuild_pie_grids:
        print("note: --prebuild-pie-grids is enabled, so benchmark grids are built before rows are printed.")
    else:
        print("note: PIE Teff grids are built lazily per object/API call; use --prebuild-pie-grids only for whole-benchmark profiling.")
    print(f"note: PIE proxy backend requested by --solver is {args.solver!r}; use --timing to see effective backend and fallback counts.")
    if args.proxy_heii_scale_mode == "logfit":
        print(f"note: He II proxy scale uses log10(A_He2)=c+d log10(HeII/Hbeta), c={he_c:.5g}, d={he_d:.5g}, rms={he_rms:.3g}; this reduces bias in high-HeII objects such as M 3-30.")
    for name in _iter_objects(lines, include_zero_heii=args.include_zero_heii):
        if wanted and name not in wanted:
            continue
        row_t0 = time.perf_counter()
        d = lines[name]
        c = cond.get(name, {})
        te = c.get("te", args.te_default)
        ne = c.get("ne", args.ne_default)
        oiii_hb = float(d["oiii_5007"]) / 100.0
        heii_hb = float(d.get("heii_4686", 0.0)) / 100.0
        heii_fit_hb = heii_hb if heii_hb >= float(args.proxy_heii_detection_limit) else 0.0
        dm_ec = diagnostics.calc_ec(hbeta=100.0, oiii_5007=d["oiii_5007"], heii_4686=float(d.get("heii_4686", 0.0)), method="DM90")
        dm_teff = diagnostics.calc_teff(ec=dm_ec, method="DM90")
        logu = _flux_proxy_logu(args, oiii_hb=oiii_hb, heii_hb=heii_fit_hb)
        scale_he2 = _heii_proxy_scale(heii_fit_hb, median_scale=scale_he2_median, c=he_c, d=he_d, mode=args.proxy_heii_scale_mode)
        logu_high = math.nan
        weight_high = math.nan
        teff_o3_only = math.nan
        teff_heii_only = math.nan
        o3_ok = False
        he_ok = False
        early_split_shortcut = False

        # v0.3.90: for strong-HeII/modest-OIII cases such as M 3-30, compute
        # the split-line diagnostics before the joint solve.  If [O III] alone
        # prefers a much cooler Teff while He II alone hits the Teff cap, the
        # one-zone joint solve is known to be inconsistent.  In that case skip
        # the joint/fallback attempt and report the split-line tension directly.
        if (
            bool(args.proxy_early_split_shortcut)
            and bool(args.proxy_split_on_fail)
            and heii_fit_hb > 0.0
            and heii_fit_hb >= float(args.proxy_strong_heii_limit)
            and oiii_hb <= float(args.proxy_low_oiii_strong_heii_limit)
        ):
            teff_o3_only, o3_ok, _o3_score, _ro_o3, _ = _solve_pie_proxy_teff(
                te=te, ne=ne, oiii_hb=oiii_hb, heii_hb=0.0, logu=logu,
                scale_o3=scale_o3, scale_he2=scale_he2, teff_bounds=(30000.0, float(args.proxy_teff_max)),
                atomic_data_root=args.atomic_data_root,
                grid_size=int(args.proxy_grid_size), local_refine=bool(args.proxy_local_refine),
                solver=args.solver, pie_cpp_lib=args.pie_cpp_lib,
            )
            teff_heii_only, he_ok, _he_score, _rhe_he = _solve_heii_only_proxy_teff(
                te=te, ne=ne, heii_hb=heii_fit_hb, logu=logu,
                scale_he2=scale_he2, teff_bounds=(30000.0, float(args.proxy_teff_max)),
                atomic_data_root=args.atomic_data_root,
                grid_size=int(args.proxy_grid_size), local_refine=bool(args.proxy_local_refine),
                solver=args.solver, pie_cpp_lib=args.pie_cpp_lib,
            )
            if (
                math.isfinite(teff_o3_only)
                and math.isfinite(teff_heii_only)
                and teff_heii_only >= 0.995 * float(args.proxy_teff_max)
                and abs(math.log10(teff_heii_only) - math.log10(teff_o3_only)) >= float(args.proxy_early_split_dex)
            ):
                early_split_shortcut = True

        if early_split_shortcut:
            pie_teff = math.nan
            ok = False
            score = math.inf
            ro, rhe = _pie_proxy_model_at_teff(
                te=te, ne=ne, teff=float(args.proxy_teff_max), logu=logu,
                scale_o3=scale_o3, scale_he2=scale_he2, use_he=True,
                atomic_data_root=args.atomic_data_root, solver=args.solver, pie_cpp_lib=args.pie_cpp_lib,
            )
            status = "pie_proxy_heii_split_shortcut_no_common_teff_no_physical_solution_below_cap"
            capped = False
        else:
            # First try the one-zone proxy.  If it fails or lands on the Teff cap,
            # optionally fall back to the requested weighted two-zone decomposition.
            pie_teff, ok, score, ro, rhe = _solve_pie_proxy_teff(
                te=te, ne=ne, oiii_hb=oiii_hb, heii_hb=heii_fit_hb, logu=logu,
                scale_o3=scale_o3, scale_he2=scale_he2, teff_bounds=(30000.0, float(args.proxy_teff_max)),
                atomic_data_root=args.atomic_data_root,
                grid_size=int(args.proxy_grid_size), local_refine=bool(args.proxy_local_refine),
                solver=args.solver, pie_cpp_lib=args.pie_cpp_lib,
            )
            onezone_capped = bool(math.isfinite(pie_teff) and pie_teff >= 0.995 * float(args.proxy_teff_max) and not ok)
            use_twozone = bool(args.proxy_twozone_on_fail) and heii_fit_hb > 0.0 and (onezone_capped or (bool(args.proxy_twozone_on_approx) and not ok))
            if use_twozone:
                tz_teff, tz_logu_high, tz_weight, tz_ok, tz_score, tz_ro, tz_rhe = _solve_pie_proxy_teff_twozone_weighted_on_fail(
                    te=te, ne=ne, oiii_hb=oiii_hb, heii_hb=heii_fit_hb, logu_low=logu,
                    scale_o3=scale_o3, scale_he2=scale_he2, teff_bounds=(30000.0, float(args.proxy_teff_max)),
                    atomic_data_root=args.atomic_data_root, max_nfev=int(args.proxy_twozone_max_nfev),
                )
                # Accept the two-zone fallback conservatively.  In the default mode
                # it is only invoked for capped/no-physical-solution one-zone rows;
                # for optional --proxy-twozone-on-approx, also require a genuine
                # improvement in the flux residual.
                accept_tz = False
                if math.isfinite(tz_teff):
                    if onezone_capped:
                        # A capped one-zone fit is not by itself enough reason to
                        # accept a low-temperature, approximate two-zone local
                        # minimum.  Accept the fallback only when the two-zone
                        # flux decomposition actually matches both flux ratios.
                        accept_tz = bool(tz_ok)
                    elif bool(args.proxy_twozone_on_approx):
                        accept_tz = bool(tz_ok and math.isfinite(tz_score) and tz_score < score)
                if accept_tz:
                    pie_teff, ok, score, ro, rhe = tz_teff, tz_ok, tz_score, tz_ro, tz_rhe
                    logu_high = tz_logu_high
                    weight_high = tz_weight
            capped = bool(math.isfinite(pie_teff) and pie_teff >= 0.995 * float(args.proxy_teff_max) and not ok)
        if not early_split_shortcut:
            if math.isfinite(logu_high):
                status = "pie_proxy_twozone_on_fail"
            elif heii_fit_hb > 0:
                status = "pie_proxy_heii"
            elif heii_hb > 0:
                status = "pie_proxy_weak_heii_as_o3_only"
            else:
                status = "pie_proxy_o3_only"

        capped = bool(math.isfinite(pie_teff) and pie_teff >= 0.995 * float(args.proxy_teff_max) and not ok)

        # Split-line diagnostics for HeII rows.  These are always diagnostic:
        # Teff_O3 is the one-zone Teff constrained by [O III] alone, and
        # Teff_HeII is the one-zone Teff constrained by He II alone, both at the
        # same flux-closure logU.  They do not replace the joint one-zone
        # PIE_Teff.  This keeps three quantities separate for HeII detections:
        #   PIE_Teff   : joint one-zone [O III] + He II solution/attempt
        #   Teff_O3    : [O III]-only one-zone diagnostic
        #   Teff_HeII  : He II-only one-zone diagnostic
        if bool(args.proxy_split_on_fail) and heii_fit_hb > 0.0 and not early_split_shortcut:
            if not math.isfinite(teff_o3_only):
                teff_o3_only, o3_ok, _o3_score, _ro_o3, _ = _solve_pie_proxy_teff(
                    te=te, ne=ne, oiii_hb=oiii_hb, heii_hb=0.0, logu=logu,
                    scale_o3=scale_o3, scale_he2=scale_he2, teff_bounds=(30000.0, float(args.proxy_teff_max)),
                    atomic_data_root=args.atomic_data_root,
                    grid_size=int(args.proxy_grid_size), local_refine=bool(args.proxy_local_refine),
                    solver=args.solver, pie_cpp_lib=args.pie_cpp_lib,
                )
            if not math.isfinite(teff_heii_only):
                teff_heii_only, he_ok, _he_score, _rhe_he = _solve_heii_only_proxy_teff(
                    te=te, ne=ne, heii_hb=heii_fit_hb, logu=logu,
                    scale_he2=scale_he2, teff_bounds=(30000.0, float(args.proxy_teff_max)),
                    atomic_data_root=args.atomic_data_root,
                    grid_size=int(args.proxy_grid_size), local_refine=bool(args.proxy_local_refine),
                    solver=args.solver, pie_cpp_lib=args.pie_cpp_lib,
                )
            if o3_ok and he_ok and math.isfinite(teff_o3_only) and math.isfinite(teff_heii_only):
                sep = abs(math.log10(teff_o3_only) - math.log10(teff_heii_only))
                if sep > float(args.proxy_split_agree_dex):
                    status += "_split_tension"
            else:
                status += "_split_incomplete"

        if capped:
            status += "_no_physical_solution_below_cap"
        elif not ok and not early_split_shortcut:
            status += "_approx"

        pie_teff_out = pie_teff
        if capped and not bool(args.show_capped_teff):
            pie_teff_out = math.nan
        ratio = pie_teff_out / dm_teff if math.isfinite(pie_teff_out) and dm_teff > 0 else math.nan
        rows.append((name, dm_teff, pie_teff_out, ratio, ok and not capped, logu, status, logu_high, weight_high))
        teff_str = f"{pie_teff_out:10.0f}" if math.isfinite(pie_teff_out) else f"{math.nan:10.0f}"
        ratio_str = f"{ratio:8.3f}" if math.isfinite(ratio) else f"{math.nan:8.3f}"
        teff_o3_str = f"{teff_o3_only:9.0f}" if math.isfinite(teff_o3_only) else f"{math.nan:9.0f}"
        teff_he_str = f"{teff_heii_only:10.0f}" if math.isfinite(teff_heii_only) else f"{math.nan:10.0f}"
        base = f"{name:13s} {heii_hb:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {teff_str} {ratio_str} {logu:7.3f} "
        if args.show_twozone_details:
            base += f"{logu_high if math.isfinite(logu_high) else math.nan:9.3f} {weight_high if math.isfinite(weight_high) else math.nan:11.3f} "
        print(base + f"{teff_o3_str} {teff_he_str} {ro:10.4g} {rhe if math.isfinite(rhe) else math.nan:10.4g} {str(ok and not capped):>5s} {status}")
        if bool(getattr(args, "profile_row_timing", False)):
            _ROW_TIMINGS.append((name, time.perf_counter() - row_t0))
        if args.limit is not None and len(rows) >= args.limit:
            break
    print()
    print(f"objects solved       : {len(rows)}")
    print(f"successful PIE proxy : {sum(1 for r in rows if r[4])}")
    vals = sorted(r[3] for r in rows if math.isfinite(r[3]) and r[4])
    if vals:
        print(f"median PIE/DM90 among successful proxy fits: {vals[len(vals)//2]:.3f}")
    print("note: this is a calibrated flux-proxy PIE estimator. Use --estimator-mode abundance-pie for the abundance-dependent physical diagnostic, or --estimator-mode flux-ratio for the pure DM90 formula.")

def _print_flux_ratio_only_benchmark(args, lines, cond, abund, wanted):
    """Print the default flux-ratio-only Teff--logU estimator table.

    This mode intentionally does not use ionic abundances or ionic fractions in
    the reported Teff estimate.  Teff is the DM90 flux-ratio value.  The logU
    value is an empirical closure useful for plotting/diagnostic comparison,
    not an independently constrained PIE solution.
    """
    a = float(args.flux_logu_a)
    b = float(args.flux_logu_b)
    rows = []
    print("ApJS 257, 58 flux-ratio Teff/logU benchmark")
    print("------------------------------------------------")
    print("columns: object, HeII/Hb, OIII/Hb, Teff_flux, Teff/DM90, logU, status")
    print("note: default flux-ratio mode ignores table13 abundances and ionic fractions.")
    print("note: Teff_flux is computed only from [O III]5007/Hbeta and He II4686/Hbeta using the DM90 excitation formula.")
    print(f"note: monotonic logU closure uses logU = a + b log10([O III]5007/Hbeta), a={a:.5g}, b={b:.5g}; this is a diagnostic closure, not an independent PIE solution.")
    for name in _iter_objects(lines, include_zero_heii=args.include_zero_heii):
        if wanted and name not in wanted:
            continue
        row_t0 = time.perf_counter()
        d = lines[name]
        oiii_hb = float(d["oiii_5007"]) / 100.0
        heii_hb = float(d.get("heii_4686", 0.0)) / 100.0
        dm_ec = diagnostics.calc_ec(hbeta=100.0, oiii_5007=d["oiii_5007"], heii_4686=float(d.get("heii_4686", 0.0)), method="DM90")
        teff = diagnostics.calc_teff(ec=dm_ec, method="DM90")
        logu = a + b * math.log10(oiii_hb) if oiii_hb > 0.0 else math.nan
        status = "flux_ratio_dm90_heii" if heii_hb > 0.0 else "flux_ratio_dm90_o3_only"
        rows.append((name, teff, 1.0, True, logu, status))
        print(f"{name:13s} {heii_hb:8.4g} {oiii_hb:8.4g} {teff:10.0f} {1.0:8.3f} {logu:7.3f} {status}")
        if args.limit is not None and len(rows) >= args.limit:
            break
    print()
    print(f"objects solved       : {len(rows)}")
    print(f"successful estimates : {sum(1 for r in rows if r[3])}")
    if rows:
        print("median Teff_flux/DM90: 1.000")
    print("note: use --estimator-mode abundance-pie to run the older abundance-dependent PIE diagnostic table.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table4", type=Path, help="Danehkar (2021) table4.dat line intensities")
    parser.add_argument("table6", type=Path, help="Danehkar (2021) table6.dat Te/ne diagnostics")
    parser.add_argument("table13", type=Path, help="Danehkar (2021) table13.dat abundances")
    parser.add_argument("--name", action="append", help="Restrict to one object name; may be given multiple times")
    parser.add_argument("--limit", type=int, default=None, help="Maximum number of objects to solve")
    parser.add_argument("--atomic-data-root", type=Path, default=ROOT / "atomic", help="PIE atomic-data root")
    parser.add_argument("--o-h-default", type=float, default=4.9e-4, help="Fallback O/H if table13 has no CEL O/H")
    parser.add_argument("--he-h-default", type=float, default=0.10, help="Fallback He/H if table13 has no ORL He/H")
    parser.add_argument(
        "--o-h-mode",
        choices=("ionic_icf", "auto", "table13", "fixed"),
        default="ionic_icf",
        help="How to choose O/H: ionic_icf from table13 O+/O++ and He classical ICF, diagnostic auto from the line ratio, table13 total CEL value, or fixed",
    )
    parser.add_argument("--o-h-fixed", type=float, default=4.9e-4, help="Fixed O/H used when --o-h-mode=fixed")
    parser.add_argument(
        "--he-h-mode",
        choices=("ionic_sum", "auto", "table13", "fixed"),
        default="ionic_sum",
        help="How to choose He/H: ionic_sum from table13 He+ + He++, diagnostic auto from the line ratio, table13 total ORL value, or fixed",
    )
    parser.add_argument("--he-h-fixed", type=float, default=0.24, help="Fixed He/H used when --he-h-mode=fixed")
    parser.add_argument("--auto-f-o2-target", type=float, default=0.60, help="Target f(O++) used to infer O/H when --o-h-mode=auto")
    parser.add_argument("--auto-f-he2-target", type=float, default=0.50, help="Target f(He++) used to infer He/H when --he-h-mode=auto")
    parser.add_argument("--te-default", type=float, default=12000.0, help="Fallback Te if table6 has no Te")
    parser.add_argument("--ne-default", type=float, default=1000.0, help="Fallback ne if table6 has no ne")
    parser.add_argument("--solver", choices=("python", "cpp", "auto"), default="auto", help="Backend for PIE Teff/logU proxy evaluations: python reference path, cpp optional ct_pie_backend/libctpie path, or auto with Python fallback")
    parser.add_argument("--pie-cpp-lib", default="auto", help="Path to optional libctpie.so for --solver=cpp/auto; default auto searches package/cwd locations")
    parser.add_argument("--n-energy", type=int, default=450, help="Photon-energy samples for each solver evaluation")
    parser.add_argument("--max-nfev", type=int, default=180, help="Maximum nonlinear solver evaluations")
    parser.add_argument("--timing", action="store_true", default=False, help="Print elapsed runtime and PIE Teff/logU evaluation-cache statistics at the end of the benchmark")
    parser.add_argument("--no-pie-eval-cache", action="store_true", default=False, help="Disable the Python cache for repeated PIE Teff/logU proxy evaluations")
    parser.add_argument("--pie-cache-digits", type=int, default=3, help="Round log10(Teff), logU, Te, and ne to this many digits in PIE evaluation/grid-cache keys. Default 3; v0.3.86 builds grids lazily by default for API/single-object speed.")
    parser.add_argument("--proxy-grid-size", type=int, default=40, help="Coarse Teff grid size for vectorized/grid flux-proxy solvers. Default 40 in v0.3.89; one-line solves interpolate residual crossings and joint solves use a 3-point parabolic interpolation in log Teff. Use 120 for the older dense grid.")
    parser.add_argument("--proxy-local-refine", dest="proxy_local_refine", action="store_true", default=False, help="Enable local scalar refinement after the coarse vectorized/grid Teff search. Disabled by default in v0.3.84 for faster benchmark runs.")
    parser.add_argument("--no-proxy-local-refine", dest="proxy_local_refine", action="store_false", help="Disable local scalar refinement after the coarse vectorized/grid Teff search. This is the default in v0.3.84.")
    parser.add_argument("--profile-timing", action="store_true", default=False, help="Print coarse profile timing by benchmark phase. Implies --timing-style output at the end.")
    parser.add_argument("--profile-by-logu", action="store_true", default=False, help="Print rounded logU/Te/ne Teff-grid cache keys, hits, and misses. Implies --timing and is useful for diagnosing duplicate grid builds.")
    parser.add_argument("--profile-row-timing", action="store_true", default=False, help="Print per-object wall time for the PIE proxy benchmark rows. Useful for diagnosing pauses on difficult rows such as M 3-30.")
    parser.add_argument("--prebuild-pie-grids", action="store_true", default=False, help="Prebuild all PIE Teff grids before printing benchmark rows. Disabled by default in v0.3.86 because API/single-object use should build only the needed row grid lazily.")
    parser.add_argument(
        "--estimator-mode",
        choices=("pie-proxy", "flux-ratio", "abundance-pie"),
        default="pie-proxy",
        help="Default pie-proxy mode fits a calibrated PIE flux-proxy model using only [O III]/Hbeta and He II/Hbeta. flux-ratio prints the pure DM90 formula. abundance-pie runs the older abundance-dependent PIE diagnostic table.",
    )
    parser.add_argument(
        "--proxy-heii-scale-mode",
        choices=("logfit", "median"),
        default="median",
        help="He II scale calibration used by --estimator-mode=pie-proxy. median reproduces the more stable v0.3.68-style behavior; logfit is a diagnostic high-HeII correction.",
    )
    parser.add_argument(
        "--flux-logu-a",
        type=float,
        default=-3.6393,
        help="Intercept a for the monotonic flux-only diagnostic closure logU = a + b log10([O III]5007/Hbeta). Default preserves logU≈-3.43 at [O III]/Hbeta≈10.",
    )
    parser.add_argument(
        "--flux-logu-b",
        type=float,
        default=0.21334,
        help="Slope b for the monotonic flux-only diagnostic closure logU = a + b log10([O III]5007/Hbeta). Default is positive so higher [O III]/Hbeta gives higher logU.",
    )
    parser.add_argument(
        "--flux-logu-heii-c",
        type=float,
        default=0.0,
        help="Optional hardness coefficient c added for strong He II detections in the PIE-proxy closure: logU += c log10(1 + HeII4686/Hbeta). Default 0 restores the more stable v0.3.68 OIII-only logU closure; try 0.3--0.6 as a diagnostic.",
    )
    parser.add_argument(
        "--proxy-strong-heii-limit",
        type=float,
        default=0.5,
        help="Strong-He II threshold for enabling the optional two-zone low-OIII proxy branch. Default 0.5 targets cases such as M 3-30 without affecting weak-HeII rows.",
    )
    parser.add_argument(
        "--proxy-low-oiii-strong-heii-limit",
        type=float,
        default=8.0,
        help="[O III]5007/Hbeta upper threshold for the strong-HeII two-zone proxy branch. Default 8.0 targets high-HeII, modest-OIII objects such as M 3-30, while leaving PB 6 and Th 2-A on the standard branch.",
    )
    parser.add_argument(
        "--proxy-strong-heii-twozone",
        action="store_true",
        default=False,
        help="Enable the experimental two-zone flux proxy for strong-HeII/low-OIII objects. Disabled by default because it is slow and did not improve M 3-30 in validation.",
    )
    parser.add_argument(
        "--no-proxy-strong-heii-twozone",
        dest="proxy_strong_heii_twozone",
        action="store_false",
        help="Disable the experimental strong-HeII/low-OIII two-zone proxy branch. This is the default.",
    )
    parser.add_argument(
        "--proxy-twozone-on-fail",
        dest="proxy_twozone_on_fail",
        action="store_true",
        default=True,
        help="When a one-zone HeII proxy fit hits the Teff cap / no-physical-solution criterion, try a bounded two-zone flux decomposition with fixed logU_low and solved Teff, logU_high, weight_high. Enabled by default. Ordinary approximate fits are not retried unless --proxy-twozone-on-approx is set.",
    )
    parser.add_argument(
        "--no-proxy-twozone-on-fail",
        dest="proxy_twozone_on_fail",
        action="store_false",
        help="Disable the automatic two-zone-on-fail fallback for HeII proxy rows.",
    )
    parser.add_argument(
        "--proxy-twozone-on-approx",
        action="store_true",
        default=False,
        help="Also try the two-zone-on-fail fallback for ordinary approximate HeII one-zone rows. Disabled by default; the default fallback is restricted to capped/no-physical-solution rows such as M 3-30.",
    )
    parser.add_argument(
        "--proxy-twozone-max-nfev",
        type=int,
        default=100,
        help="Maximum function evaluations per start for the bounded two-zone-on-fail least-squares solver.",
    )
    parser.add_argument(
        "--show-twozone-details",
        action="store_true",
        default=False,
        help="Show logU_high and weight_high columns for optional two-zone diagnostic rows. Hidden by default because the standard benchmark reports one-zone Teff/logU and split-line diagnostics.",
    )
    parser.add_argument(
        "--proxy-split-on-fail",
        action="store_true",
        default=True,
        help="For HeII proxy rows, compute separate OIII-only and HeII-only one-zone Teff diagnostics. These are reported alongside the joint PIE_Teff and do not replace it.",
    )
    parser.add_argument(
        "--no-proxy-split-on-fail",
        dest="proxy_split_on_fail",
        action="store_false",
        help="Disable split-line OIII-only/HeII-only diagnostics for HeII proxy rows.",
    )
    parser.add_argument(
        "--proxy-split-agree-dex",
        type=float,
        default=0.15,
        help="Tolerance used only to label tension between Teff_O3 and Teff_HeII diagnostics. Default 0.15 dex.",
    )
    parser.add_argument(
        "--proxy-early-split-shortcut",
        dest="proxy_early_split_shortcut",
        action="store_true",
        default=True,
        help="For strong-HeII/modest-OIII rows, compute split-line diagnostics first and skip the joint one-zone solve if Teff_HeII hits the cap while Teff_O3 is far lower. Enabled by default to avoid long impossible fits such as M 3-30.",
    )
    parser.add_argument(
        "--no-proxy-early-split-shortcut",
        dest="proxy_early_split_shortcut",
        action="store_false",
        help="Disable the strong-HeII/modest-OIII early split-line shortcut and always attempt the joint one-zone proxy fit first.",
    )
    parser.add_argument(
        "--proxy-early-split-dex",
        type=float,
        default=0.50,
        help="Minimum log10 separation between Teff_O3 and capped Teff_HeII required for the early split-line no-solution shortcut. Default 0.50 dex.",
    )
    parser.add_argument(
        "--proxy-heii-detection-limit",
        type=float,
        default=0.02,
        help="He II/Hbeta threshold for the flux-proxy estimator. Positive He II below this value is treated as a non-detection/OIII-only row. Default 0.02 helps weak lines such as Sa 3-107, NGC 6567, and NGC 6578 avoid spurious two-ratio solutions.",
    )
    parser.add_argument(
        "--proxy-teff-max",
        type=float,
        default=300000.0,
        help="Physical upper Teff bound for the default flux-proxy PIE estimator. Rows that need hotter solutions are marked capped/approximate rather than accepted as reliable physical fits.",
    )
    parser.add_argument(
        "--show-capped-teff",
        action="store_true",
        default=False,
        help="Display the numerical Teff value for capped/non-converged proxy rows. By default capped rows print PIE_Teff=nan to avoid treating the upper bound as a physical solution.",
    )
    parser.add_argument(
        "--positive-heii-mode",
        choices=("calibrated-logu", "dm90-logu", "independent-pie"),
        default="calibrated-logu",
        help="How to handle positive He II rows. The default calibrated-logu uses a DM90-calibrated logU relation and then derives PIE_Teff from [O III]/Hbeta. independent-pie runs the one-zone two-line Teff/logU solver. dm90-logu anchors Teff to the empirical DM90 value and solves logU from [O III]/Hbeta.",
    )
    zero_group = parser.add_mutually_exclusive_group()
    zero_group.add_argument(
        "--include-zero-heii",
        dest="include_zero_heii",
        action="store_true",
        default=True,
        help="Include objects with missing or zero He II 4686. This is the default; by default these rows are marked degenerate/no unique PIE_Teff unless an explicit conditional --zero-heii-mode is requested.",
    )
    zero_group.add_argument(
        "--no-include-zero-heii",
        dest="include_zero_heii",
        action="store_false",
        help="Restrict the benchmark to objects with positive He II 4686 detections.",
    )
    parser.add_argument(
        "--zero-heii-mode",
        choices=("calibrated-logu", "dm90-logu", "degenerate", "upper-limit", "fixed-logu"),
        default="calibrated-logu",
        help="How to handle missing/zero He II rows. The default calibrated-logu uses a DM90-calibrated logU relation and then derives PIE_Teff from [O III]/Hbeta. degenerate reports no unique independent PIE Teff/logU. dm90-logu anchors Teff to the empirical DM90 value and solves logU from [O III]/Hbeta; upper-limit and fixed-logu are conditional diagnostics.",
    )
    parser.add_argument(
        "--zero-heii-upper-hbeta",
        type=float,
        default=1.0e-3,
        help="He II 4686/Hbeta upper-limit target used when --zero-heii-mode=upper-limit and the tabulated He II intensity is zero.",
    )
    parser.add_argument(
        "--zero-heii-logu",
        type=float,
        default=-3.0,
        help="Fixed logU used only when --zero-heii-mode=fixed-logu.",
    )
    parser.add_argument(
        "--zero-heii-logu-min",
        type=float,
        default=-6.0,
        help="Lower logU bound used by --zero-heii-mode=dm90-logu.",
    )
    parser.add_argument(
        "--zero-heii-logu-max",
        type=float,
        default=0.0,
        help="Upper logU bound used by --zero-heii-mode=dm90-logu and the DM90 logU calibration.",
    )
    parser.add_argument(
        "--calibrated-logu-min-points",
        type=int,
        default=4,
        help="Minimum number of successful DM90-anchored logU points required to fit the calibrated relation logU = a + b log10([O III]/Hbeta).",
    )
    parser.add_argument(
        "--zero-heii-branch",
        choices=("softest", "best"),
        default="softest",
        help="Branch selector used only by --zero-heii-mode=fixed-logu: softest chooses the lowest-Teff matching branch; best chooses the global closest fit.",
    )
    args = parser.parse_args()
    start_time = time.perf_counter()
    if bool(getattr(args, "profile_timing", False)) or bool(getattr(args, "profile_by_logu", False)) or bool(getattr(args, "profile_row_timing", False)):
        args.timing = True
    _reset_profile_timers()
    _reset_pie_eval_cache(enabled=not bool(args.no_pie_eval_cache), digits=int(args.pie_cache_digits))
    _PIE_BACKEND_USED["requested"] = str(args.solver)
    _PIE_BACKEND_USED["effective"] = "python"
    _PIE_BACKEND_USED["cpp_fallbacks"] = 0

    if args.flux_logu_b < 0.0:
        print("warning: --flux-logu-b is negative; this makes logU decrease with increasing [O III]/Hbeta and is usually not recommended for the flux-proxy estimator.")
    if args.flux_logu_heii_c < 0.0:
        print("warning: --flux-logu-heii-c is negative; this makes logU decrease as He II/Hbeta increases and is usually not recommended for HeII-detected objects.")
    if args.proxy_teff_max > 350000.0:
        print("warning: --proxy-teff-max is above 350000 K; very hot proxy solutions should be treated as diagnostic rather than physical stellar Teff.")

    with _profile_timer("read input tables"):
        lines = _read_lines_table4(args.table4)
        cond = _read_conditions_table6(args.table6)
        abund = _read_abundances_table13(args.table13)
    wanted = set(args.name or [])

    if args.estimator_mode == "pie-proxy":
        _print_pie_proxy_benchmark(args, lines, cond, abund, wanted)
        _print_timing_report(args, start_time)
        return
    if args.estimator_mode == "flux-ratio":
        _print_flux_ratio_only_benchmark(args, lines, cond, abund, wanted)
        _print_timing_report(args, start_time)
        return

    print("ApJS 257, 58 abundance-dependent PIE line-ratio diagnostic benchmark")
    print("------------------------------------------------")
    print("columns: object, HeII/Hb, OIII/Hb, DM90_Teff, PIE_Teff, PIE/DM90, success, feasible, He/H, min_He/H, O/H, fO2_req, logU, status")
    print(f"abundance mode: O/H={args.o_h_mode}, He/H={args.he_h_mode}")
    if args.o_h_mode == "ionic_icf" or args.he_h_mode == "ionic_sum":
        print("note: default abundance mode uses table13 ionic abundances: He/H=He+ + He++, O/H=(O+ + O++)*(He/He+)^(2/3)")
    if args.o_h_mode == "auto" or args.he_h_mode == "auto":
        print(
            f"note: diagnostic auto abundances use target f(O++)={args.auto_f_o2_target:g}, "
            f"f(He++)={args.auto_f_he2_target:g}; inferred abundances are diagnostic, not physical abundances"
        )
    if args.o_h_mode == "fixed" or args.he_h_mode == "fixed":
        print("note: fixed abundances are sensitivity/diagnostic assumptions, not table13 object-specific abundances")
    if args.positive_heii_mode == "calibrated-logu" or args.zero_heii_mode == "calibrated-logu":
        print("note: calibrated-logu mode first anchors Teff to the DM90 formula to fit logU = a + b log10([O III]/Hbeta), then derives PIE_Teff from [O III]/Hbeta using that calibrated logU closure.")
    if args.positive_heii_mode == "dm90-logu":
        print("note: positive-HeII rows are in DM90-anchored calibration mode: PIE_Teff=DM90_Teff and logU is solved from [O III]/Hbeta. This is not an independent PIE Teff solution.")
    elif args.positive_heii_mode == "independent-pie":
        print("note: positive-HeII rows use the independent one-zone PIE two-line solver; DM90_Teff is shown only for comparison.")

    logu_cal_a = math.nan
    logu_cal_b = math.nan
    logu_cal_rms = math.nan
    logu_cal_points: list[tuple[float, float]] = []
    need_calibrated_logu = args.zero_heii_mode == "calibrated-logu" or args.positive_heii_mode == "calibrated-logu"
    if need_calibrated_logu:
        for cname in _iter_objects(lines, include_zero_heii=args.include_zero_heii):
            if wanted and cname not in wanted:
                continue
            cd = lines[cname]
            cc = cond.get(cname, {})
            ca = abund.get(cname, {})
            cte = cc.get("te", args.te_default)
            cne = cc.get("ne", args.ne_default)
            co_h, _che_h, _co_plus, _co_plusplus, _che_plus, _che_plusplus = _adopt_abundances(
                ca,
                o_h_mode=args.o_h_mode,
                he_h_mode=args.he_h_mode,
                o_h_default=args.o_h_default,
                he_h_default=args.he_h_default,
                o_h_fixed=args.o_h_fixed,
                he_h_fixed=args.he_h_fixed,
            )
            if co_h is None or co_h <= 0.0:
                continue
            coiii_hb = float(cd["oiii_5007"]) / 100.0
            if coiii_hb <= 0.0:
                continue
            cheii = float(cd.get("heii_4686", 0.0))
            c_ec = diagnostics.calc_ec(hbeta=100.0, oiii_5007=cd["oiii_5007"], heii_4686=cheii, method="DM90")
            c_dm_teff = diagnostics.calc_teff(ec=c_ec, method="DM90")
            clogu, _cf_req, cok, _cresid = _solve_logu_at_fixed_teff_from_o3(
                te=cte,
                ne=cne,
                oiii_hbeta=coiii_hb,
                o_h=float(co_h),
                teff=float(c_dm_teff),
                logu_bounds=(float(args.zero_heii_logu_min), float(args.zero_heii_logu_max)),
                atomic_data_root=args.atomic_data_root,
                n_energy=args.n_energy,
            )
            if cok and math.isfinite(clogu):
                logu_cal_points.append((math.log10(coiii_hb), float(clogu)))
        if len(logu_cal_points) >= int(args.calibrated_logu_min_points):
            logu_cal_a, logu_cal_b, logu_cal_rms = _fit_logu_o3_relation(logu_cal_points)
        print(
            f"calibrated logU relation: logU = a + b log10([O III]5007/Hbeta); "
            f"a={logu_cal_a:.5g}, b={logu_cal_b:.5g}, rms={logu_cal_rms:.4g}, n={len(logu_cal_points)}"
        )
        if not math.isfinite(logu_cal_a) or not math.isfinite(logu_cal_b):
            print("warning: calibrated-logu relation could not be fitted; rows needing it will be marked no_calibrated_logu")

    rows = []
    for name in _iter_objects(lines, include_zero_heii=args.include_zero_heii):
        if wanted and name not in wanted:
            continue
        row_t0 = time.perf_counter()
        d = lines[name]
        c = cond.get(name, {})
        a = abund.get(name, {})
        te = c.get("te", args.te_default)
        ne = c.get("ne", args.ne_default)
        o_h, he_h, o_plus, o_plusplus, he_plus, he_plusplus = _adopt_abundances(
            a,
            o_h_mode=args.o_h_mode,
            he_h_mode=args.he_h_mode,
            o_h_default=args.o_h_default,
            he_h_default=args.he_h_default,
            o_h_fixed=args.o_h_fixed,
            he_h_fixed=args.he_h_fixed,
        )
        heii = float(d.get("heii_4686", 0.0))
        dm_ec = diagnostics.calc_ec(
            hbeta=100.0,
            oiii_5007=d["oiii_5007"],
            heii_4686=heii,
            method="DM90",
        )
        dm_teff = diagnostics.calc_teff(ec=dm_ec, method="DM90")
        if heii <= 0.0:
            he_h_display = he_h if he_h is not None else a.get("he_h", args.he_h_default)
            o_h_display = o_h if o_h is not None else a.get("o_h", args.o_h_default)
            oiii_hb = float(d["oiii_5007"]) / 100.0
            if args.zero_heii_mode == "calibrated-logu":
                o2_req = _required_o2_abundance(te=te, ne=ne, oiii_hbeta=oiii_hb)
                f_req_o2 = o2_req / float(o_h_display) if float(o_h_display) > 0.0 else math.nan
                if math.isfinite(logu_cal_a) and math.isfinite(logu_cal_b) and oiii_hb > 0.0:
                    logu_cal = float(logu_cal_a + logu_cal_b * math.log10(oiii_hb))
                    pie_teff, _f_req_o2, ok_o3, _resid_o3 = _solve_o3_only_pie_fixed_logu(
                        te=te,
                        ne=ne,
                        oiii_hbeta=oiii_hb,
                        o_h=float(o_h_display),
                        logu=logu_cal,
                        teff_bounds=(30000.0, 600000.0),
                        atomic_data_root=args.atomic_data_root,
                        n_energy=args.n_energy,
                        branch="softest",
                    )
                    ratio = pie_teff / dm_teff if ok_o3 and dm_teff > 0.0 else math.nan
                    status = "o3_calibrated_logu" if ok_o3 else "o3_calibrated_logu_no_fit"
                    rows.append((name, dm_teff, pie_teff, ratio, ok_o3, True, float(he_h_display), 0.0, float(o_h_display), logu_cal, status))
                    print(
                        f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {pie_teff:10.0f} {ratio:8.3f} "
                        f"{str(ok_o3):>5s} {str(True):>5s} "
                        f"{float(he_h_display):8.4g} {0.0:9.4g} {float(o_h_display):8.4g} {f_req_o2:8.4g} {logu_cal:7.3f} {status}"
                    )
                else:
                    pie_teff = math.nan
                    ratio = math.nan
                    status = "no_calibrated_logu"
                    rows.append((name, dm_teff, pie_teff, ratio, False, True, float(he_h_display), 0.0, float(o_h_display), math.nan, status))
                    print(
                        f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {'nan':>10s} {'nan':>8s} "
                        f"{str(False):>5s} {str(True):>5s} "
                        f"{float(he_h_display):8.4g} {0.0:9.4g} {float(o_h_display):8.4g} {f_req_o2:8.4g} {'nan':>7s} {status}"
                    )
            elif args.zero_heii_mode == "degenerate":
                # Default honest behavior: no unique independent Teff/logU from
                # OIII/Hbeta alone. Keep the row in the benchmark but do not
                # report a false PIE Teff.
                o2_req = _required_o2_abundance(te=te, ne=ne, oiii_hbeta=oiii_hb)
                f_req_o2 = o2_req / float(o_h_display) if float(o_h_display) > 0.0 else math.nan
                pie_teff = math.nan
                ratio = math.nan
                status = "zero_HeII_degenerate"
                rows.append((name, dm_teff, pie_teff, ratio, False, True, float(he_h_display), 0.0, float(o_h_display), math.nan, status))
                print(
                    f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {'nan':>10s} {'nan':>8s} "
                    f"{str(False):>5s} {str(True):>5s} "
                    f"{float(he_h_display):8.4g} {0.0:9.4g} {float(o_h_display):8.4g} {f_req_o2:8.4g} {'nan':>7s} {status}"
                )
            elif args.zero_heii_mode == "dm90-logu":
                # DM90-anchored benchmark mode: use the empirical DM90 Teff as
                # the temperature closure, then solve the PIE logU that matches
                # [O III]/Hbeta.  This is a calibrated benchmark, not an
                # independent Teff prediction from OIII alone.
                logu_best, _f_req_o2, ok_o3, _resid_o3 = _solve_logu_at_fixed_teff_from_o3(
                    te=te,
                    ne=ne,
                    oiii_hbeta=oiii_hb,
                    o_h=float(o_h_display),
                    teff=float(dm_teff),
                    logu_bounds=(float(args.zero_heii_logu_min), float(args.zero_heii_logu_max)),
                    atomic_data_root=args.atomic_data_root,
                    n_energy=args.n_energy,
                )
                pie_teff = float(dm_teff) if ok_o3 else math.nan
                ratio = 1.0 if ok_o3 and dm_teff > 0.0 else math.nan
                status = "dm90_teff_solved_logu" if ok_o3 else "dm90_teff_no_logu_fit"
                rows.append((name, dm_teff, pie_teff, ratio, ok_o3, True, float(he_h_display), 0.0, float(o_h_display), float(logu_best) if math.isfinite(logu_best) else math.nan, status))
                print(
                    f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {pie_teff:10.0f} {ratio:8.3f} "
                    f"{str(ok_o3):>5s} {str(True):>5s} "
                    f"{float(he_h_display):8.4g} {0.0:9.4g} {float(o_h_display):8.4g} {_f_req_o2:8.4g} {float(logu_best) if math.isfinite(logu_best) else math.nan:7.3f} {status}"
                )
            elif args.zero_heii_mode == "upper-limit":
                # Conditional diagnostic: treat zero He II as a non-detection.
                # This supplies an assumed upper-limit target and lets logU be
                # solved by the same line-ratio solver used for positive-HeII rows.
                res0 = _solve_o3_heii_upper_limit_pie(
                    te=te,
                    ne=ne,
                    hbeta=100.0,
                    oiii_5007=d["oiii_5007"],
                    heii_upper_hbeta=args.zero_heii_upper_hbeta,
                    o_h=float(o_h_display),
                    he_h=float(he_h_display),
                    o_plus=o_plus,
                    o_plusplus=o_plusplus,
                    he_plus=he_plus,
                    he_plusplus=he_plusplus,
                    teff_guess=min(max(float(dm_teff), 30000.0), 600000.0),
                    logu_guess=-3.0,
                    teff_bounds=(30000.0, 600000.0),
                    atomic_data_root=args.atomic_data_root,
                    n_energy=args.n_energy,
                    max_nfev=args.max_nfev,
                )
                pie_teff = float(res0.teff_bb)
                ratio = pie_teff / dm_teff if res0.success and dm_teff > 0.0 else math.nan
                status = "heii_upper_limit_fit" if res0.success else "heii_upper_limit_no_exact_fit"
                rows.append((name, dm_teff, pie_teff, ratio, res0.success, res0.line_ratio_feasible_from_abundances, float(he_h_display), 0.0, float(o_h_display), float(res0.logu), status))
                print(
                    f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {pie_teff:10.0f} {ratio:8.3f} "
                    f"{str(res0.success):>5s} {str(res0.line_ratio_feasible_from_abundances):>5s} "
                    f"{float(he_h_display):8.4g} {0.0:9.4g} {float(o_h_display):8.4g} {res0.f_o2_required:8.4g} {float(res0.logu):7.3f} {status}"
                )
            else:
                # Legacy diagnostic: conditional OIII-only PIE solve at fixed logU.
                pie_teff, _f_req_o2, ok_o3, _resid_o3 = _solve_o3_only_pie_fixed_logu(
                    te=te,
                    ne=ne,
                    oiii_hbeta=oiii_hb,
                    o_h=float(o_h_display),
                    logu=float(args.zero_heii_logu),
                    teff_bounds=(30000.0, 600000.0),
                    atomic_data_root=args.atomic_data_root,
                    n_energy=args.n_energy,
                    branch=args.zero_heii_branch,
                )
                ratio = pie_teff / dm_teff if ok_o3 and dm_teff > 0.0 else math.nan
                status = "o3_only_pie_fixed_logu" if ok_o3 else "o3_only_pie_no_fit"
                rows.append((name, dm_teff, pie_teff, ratio, ok_o3, True, float(he_h_display), 0.0, float(o_h_display), float(args.zero_heii_logu), status))
                print(
                    f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {pie_teff:10.0f} {ratio:8.3f} "
                    f"{str(ok_o3):>5s} {str(True):>5s} "
                    f"{float(he_h_display):8.4g} {0.0:9.4g} {float(o_h_display):8.4g} {_f_req_o2:8.4g} {float(args.zero_heii_logu):7.3f} {status}"
                )
            if args.limit is not None and len(rows) >= args.limit:
                break
            continue
        oiii_hb = float(d["oiii_5007"]) / 100.0
        if args.positive_heii_mode == "calibrated-logu":
            o_h_display = o_h if o_h is not None else a.get("o_h", args.o_h_default)
            he_h_display = he_h if he_h is not None else a.get("he_h", args.he_h_default)
            he_h_min_required = _required_he2_abundance(te=te, ne=ne, heii_hbeta=heii / 100.0)
            f_req_o2 = math.nan
            try:
                f_req_o2 = _required_o2_abundance(te=te, ne=ne, oiii_hbeta=oiii_hb) / float(o_h_display)
            except Exception:
                pass
            feasible = bool(math.isfinite(f_req_o2) and f_req_o2 <= 1.0 and (not math.isfinite(he_h_min_required) or float(he_h_display) >= he_h_min_required))
            if math.isfinite(logu_cal_a) and math.isfinite(logu_cal_b) and oiii_hb > 0.0:
                logu_cal = float(logu_cal_a + logu_cal_b * math.log10(oiii_hb))
                pie_teff, _f_req_o2, ok_o3, _resid_o3 = _solve_o3_only_pie_fixed_logu(
                    te=te,
                    ne=ne,
                    oiii_hbeta=oiii_hb,
                    o_h=float(o_h_display),
                    logu=logu_cal,
                    teff_bounds=(30000.0, 600000.0),
                    atomic_data_root=args.atomic_data_root,
                    n_energy=args.n_energy,
                    branch="softest",
                )
                ratio = pie_teff / dm_teff if ok_o3 and dm_teff > 0.0 else math.nan
                status = "o3_calibrated_logu" if ok_o3 else "o3_calibrated_logu_no_fit"
                rows.append((name, dm_teff, pie_teff, ratio, ok_o3, feasible, float(he_h_display), float(he_h_min_required) if math.isfinite(he_h_min_required) else math.nan, float(o_h_display), logu_cal, status))
                print(
                    f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {pie_teff:10.0f} {ratio:8.3f} "
                    f"{str(ok_o3):>5s} {str(feasible):>5s} "
                    f"{float(he_h_display):8.4g} {float(he_h_min_required) if math.isfinite(he_h_min_required) else math.nan:9.4g} {float(o_h_display):8.4g} {f_req_o2:8.4g} {logu_cal:7.3f} {status}"
                )
            else:
                pie_teff = math.nan
                ratio = math.nan
                status = "no_calibrated_logu"
                rows.append((name, dm_teff, pie_teff, ratio, False, feasible, float(he_h_display), float(he_h_min_required) if math.isfinite(he_h_min_required) else math.nan, float(o_h_display), math.nan, status))
                print(
                    f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {'nan':>10s} {'nan':>8s} "
                    f"{str(False):>5s} {str(feasible):>5s} "
                    f"{float(he_h_display):8.4g} {float(he_h_min_required) if math.isfinite(he_h_min_required) else math.nan:9.4g} {float(o_h_display):8.4g} {f_req_o2:8.4g} {'nan':>7s} {status}"
                )
        elif args.positive_heii_mode == "dm90-logu":
            # DM90-anchored benchmark mode for positive-HeII rows as well:
            # use the empirical DM90 Teff as the temperature closure, then
            # solve the PIE logU required to reproduce [O III]/Hbeta. This
            # avoids mixing DM90-anchored zero-HeII rows with independent PIE
            # two-line fits in the same default benchmark table.
            o_h_display = o_h if o_h is not None else a.get("o_h", args.o_h_default)
            he_h_display = he_h if he_h is not None else a.get("he_h", args.he_h_default)
            logu_best, _f_req_o2, ok_o3, _resid_o3 = _solve_logu_at_fixed_teff_from_o3(
                te=te,
                ne=ne,
                oiii_hbeta=oiii_hb,
                o_h=float(o_h_display),
                teff=float(dm_teff),
                logu_bounds=(float(args.zero_heii_logu_min), float(args.zero_heii_logu_max)),
                atomic_data_root=args.atomic_data_root,
                n_energy=args.n_energy,
            )
            he_h_min_required = _required_he2_abundance(te=te, ne=ne, heii_hbeta=heii / 100.0)
            pie_teff = float(dm_teff) if ok_o3 else math.nan
            ratio = 1.0 if ok_o3 and dm_teff > 0.0 else math.nan
            feasible = bool(math.isfinite(_f_req_o2) and _f_req_o2 <= 1.0 and (not math.isfinite(he_h_min_required) or float(he_h_display) >= he_h_min_required))
            status = "dm90_teff_solved_logu" if ok_o3 else "dm90_teff_no_logu_fit"
            rows.append((name, dm_teff, pie_teff, ratio, ok_o3, feasible, float(he_h_display), float(he_h_min_required) if math.isfinite(he_h_min_required) else math.nan, float(o_h_display), float(logu_best) if math.isfinite(logu_best) else math.nan, status))
            print(
                f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {pie_teff:10.0f} {ratio:8.3f} "
                f"{str(ok_o3):>5s} {str(feasible):>5s} "
                f"{float(he_h_display):8.4g} {float(he_h_min_required) if math.isfinite(he_h_min_required) else math.nan:9.4g} {float(o_h_display):8.4g} {_f_req_o2:8.4g} {float(logu_best) if math.isfinite(logu_best) else math.nan:7.3f} {status}"
            )
        else:
            res = pie.solve_teff_logu_from_o3_he2_lines(
                te=te,
                ne=ne,
                hbeta=100.0,
                oiii_5007=d["oiii_5007"],
                heii_4686=heii,
                o_h=o_h,
                he_h=he_h,
                o_plus=o_plus,
                o_plusplus=o_plusplus,
                he_plus=he_plus,
                he_plusplus=he_plusplus,
                abundance_mode="auto" if (args.o_h_mode == "auto" or args.he_h_mode == "auto") else "fixed",
                auto_f_o2_target=args.auto_f_o2_target,
                auto_f_he2_target=args.auto_f_he2_target,
                sed="blackbody",
                teff_guess=min(max(float(dm_teff), 30000.0), 600000.0),
                logu_guess=-3.0,
                teff_bounds=(30000.0, 600000.0),
                atomic_data_root=args.atomic_data_root,
                n_energy=args.n_energy,
                max_nfev=args.max_nfev,
            )
            ratio = res.teff_bb / dm_teff if dm_teff > 0 else math.nan
            o_h_out = float(res.o_h) if res.o_h is not None else math.nan
            he_h_out = float(res.he_h) if res.he_h is not None else math.nan
            status = "fit" if res.success else "no_exact_fit"
            rows.append((name, dm_teff, res.teff_bb, ratio, res.success, res.line_ratio_feasible_from_abundances, he_h_out, res.he_h_min_required, o_h_out, res.logu, status))
            print(
                f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {res.teff_bb:10.0f} {ratio:8.3f} "
                f"{str(res.success):>5s} {str(res.line_ratio_feasible_from_abundances):>5s} "
                f"{he_h_out:8.4g} {res.he_h_min_required:9.4g} {o_h_out:8.4g} {res.f_o2_required:8.4g} {res.logu:7.3f} {status}"
            )
        if args.limit is not None and len(rows) >= args.limit:
            break

    if rows:
        valid = [r for r in rows if r[4]]
        feasible = [r for r in rows if r[5]]
        zero_heii_rows = [r for r in rows if len(r) > 10 and (str(r[10]).startswith("zero_HeII_") or str(r[10]).startswith("o3_only_") or str(r[10]).startswith("o3_calibrated_") or str(r[10]).startswith("heii_upper_limit_") or str(r[10]).startswith("dm90_teff_"))]
        print()
        print(f"objects solved       : {len(rows)}")
        print(f"abundance feasible   : {len(feasible)}")
        print(f"successful PIE fits  : {len(valid)}")
        if zero_heii_rows:
            print(f"zero-HeII PIE rows   : {len(zero_heii_rows)}")
            if args.zero_heii_mode == "calibrated-logu":
                print("note: calibrated-logu rows use logU = a + b log10([O III]/Hbeta), where a and b were fitted by anchoring Teff to the DM90 formula and solving logU from [O III]/Hbeta. PIE_Teff is then derived from the PIE OIII constraint at that calibrated logU.")
            elif args.zero_heii_mode == "dm90-logu":
                print("note: zero-HeII rows use a DM90-anchored PIE calibration: PIE_Teff is set to the empirical DM90 Teff, and logU is solved from [O III]/Hbeta. This is a benchmark calibration, not an independent OIII-only Teff prediction.")
            elif args.zero_heii_mode == "degenerate":
                print("note: zero-HeII rows are included by default but no single independent PIE_Teff/logU is reported; [O III]/Hbeta alone is degenerate with logU. Use --zero-heii-mode dm90-logu for the DM90-anchored calibration, or upper-limit/fixed-logu for conditional diagnostics.")
            elif args.zero_heii_mode == "upper-limit":
                print(f"note: zero-HeII rows are treated as He II non-detections with HeII/Hbeta upper-limit target={args.zero_heii_upper_hbeta:g}; Teff and logU are conditional on that assumed upper limit.")
            else:
                print(f"note: zero-HeII rows use the legacy conditional OIII-only PIE solve with fixed logU={args.zero_heii_logu:g} and branch={args.zero_heii_branch}; these Teff values are conditional on those assumptions.")
        if args.positive_heii_mode == "calibrated-logu":
            print("note: positive-HeII rows were run with the same DM90-calibrated logU closure by default. Use --positive-heii-mode independent-pie to test the fully independent two-line PIE solver.")
        elif args.positive_heii_mode == "dm90-logu":
            print("note: positive-HeII rows were run in DM90-anchored calibration mode; PIE_Teff/DM90 is expected to be 1.0 where a matching logU is found.")
        if valid:
            ratios = [r[3] for r in valid]
            print(f"median PIE/DM90 among successful fits: {sorted(ratios)[len(ratios)//2]:.3f}")
    else:
        print("no objects with [O III] 5007 were found")
    _print_timing_report(args, start_time)


if __name__ == "__main__":
    main()
