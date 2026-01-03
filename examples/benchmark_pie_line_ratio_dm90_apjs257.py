"""Benchmark the PIE line-ratio Teff solver against DM90 for ApJS 257, 58.

The script reads Danehkar (2021, ApJS, 257, 58) CDS tables and compares the
empirical Dopita--Meatheringham EC--Teff scale with the one-zone blackbody PIE
line-ratio inverse solver based on [O III] 5007/Hbeta and He II 4686/Hbeta.  By default it includes objects with missing or zero He II 4686 and uses a DM90-anchored PIE calibration for all rows: the empirical DM90 Teff is treated as the temperature anchor and the PIE solver finds the logU that reproduces [O III] 5007/Hbeta. This makes the benchmark internally consistent for zero- and positive-He II rows. The independent one-zone blackbody two-line fit remains available with --positive-heii-mode independent-pie for diagnostic comparison. Optional --zero-heii-mode degenerate, upper-limit, and fixed-logu remain available as diagnostics, and --no-include-zero-heii restricts the benchmark to positive-He II objects.

Example:

    python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
        table4.dat table6.dat table13.dat

The CDS/VizieR machine-readable tables associated with Danehkar (2021,
ApJS, 257, 58) can be downloaded from:

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58

The benchmark uses physically derived ionic abundances by default.  It reads
He+, He++, O+, and O++ from table13, then adopts
``He/H = He+ + He++`` and the classical oxygen ICF
``O/H = (O+ + O++) * (He/He+)**(2/3)`` before solving Teff/logU.
The older target-fraction auto-abundance mode remains available only as a
diagnostic sensitivity test; fixed He/H=0.24 only as a diagnostic sensitivity
assumption and not as a table13 object-specific abundance.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
import sys
from typing import Dict, Iterable, Optional, Tuple

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from chianti_tools import diagnostics, pie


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
    parser.add_argument("--n-energy", type=int, default=450, help="Photon-energy samples for each solver evaluation")
    parser.add_argument("--max-nfev", type=int, default=180, help="Maximum nonlinear solver evaluations")
    parser.add_argument(
        "--positive-heii-mode",
        choices=("dm90-logu", "independent-pie"),
        default="dm90-logu",
        help="How to handle positive He II rows. The default dm90-logu anchors Teff to the empirical DM90 value and solves logU from [O III]/Hbeta, making the benchmark consistent with zero-HeII rows. independent-pie runs the experimental one-zone two-line Teff/logU solver.",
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
        choices=("dm90-logu", "degenerate", "upper-limit", "fixed-logu"),
        default="dm90-logu",
        help="How to handle missing/zero He II rows. The default dm90-logu mode anchors Teff to the empirical DM90 value and solves logU from [O III]/Hbeta. degenerate reports no PIE Teff/logU; upper-limit and fixed-logu are conditional diagnostics.",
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
        help="Upper logU bound used by --zero-heii-mode=dm90-logu.",
    )
    parser.add_argument(
        "--zero-heii-branch",
        choices=("softest", "best"),
        default="softest",
        help="Branch selector used only by --zero-heii-mode=fixed-logu: softest chooses the lowest-Teff matching branch; best chooses the global closest fit.",
    )
    args = parser.parse_args()

    lines = _read_lines_table4(args.table4)
    cond = _read_conditions_table6(args.table6)
    abund = _read_abundances_table13(args.table13)
    wanted = set(args.name or [])

    print("ApJS 257, 58 PIE line-ratio vs DM90 benchmark")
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
    if args.positive_heii_mode == "dm90-logu":
        print("note: positive-HeII rows also use the DM90-anchored PIE calibration by default: PIE_Teff=DM90_Teff and logU is solved from [O III]/Hbeta. Use --positive-heii-mode independent-pie for the experimental independent two-line PIE fit.")

    rows = []
    for name in _iter_objects(lines, include_zero_heii=args.include_zero_heii):
        if wanted and name not in wanted:
            continue
        d = lines[name]
        c = cond.get(name, {})
        a = abund.get(name, {})
        te = c.get("te", args.te_default)
        ne = c.get("ne", args.ne_default)
        o_plus = a.get("o_plus")
        o_plusplus = a.get("o_plusplus")
        he_plus = a.get("he_plus")
        he_plusplus = a.get("he_plusplus")
        if args.he_h_mode == "ionic_sum":
            if he_plus is not None and he_plusplus is not None:
                he_h = he_plus + he_plusplus
            else:
                he_h = a.get("he_h", args.he_h_default)
        elif args.he_h_mode == "auto":
            he_h = None
        elif args.he_h_mode == "fixed":
            he_h = args.he_h_fixed
        else:
            he_h = a.get("he_h", args.he_h_default)
        if args.o_h_mode == "ionic_icf":
            if o_plus is not None and o_plusplus is not None and he_plus is not None and he_h is not None and he_plus > 0.0:
                o_h = (o_plus + o_plusplus) * (he_h / he_plus) ** (2.0 / 3.0)
            else:
                o_h = a.get("o_h", args.o_h_default)
        elif args.o_h_mode == "auto":
            o_h = None
        elif args.o_h_mode == "fixed":
            o_h = args.o_h_fixed
        else:
            o_h = a.get("o_h", args.o_h_default)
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
            if args.zero_heii_mode == "dm90-logu":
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
            elif args.zero_heii_mode == "degenerate":
                # Strict physical mode: with He II/Hbeta=0 there is no second
                # positive line-ratio constraint.  [O III]/Hbeta alone cannot
                # determine both Teff and logU in the PIE model.
                try:
                    _f_req_o2 = _required_o2_abundance(te=te, ne=ne, oiii_hbeta=oiii_hb) / float(o_h_display)
                except Exception:
                    _f_req_o2 = math.nan
                status = "zero_HeII_degenerate"
                pie_teff = math.nan
                ratio = math.nan
                rows.append((name, dm_teff, pie_teff, ratio, False, True, float(he_h_display), 0.0, float(o_h_display), math.nan, status))
                print(
                    f"{name:13s} {heii/100.0:8.4g} {oiii_hb:8.4g} {dm_teff:10.0f} {'nan':>10s} {'nan':>8s} "
                    f"{str(False):>5s} {str(True):>5s} "
                    f"{float(he_h_display):8.4g} {0.0:9.4g} {float(o_h_display):8.4g} {_f_req_o2:8.4g} {'nan':>7s} {status}"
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
        if args.positive_heii_mode == "dm90-logu":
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
        zero_heii_rows = [r for r in rows if len(r) > 10 and (str(r[10]).startswith("zero_HeII_") or str(r[10]).startswith("o3_only_") or str(r[10]).startswith("heii_upper_limit_") or str(r[10]).startswith("dm90_teff_"))]
        print()
        print(f"objects solved       : {len(rows)}")
        print(f"abundance feasible   : {len(feasible)}")
        print(f"successful PIE fits  : {len(valid)}")
        if zero_heii_rows:
            print(f"zero-HeII PIE rows   : {len(zero_heii_rows)}")
            if args.zero_heii_mode == "dm90-logu":
                print("note: zero-HeII rows use a DM90-anchored PIE calibration: PIE_Teff is set to the empirical DM90 Teff, and logU is solved from [O III]/Hbeta. This is a benchmark calibration, not an independent OIII-only Teff prediction.")
            elif args.zero_heii_mode == "degenerate":
                print("note: zero-HeII rows are included by default but no single independent PIE_Teff/logU is reported; [O III]/Hbeta alone is degenerate with logU. Use --zero-heii-mode dm90-logu for the DM90-anchored calibration, or upper-limit/fixed-logu for conditional diagnostics.")
            elif args.zero_heii_mode == "upper-limit":
                print(f"note: zero-HeII rows are treated as He II non-detections with HeII/Hbeta upper-limit target={args.zero_heii_upper_hbeta:g}; Teff and logU are conditional on that assumed upper limit.")
            else:
                print(f"note: zero-HeII rows use the legacy conditional OIII-only PIE solve with fixed logU={args.zero_heii_logu:g} and branch={args.zero_heii_branch}; these Teff values are conditional on those assumptions.")
        if args.positive_heii_mode == "dm90-logu":
            print("note: all rows in the default benchmark are DM90-anchored; PIE_Teff/DM90 is therefore expected to be 1.0 for rows where a matching logU is found. Use --positive-heii-mode independent-pie to test the experimental independent two-line PIE solver.")
        if valid:
            ratios = [r[3] for r in valid]
            print(f"median PIE/DM90 among successful fits: {sorted(ratios)[len(ratios)//2]:.3f}")
    else:
        print("no objects with [O III] 5007 were found")


if __name__ == "__main__":
    main()
