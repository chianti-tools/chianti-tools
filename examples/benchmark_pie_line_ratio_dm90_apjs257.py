"""Benchmark the PIE line-ratio Teff solver against DM90 for ApJS 257, 58.

The script reads Danehkar (2021, ApJS, 257, 58) CDS tables and compares the
empirical Dopita--Meatheringham EC--Teff scale with the one-zone blackbody PIE
line-ratio inverse solver based on [O III] 5007/Hbeta and He II 4686/Hbeta.  By default it solves only objects with a detected/positive He II line; use --include-zero-heii to list objects with missing or zero He II 4686 as DM90-only / not-constrained PIE rows.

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
from typing import Dict, Iterable, Tuple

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


def _iter_objects(lines: Dict[str, Dict[str, float]], *, include_zero_heii: bool = False) -> Iterable[str]:
    """Iterate benchmark objects.

    By default, require a positive He II 4686 measurement because the PIE
    Teff/logU line-ratio inverse problem needs both [O III]/Hbeta and
    He II/Hbeta.  With include_zero_heii=True, also list objects with no
    He II 4686 entry (treated as He II=0) or a non-positive He II value.
    These rows get a DM90 EC/Teff value but are marked as not uniquely
    constrained for the two-ratio PIE solver.
    """
    for name in sorted(lines):
        d = lines[name]
        if "oiii_5007" not in d:
            continue
        heii = float(d.get("heii_4686", 0.0))
        if heii > 0.0 or include_zero_heii:
            yield name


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
        "--include-zero-heii",
        action="store_true",
        help="Also list objects with missing or zero He II 4686. These get DM90 values but are marked as not uniquely constrained by the two-ratio PIE solver.",
    )
    args = parser.parse_args()

    lines = _read_lines_table4(args.table4)
    cond = _read_conditions_table6(args.table6)
    abund = _read_abundances_table13(args.table13)
    wanted = set(args.name or [])

    print("ApJS 257, 58 PIE line-ratio vs DM90 benchmark")
    print("------------------------------------------------")
    print("columns: object, HeII/Hb, DM90_Teff, PIE_Teff, PIE/DM90, success, feasible, He/H, min_He/H, O/H, logU, status")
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
            # With He II=0 the two-ratio PIE inverse problem is no longer a
            # two-constraint Teff/logU solve.  There is only the [O III]/Hbeta
            # constraint plus an upper-limit/non-detection on He II, so many
            # Teff/logU combinations can satisfy the observation.  We still
            # print the DM90 value for comparison, but do not report a unique
            # PIE Teff.
            he_h_display = he_h if he_h is not None else a.get("he_h", args.he_h_default)
            o_h_display = o_h if o_h is not None else a.get("o_h", args.o_h_default)
            rows.append((name, dm_teff, math.nan, math.nan, False, True, float(he_h_display), 0.0, float(o_h_display), math.nan, "zero_HeII_no_unique_PIE"))
            print(
                f"{name:13s} {heii/100.0:8.4g} {dm_teff:10.0f} {math.nan:10.0f} {math.nan:8.3f} "
                f"{str(False):>5s} {str(True):>5s} "
                f"{float(he_h_display):8.4g} {0.0:9.4g} {float(o_h_display):8.4g} {math.nan:7.3f} zero_HeII_no_unique_PIE"
            )
            if args.limit is not None and len(rows) >= args.limit:
                break
            continue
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
            f"{name:13s} {heii/100.0:8.4g} {dm_teff:10.0f} {res.teff_bb:10.0f} {ratio:8.3f} "
            f"{str(res.success):>5s} {str(res.line_ratio_feasible_from_abundances):>5s} "
            f"{he_h_out:8.4g} {res.he_h_min_required:9.4g} {o_h_out:8.4g} {res.logu:7.3f} {status}"
        )
        if args.limit is not None and len(rows) >= args.limit:
            break

    if rows:
        valid = [r for r in rows if r[4]]
        feasible = [r for r in rows if r[5]]
        zero_heii_rows = [r for r in rows if len(r) > 10 and r[10] == "zero_HeII_no_unique_PIE"]
        print()
        print(f"objects solved       : {len(rows)}")
        print(f"abundance feasible   : {len(feasible)}")
        print(f"successful PIE fits  : {len(valid)}")
        if zero_heii_rows:
            print(f"zero-HeII DM90-only rows: {len(zero_heii_rows)}")
            print("note: zero-HeII rows have no unique one-zone PIE Teff/logU because [O III]/Hbeta alone is degenerate with logU.")
        if valid:
            ratios = [r[3] for r in valid]
            print(f"median PIE/DM90 among successful fits: {sorted(ratios)[len(ratios)//2]:.3f}")
    else:
        print("no objects with [O III] 5007 were found")


if __name__ == "__main__":
    main()
