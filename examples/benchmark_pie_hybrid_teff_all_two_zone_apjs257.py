"""All-object two-zone hybrid PIE Teff/logU benchmark for Danehkar (2021).

This example reads ``table4.dat``, ``table6.dat`` and ``table13.dat`` from
Danehkar (2021, ApJS, 257, 58).  It runs
:func:`chianti_tools.pie.calc_teff_hybrid` for every object/component with a
usable CEL O++/H+ abundance, like
``benchmark_pie_hybrid_teff_all_apjs257.py``.  It prints the available O/He
ionic inputs explicitly:

* CEL O+/H+ when available
* CEL O++/H+
* ORL He+/H+ when available
* ORL He++/H+ when available

Rows with only O++ use the OIII-only emission-proxy branch.  Rows with O++ and
He++ use the OIII+HeII emission-proxy branch.  Rows with the full O+/O++/He+/He++
set can additionally attempt the two-zone ionic logU fallback, making the output
useful for checking how the two-zone ionic constraints affect ``logU_low``,
``logU_high`` and ``weight_high`` when the one-zone abundance-to-line-ratio
emission proxy is incomplete or fails.

Usage
-----
python examples/benchmark_pie_hybrid_teff_all_two_zone_apjs257.py table4.dat table6.dat table13.dat

Data
----
Download the CDS/VizieR machine-readable tables associated with Danehkar
(2021, ApJS, 257, 58) from either:

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58
"""

from __future__ import annotations

import argparse
import math
import time
from pathlib import Path
from typing import Dict, Iterable, Optional

from chianti_tools import diagnostics, pie


def _parts(line: str) -> list[str]:
    return [p.strip() for p in line.rstrip("\n").split("|")]



def _read_lines_table4(path: Path) -> Dict[str, Dict[str, float]]:
    """Read [O III] 5007 and He II 4686 intensities from table4.dat.

    The ApJS table4 line intensities are normally dereddened and normalized to
    Hbeta = 100.  The parser is intentionally small and follows the convention
    used by ``benchmark_pie_line_ratio_dm90_apjs257.py``.
    """
    out: Dict[str, Dict[str, float]] = {}
    for row in Path(path).read_text().splitlines():
        if not row.strip() or row.lstrip().startswith("#"):
            continue
        p = _parts(row)
        if len(p) < 9:
            continue
        name = str(p[1]).strip()
        try:
            lab = float(p[3])
            inten = float(p[8])
        except Exception:
            continue
        if not math.isfinite(inten) or inten < 0.0:
            continue
        d = out.setdefault(name, {})
        if p[4].strip() == "[O III]" and abs(lab - 5006.84) <= 1.5:
            d["oiii_5007"] = inten
        elif p[4].strip() == "He II" and abs(lab - 4685.68) <= 2.0:
            d["heii_4686"] = inten
    return out


def _dm90_teff_from_table4(lines: Dict[str, Dict[str, float]], name: str) -> float:
    """Return the DM90 Teff for an object using table4 fluxes, or NaN."""
    d = lines.get(name, {})
    try:
        oiii = float(d.get("oiii_5007", math.nan))
        heii = float(d.get("heii_4686", 0.0) or 0.0)
        if not math.isfinite(oiii) or oiii <= 0.0:
            return math.nan
        ec = diagnostics.calc_ec(hbeta=100.0, oiii_5007=oiii, heii_4686=heii, method="DM90")
        return float(diagnostics.calc_teff(ec=ec, method="DM90"))
    except Exception:
        return math.nan

def _read_table6_cel_conditions(path: Path, *, te_default: float, ne_default: float) -> Dict[str, Dict[str, float]]:
    """Read CEL Te/Ne diagnostics from table6.dat.

    The hybrid benchmark predicts [O III] 5007/Hbeta from the CEL O++/H+
    abundance, so it must use a CEL temperature rather than the He I ORL
    temperatures in table7.  By default the selection is:

    * Te: [O III] CEL temperature, then [O III] recombination-corrected Te,
      then [N II] Te, then any remaining CEL Te.
    * Ne: [S II] density, then [Cl III], then [Ar IV], then any remaining Ne.

    This reproduces the PB 6 single-object example Te=14220 K and Ne=1800 cm^-3.
    """
    rows: Dict[str, Dict[str, float]] = {}
    te_candidates: Dict[str, list[tuple[int, float, str]]] = {}
    ne_candidates: Dict[str, list[tuple[int, float, str]]] = {}
    if path is None:
        return rows
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        p = _parts(line)
        if len(p) < 6:
            continue
        _png, name, kind, ion, diagnos, value = p[:6]
        try:
            val = float(value)
        except Exception:
            continue
        if not math.isfinite(val) or val <= 0.0:
            continue
        key = str(name).strip()
        k = str(kind).strip().lower()
        ion_s = str(ion).strip()
        diag_s = str(diagnos).strip()
        label = f"{ion_s} {diag_s}".strip()
        low = label.lower()
        priority = 0
        if k in {"te", "te_rc"}:
            if "[o iii]" in low or "o iii" in low:
                priority = 100 if k == "te" else 90
            elif "[n ii]" in low or "n ii" in low:
                priority = 70 if k == "te" else 60
            elif "[s iii]" in low or "s iii" in low:
                priority = 50
            else:
                priority = 10
            te_candidates.setdefault(key, []).append((priority, val, f"{k}:{label}"))
        elif k == "ne":
            if "[s ii]" in low or "s ii" in low:
                priority = 100
            elif "[cl iii]" in low or "cl iii" in low:
                priority = 80
            elif "[ar iv]" in low or "ar iv" in low:
                priority = 70
            else:
                priority = 10
            ne_candidates.setdefault(key, []).append((priority, val, label))
    for name in sorted(set(te_candidates) | set(ne_candidates)):
        d: Dict[str, float] = {}
        if name in te_candidates:
            _priority, val, label = sorted(te_candidates[name], key=lambda x: (-x[0], x[2]))[0]
            d["te"] = float(val)
            d["te_source"] = label  # type: ignore[assignment]
        else:
            d["te"] = float(te_default)
            d["te_source"] = "default"  # type: ignore[assignment]
        if name in ne_candidates:
            _priority, val, label = sorted(ne_candidates[name], key=lambda x: (-x[0], x[2]))[0]
            d["ne"] = float(val)
            d["ne_source"] = label  # type: ignore[assignment]
        else:
            d["ne"] = float(ne_default)
            d["ne_source"] = "default"  # type: ignore[assignment]
        rows[name] = d
    return rows

def _read_table13_ions(path: Path) -> Dict[str, Dict[str, float]]:
    """Read O+/O++ and He+/He++ ionic abundances from table13.dat.

    The published table13 labels are of the form ``He^+/H``, ``He^2+/H``,
    ``O^+/H`` and ``O^2+/H`` with ``ORL``/``CEL`` in the type column.  Earlier
    draft code looked for compact labels such as ``He++`` and therefore found
    no objects in the CDS table.
    """
    out: Dict[str, Dict[str, float]] = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        p = _parts(line)
        if len(p) < 6:
            continue
        _png, name, ion, qtype, _icf_ref, abund = p[:6]
        try:
            value = float(abund)
        except Exception:
            continue
        if not math.isfinite(value):
            continue
        typ = str(qtype).strip().upper()
        d = out.setdefault(str(name).strip(), {})
        ion_label = str(ion).strip()
        ion_norm = (
            ion_label.lower()
            .replace(" ", "")
            .replace("^", "")
            .replace("/h+", "/h")
        )
        # Prefer the same CEL/ORL convention used in the published abundance
        # table and in the existing ApJS line-ratio benchmark.
        if ion_label == "He^+/H" and typ == "ORL":
            d["he_plus"] = value
        elif ion_label == "He^2+/H" and typ == "ORL":
            d["he_plusplus"] = value
        elif ion_label == "O^+/H" and typ == "CEL":
            d["o_plus"] = value
        elif ion_label == "O^2+/H" and typ == "CEL":
            d["o_plusplus"] = value
        # Be permissive for hand-edited/simple tables.
        elif ion_norm in {"he+/h", "heii/h", "he+"} and "he_plus" not in d:
            d["he_plus"] = value
        elif ion_norm in {"he2+/h", "he++/h", "heiii/h", "he++"} and "he_plusplus" not in d:
            d["he_plusplus"] = value
        elif ion_norm in {"o+/h", "oii/h", "o+"} and "o_plus" not in d:
            d["o_plus"] = value
        elif ion_norm in {"o2+/h", "o++/h", "oiii/h", "o++"} and "o_plusplus" not in d:
            d["o_plusplus"] = value
    return out

def _positive_value(d: Dict[str, float], key: str) -> bool:
    """Return True when a parsed ionic abundance is finite and positive."""
    try:
        value = float(d[key])
    except Exception:
        return False
    return math.isfinite(value) and value > 0.0


def _iter_selected_objects(ions: Dict[str, Dict[str, float]]) -> Iterable[str]:
    """Yield objects with a usable CEL O++ abundance.

    This mirrors ``benchmark_pie_hybrid_teff_all_apjs257.py``: O++ alone is
    sufficient for the OIII-only branch, while the additional O+/He+/He++
    values are passed to ``calc_teff_hybrid`` only when available.
    """
    for name in sorted(ions):
        d = ions[name]
        if _positive_value(d, "o_plusplus"):
            yield name


def _hybrid_mode(d: Dict[str, float]) -> str:
    """Describe which ionic constraints are available for this row."""
    has_o_plus = _positive_value(d, "o_plus")
    has_he_plus = _positive_value(d, "he_plus")
    has_he_plusplus = _positive_value(d, "he_plusplus")
    if has_o_plus and has_he_plus and has_he_plusplus:
        return "OHe-twozone"
    if has_he_plusplus:
        return "OIII+HeII"
    return "OIII-only"


def _fmt(value: float, width: int = 10, precision: int = 0) -> str:
    try:
        v = float(value)
    except Exception:
        return f"{'nan':>{width}s}"
    if not math.isfinite(v):
        return f"{'nan':>{width}s}"
    if precision == 0:
        return f"{v:{width}.0f}"
    return f"{v:{width}.{precision}f}"


def _fmt_sci(value: float, width: int = 10) -> str:
    try:
        v = float(value)
    except Exception:
        return f"{'nan':>{width}s}"
    if not math.isfinite(v):
        return f"{'nan':>{width}s}"
    return f"{v:{width}.3g}"


def main() -> None:
    parser = argparse.ArgumentParser(description="All-object two-zone hybrid PIE Teff/logU benchmark using ApJS 257, 58 table4.dat, table6.dat and table13.dat")
    parser.add_argument("table4", type=Path, help="Danehkar (2021) table4.dat line intensities, used only for DM90_Teff comparison")
    parser.add_argument("table6", type=Path, help="Danehkar (2021) table6.dat CEL Te/Ne diagnostics")
    parser.add_argument("table13", type=Path, help="Danehkar (2021) table13.dat ionic abundances")
    parser.add_argument("--te-default", type=float, default=10000.0, help="Fallback Te if an object is absent from table7, default: 10000 K")
    parser.add_argument("--ne-default", type=float, default=1800.0, help="Fallback Ne if no Ne row is available in table7, default: 1800 cm^-3")
    parser.add_argument("--solver", choices=("auto", "cpp", "python"), default="auto", help="PIE backend solver, default: auto")
    parser.add_argument("--timing", action="store_true", help="Print elapsed wall time")
    args = parser.parse_args()

    t0 = time.perf_counter()
    lines = _read_lines_table4(args.table4)
    cond = _read_table6_cel_conditions(args.table6, te_default=args.te_default, ne_default=args.ne_default)
    ions = _read_table13_ions(args.table13)

    print("ApJS 257, 58 all-object two-zone hybrid PIE Teff/logU from table4/table6/table13")
    print("-----------------------------------------------------------------")
    print("columns: object, Te, Ne, O+/H, O++/H, He+/H, He++/H, mode, DM90_Teff, Teff, logU_low, logU_high, weight_high, Teff_O3, Teff_HeII, Teff_O3_low, Teff_HeII_high, status")
    print("note: rows require CEL O++/H from table13; O+/H, He+/H and He++/H are printed and passed to calc_teff_hybrid when available.")
    print("note: rows without He++ use the OIII-only branch, rows with He++ use OIII+HeII, and rows with full O+/O++/He+/He++ can attempt the two-zone ionic logU fallback.")
    print("note: DM90_Teff is computed from observed table4 [O III]5007/Hbeta and He II4686/Hbeta and is printed only for comparison.")

    n_total = 0
    n_success = 0
    for name in _iter_selected_objects(ions):
        n_total += 1
        d = ions[name]
        c = cond.get(name, {})
        te = float(c.get("te", args.te_default))
        ne = float(c.get("ne", args.ne_default))
        dm90_teff = _dm90_teff_from_table4(lines, name)
        try:
            kwargs = {
                "te": te,
                "ne": ne,
                "o_plusplus": float(d["o_plusplus"]),
                "solver": args.solver,
            }
            if _positive_value(d, "o_plus"):
                kwargs["o_plus"] = float(d["o_plus"])
            if _positive_value(d, "he_plus"):
                kwargs["he_plus"] = float(d["he_plus"])
            if _positive_value(d, "he_plusplus"):
                kwargs["he_plusplus"] = float(d["he_plusplus"])
            mode = _hybrid_mode(d)
            res = pie.calc_teff_hybrid(**kwargs)
            n_success += int(bool(res.success))
            print(
                f"{name:<18s}"
                f" {_fmt(te, 8, 0)}"
                f" {_fmt(ne, 8, 0)}"
                f" {_fmt_sci(float(d.get('o_plus', math.nan)), 10)}"
                f" {_fmt_sci(float(d.get('o_plusplus', math.nan)), 10)}"
                f" {_fmt_sci(float(d.get('he_plus', math.nan)), 10)}"
                f" {_fmt_sci(float(d.get('he_plusplus', math.nan)), 10)}"
                f" {mode:<11s}"
                f" {_fmt(dm90_teff, 10, 0)}"
                f" {_fmt(res.teff, 10, 0)}"
                f" {_fmt(res.logu_low, 9, 3)}"
                f" {_fmt(res.logu_high, 9, 3)}"
                f" {_fmt(res.weight_high, 8, 3)}"
                f" {_fmt(res.teff_o3, 10, 0)}"
                f" {_fmt(res.teff_heii, 10, 0)}"
                f" {_fmt(res.teff_o3_low, 12, 0)}"
                f" {_fmt(res.teff_heii_high, 14, 0)}"
                f" {res.status}"
            )
        except Exception as exc:
            print(
                f"{name:<18s}"
                f" {_fmt(te, 8, 0)}"
                f" {_fmt(ne, 8, 0)}"
                f" {_fmt_sci(float(d.get('o_plus', math.nan)), 10)}"
                f" {_fmt_sci(float(d.get('o_plusplus', math.nan)), 10)}"
                f" {_fmt_sci(float(d.get('he_plus', math.nan)), 10)}"
                f" {_fmt_sci(float(d.get('he_plusplus', math.nan)), 10)}"
                f" {_hybrid_mode(d):<11s}"
                f" {_fmt(dm90_teff, 10, 0)}"
                f" {'nan':>10s} {'nan':>9s} {'nan':>9s} {'nan':>8s} {'nan':>10s} {'nan':>10s} {'nan':>12s} {'nan':>14s} error:{exc}"
            )

    print()
    print(f"objects solved     : {n_total}")
    print(f"successful hybrids : {n_success}")
    if args.timing:
        print(f"elapsed wall time  : {time.perf_counter() - t0:.3f} s")


if __name__ == "__main__":
    main()
