#!/usr/bin/env python3
"""Cached MC PIE-ICF benchmark against reference ICF prescriptions.

This example reads the Danehkar et al. (2021) catalog tables, runs the
``chianti_tools.pie.calc_icfs`` O/He-constrained two-zone PIE workflow for each
usable object, and compares the resulting MC median/CI ICFs against reference
ICF prescriptions from ``table13.dat`` such as KB94, DMS14, and L00.

Catalog input
-------------
The script expects the VizieR/CDS catalog directory ``J_ApJS_257_58`` or a
compressed archive containing that directory.  Download the catalog tables from
either:

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58

Basic use
---------
From the package ``examples`` directory, after installing ``chianti-tools`` or
setting ``PYTHONPATH=../src``::

    python benchmark_pie_danehkar2021_references.py \
      --catalog-path ./J_ApJS_257_58 \
      --solver cpp \
      --mc-mode solution_resample \
      --mc-calibration-samples 200 \
      --samples 5000 \
      --references KB94,DMS14,L00 \
      --preferred-reference-map "O=KB94,N=KB94,Ne=KB94,S=DMS14,Ar=KB94,Cl=L00"

``--atomic-data-root`` is optional.  By default, ``chianti_tools.pie`` searches
for the bundled/source-tree ``atomic`` directory and the packaged ``libctpie``
backend automatically.  Specify ``--atomic-data-root`` or ``--cpp-lib`` only
when benchmarking an external atomic-data tree or a non-standard backend build.

Notes
-----
This is the production/reference benchmark, not a cache-speed benchmark.  For
cache versus no-cache timing, use ``benchmark_pie_danehkar2021_cache_nocache.py``.
Rows with missing required O/He inputs are skipped.  Rows where the MC run
returns no finite ICF medians are reported as ``no_valid_mc_icfs`` and excluded
from comparison/preferred-reference rows, instead of being counted as successful
scientific benchmark rows.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import sys
import tarfile
import tempfile
import time
from pathlib import Path
from dataclasses import asdict, is_dataclass
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from chianti_tools.pie import calc_icfs

ELEMENTS = ("O", "N", "Ne", "S", "Cl", "Ar")
DEFAULT_REFERENCES = ("KB94", "DMS14", "L00")

DEFAULT_RO_LIMITS = {
    "O": (0.02040816326530612, 19.0),
    "N": (0.05263157894736842, 19.0),
    "Ne": (0.11111111111111112, 19.0),
    "S": (0.05263157894736842, 19.0),
    "Cl": (0.02040816326530612, 19.0),
    "Ar": (0.05263157894736842, 19.0),
}
DEFAULT_RHE_LIMIT = (0.02040816326530612, 19.0)


def catalog_root_from_path(path: Path) -> Tuple[Path, Optional[tempfile.TemporaryDirectory]]:
    path = Path(path)
    if path.is_dir():
        return path, None
    if not path.exists():
        raise FileNotFoundError(path)
    tmp = tempfile.TemporaryDirectory(prefix="danehkar2021_catalog_")
    with tarfile.open(path, "r:*") as tf:
        tf.extractall(tmp.name)
    roots = list(Path(tmp.name).glob("J_ApJS_257_58"))
    if not roots:
        roots = [p for p in Path(tmp.name).iterdir() if p.is_dir()]
    if not roots:
        tmp.cleanup()
        raise RuntimeError(f"No catalog directory found in {path}")
    return roots[0], tmp


def iter_pipe_rows(path: Path) -> Iterable[List[str]]:
    with Path(path).open() as f:
        for line in f:
            if not line.strip():
                continue
            yield [p.strip() for p in line.rstrip("\n").split("|")]


def err_sigma(parts: Sequence[str], idx_minus: int = 6, idx_plus: int = 7) -> Optional[float]:
    vals: List[float] = []
    for idx in (idx_minus, idx_plus):
        if idx < len(parts):
            try:
                v = abs(float(parts[idx]))
                if math.isfinite(v):
                    vals.append(v)
            except Exception:
                pass
    if not vals:
        return None
    return float(sum(vals) / len(vals))


def parse_table1(catalog_root: Path) -> Dict[Tuple[str, str], Dict[str, object]]:
    path = Path(catalog_root) / "table1.dat"
    rows: Dict[Tuple[str, str], Dict[str, object]] = {}
    with path.open() as f:
        for line in f:
            if not line.strip():
                continue
            name = line[0:13].strip()
            png = line[14:27].strip()
            teff_kk = line[66:69].strip()
            try:
                teff = float(teff_kk) * 1000.0 if teff_kk else math.nan
            except Exception:
                teff = math.nan
            rows[(png, name)] = {"png": png, "object": name, "teff": teff}
    return rows


def parse_table6(catalog_root: Path) -> Dict[Tuple[str, str], Dict[Tuple[str, str], Tuple[float, Optional[float]]]]:
    path = Path(catalog_root) / "table6.dat"
    out: Dict[Tuple[str, str], Dict[Tuple[str, str], Tuple[float, Optional[float]]]] = {}
    for parts in iter_pipe_rows(path):
        if len(parts) < 6:
            continue
        png, name, typ, ion, _diagnos, value = parts[:6]
        try:
            val = float(value)
        except ValueError:
            continue
        out.setdefault((png, name), {})[(typ, ion)] = (val, err_sigma(parts))
    return out


def parse_table13(catalog_root: Path) -> Dict[Tuple[str, str], Dict[Tuple[str, str, str], Tuple[float, Optional[float]]]]:
    path = Path(catalog_root) / "table13.dat"
    out: Dict[Tuple[str, str], Dict[Tuple[str, str, str], Tuple[float, Optional[float]]]] = {}
    for parts in iter_pipe_rows(path):
        if len(parts) < 6:
            continue
        png, name, ion, typ, icf_ref, value = parts[:6]
        try:
            val = float(value)
        except ValueError:
            continue
        out.setdefault((png, name), {})[(ion, typ, icf_ref)] = (val, err_sigma(parts))
    return out


def get_val_err(table: Mapping[Tuple[str, str, str], Tuple[float, Optional[float]]], ion: str, typ: str, ref: str = "") -> Tuple[Optional[float], Optional[float]]:
    x = table.get((ion, typ, ref))
    if x is None:
        return None, None
    return float(x[0]), x[1]


def collect_reference_icfs(table: Mapping[Tuple[str, str, str], Tuple[float, Optional[float]]], references: Sequence[str]) -> Dict[str, Dict[str, Tuple[float, Optional[float]]]]:
    """Return {element: {reference: (icf, sigma)}} for table13 icf rows."""
    refs = {r.upper(): r for r in references}
    out: Dict[str, Dict[str, Tuple[float, Optional[float]]]] = {}
    pat = re.compile(r"^icf\(([^)]+)\)$", re.IGNORECASE)
    for (ion, typ, ref), val_sig in table.items():
        m = pat.match(ion.strip())
        if not m:
            continue
        elem = m.group(1).strip()
        # Normalize CL/Cl style.
        for canonical in ELEMENTS:
            if elem.lower() == canonical.lower():
                elem = canonical
                break
        if elem not in ELEMENTS:
            continue
        if ref.upper() not in refs:
            continue
        out.setdefault(elem, {})[refs[ref.upper()]] = val_sig
    return out


def choose_te(diag: Mapping[Tuple[str, str], Tuple[float, Optional[float]]], choice: str, missing_mode: str, typical_te: float) -> Tuple[str, Optional[float], Optional[float]]:
    choice_l = choice.lower()
    labels = {"nii": "[N II]", "n_ii": "[N II]", "low": "[N II]",
              "oiii": "[O III]", "o_iii": "[O III]", "high": "[O III]"}
    if choice_l in labels:
        label = labels[choice_l]
        x = diag.get(("Te", label))
        if x is not None:
            return choice_l, float(x[0]), x[1]
        if missing_mode == "typical":
            return "typical", float(typical_te), 0.0
        return choice_l, None, None
    if choice_l == "mean":
        vals = [diag.get(("Te", "[N II]")), diag.get(("Te", "[O III]"))]
        vals2 = [v for v in vals if v is not None]
        if vals2:
            val = sum(v[0] for v in vals2) / len(vals2)
            sigs = [v[1] for v in vals2 if v[1] is not None]
            sig = math.sqrt(sum(s*s for s in sigs)) / len(vals2) if sigs else None
            return "mean", float(val), sig
        if missing_mode == "typical":
            return "typical", float(typical_te), 0.0
        return "mean", None, None
    raise ValueError("--te-choice must be nii, oiii, or mean")


def choose_ne(diag: Mapping[Tuple[str, str], Tuple[float, Optional[float]]], choice: str) -> Tuple[str, Optional[float], Optional[float]]:
    aliases = {"sii": "[S II]", "s_ii": "[S II]", "low": "[S II]",
               "oii": "[O II]", "o_ii": "[O II]",
               "cliii": "[Cl III]", "cl_iii": "[Cl III]",
               "ariv": "[Ar IV]", "ar_iv": "[Ar IV]", "high": "[Ar IV]"}
    choice_l = choice.lower()
    if choice_l == "auto":
        for label in ["[S II]", "[O II]", "[Cl III]", "[Ar IV]"]:
            x = diag.get(("Ne", label))
            if x is not None and math.isfinite(float(x[0])) and float(x[0]) > 0:
                return label, float(x[0]), x[1]
        return "none", None, None
    label = aliases.get(choice_l, choice)
    x = diag.get(("Ne", label))
    if x is not None:
        return label, float(x[0]), x[1]
    return label, None, None


def safe_name(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.+-]+", "_", text.strip()).strip("_") or "object"


def add_opt(cmd: List[str], name: str, value: object) -> None:
    cmd.extend([name, str(value)])



def _jsonify(obj: Any) -> Any:
    if is_dataclass(obj):
        return _jsonify(asdict(obj))
    if isinstance(obj, dict):
        return {str(k): _jsonify(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonify(v) for v in obj]
    return obj


def write_samples_csv(path: Path, samples: Optional[Iterable[Mapping[str, Any]]]) -> None:
    rows = list(samples or [])
    if not rows:
        path.write_text("")
        return
    keys: List[str] = []
    for row in rows:
        for key in row:
            if key not in keys:
                keys.append(key)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader(); w.writerows(rows)


def data_from_result(result: Any, wall: float) -> dict:
    diag = result.diagnostics if isinstance(result.diagnostics, dict) else {}
    diag_summary = diag.get("summary", {}) if isinstance(diag.get("summary", {}), dict) else {}
    elements: Dict[str, Dict[str, Any]] = {}
    for elem, val in result.icf.items():
        elements[elem] = {
            "median": getattr(val, "median", None) if getattr(val, "median", None) is not None else getattr(val, "value", None),
            "ci_low": getattr(val, "lower", None) if getattr(val, "lower", None) is not None else getattr(val, "value", None),
            "ci_high": getattr(val, "upper", None) if getattr(val, "upper", None) is not None else getattr(val, "value", None),
            "n": getattr(val, "n", None),
        }
    timing = result.timing or {}
    summary = {
        "n_ok": diag_summary.get("n_ok"),
        "n_failed": diag_summary.get("n_failed"),
        "runtime_s": timing.get("runtime_s", wall),
        "execution_time_s": wall,
        "overhead_time_s": None,
        "elements": elements,
        "timing": timing,
    }
    return {"summary": summary, "result": _jsonify(result)}


def run_one(cmd: List[str], json_path: Path, verbose: bool) -> Tuple[int, float, str, Optional[dict]]:
    raise RuntimeError("subprocess runner removed; this script now uses pie.calc_icfs directly")


def elem_stats(data: Optional[dict]) -> Dict[str, Dict[str, Optional[float]]]:
    if not data:
        return {}
    summ = data.get("summary", {})
    return summ.get("elements", {}) or {}




def finite_number(value: object) -> bool:
    """Return True for finite int/float-like values, excluding NaN/inf/None."""
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def normalize_optional_path_arg(value: Optional[str]) -> Optional[str]:
    """Map command-line auto/none/empty path values to None for API discovery."""
    if value is None:
        return None
    text = str(value).strip()
    if text == "" or text.lower() in {"auto", "none", "null"}:
        return None
    return text

def summary_times(data: Optional[dict], wall: float) -> Dict[str, Optional[float]]:
    if not data:
        return {"runtime_s": None, "execution_time_s": None, "wall_runtime_s": wall}
    summ = data.get("summary", {})
    return {
        "runtime_s": summ.get("runtime_s"),
        "execution_time_s": summ.get("execution_time_s"),
        "overhead_time_s": summ.get("overhead_time_s"),
        "wall_runtime_s": wall,
        "n_ok": summ.get("n_ok"),
        "n_failed": summ.get("n_failed"),
    }


def parse_references(text: str) -> List[str]:
    refs = [x.strip() for x in text.split(",") if x.strip()]
    return refs or list(DEFAULT_REFERENCES)


def parse_reference_map(spec: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    if not spec:
        return out
    for item in spec.split(","):
        if not item.strip():
            continue
        if "=" not in item:
            raise ValueError(f"Invalid --preferred-reference-map item: {item!r}")
        k, v = item.split("=", 1)
        k = k.strip()
        v = v.strip()
        for canonical in ELEMENTS:
            if k.lower() == canonical.lower():
                k = canonical
                break
        out[k] = v
    return out


def validity_reason(elem: str, R_O: Optional[float], R_He: Optional[float], use_validity: bool) -> Tuple[bool, str]:
    if not use_validity:
        return True, "validity_not_applied"
    if R_O is None or not math.isfinite(R_O):
        return False, "missing_R_O"
    lo, hi = DEFAULT_RO_LIMITS.get(elem, (0.0, math.inf))
    if not (lo < R_O < hi):
        return False, f"R_O_outside_{lo:g}_{hi:g}"
    # Low R_He is not considered invalid because the solver supports low-He upper-limit branch.
    if R_He is not None and math.isfinite(R_He):
        _rlo, rhi = DEFAULT_RHE_LIMIT
        if R_He >= rhi:
            return False, f"R_He_above_{rhi:g}"
    return True, "within_validity_limits"


def validity_fallback_icf(elem: str, R_O: Optional[float]) -> float:
    """Final reported ICF when an element is outside the solver validity domain.

    These are the same conservative classical/identity fallbacks used in the
    catalog runner.  Raw solver ICFs are intentionally not propagated into the
    normal MC summary/comparison outputs for invalid elements.
    """
    if elem == "N" and R_O is not None and math.isfinite(R_O) and R_O >= 0.0:
        return 1.0 + float(R_O)
    # For very low/high excitation outside the adopted validity range, keep
    # the catalog value conservative instead of exposing unstable raw PIE ICFs.
    return 1.0


def apply_validity_to_stat(elem: str, stat: Dict[str, object], R_O: Optional[float], R_He: Optional[float], use_validity: bool) -> Tuple[Dict[str, object], bool, str]:
    """Return the final reported stat after element-level validity filtering."""
    eligible, reason = validity_reason(elem, R_O, R_He, use_validity)
    if eligible:
        return dict(stat), True, reason
    fb = validity_fallback_icf(elem, R_O)
    return {"median": fb, "ci_low": fb, "ci_high": fb, "n": stat.get("n")}, False, reason


def main() -> None:
    ap = argparse.ArgumentParser(description="Run cached MC PIE-ICF benchmark against KB94/L00/DMS14 reference ICFs with validity-filtered final ICFs.")
    ap.add_argument("--solver", default="cpp", choices=["python", "cpp"], help="PIE solver backend; kept under this name for compatibility.")
    ap.add_argument("--catalog-path", default="./J_ApJS_257_58")
    ap.add_argument("--atomic-data-root", default=None, help="Optional PIE atomic-data root. Default: auto-discover bundled/source-tree atomic data.")
    ap.add_argument("--cpp-lib", default="auto", help="Optional libctpie.so path. Default: auto-discovery.")
    ap.add_argument("--family-backend", choices=["python", "cpp"], default="cpp")
    ap.add_argument("--pie-backend", choices=["python", "cpp"], default="cpp")
    ap.add_argument("--hheo-grid-size", type=int, default=1001)
    ap.add_argument("--two-zone-nhigh", type=int, default=17)
    ap.add_argument("--mc-mode", choices=["direct", "solution_resample", "family_resample"], default="solution_resample")
    ap.add_argument("--mc-calibration-samples", type=int, default=200)
    ap.add_argument("--samples", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--te-choice", choices=["nii", "oiii", "mean"], default="nii")
    ap.add_argument("--ne-choice", default="auto")
    ap.add_argument("--missing-te-mode", choices=["skip", "typical"], default="typical")
    ap.add_argument("--typical-te", type=float, default=10000.0)
    ap.add_argument("--missing-heplusplus-mode", choices=["skip", "zero"], default="zero")
    ap.add_argument("--physical-condition-sigmas", action="store_true", help="Use Te/ne uncertainties from catalog; Teff sigma from --teff-sigma.")
    ap.add_argument("--teff-sigma", type=float, default=0.0)
    ap.add_argument("--references", default=",".join(DEFAULT_REFERENCES), help="Comma-separated reference methods to compare, e.g. KB94,DMS14,L00")
    ap.add_argument("--preferred-reference-map", default="O=KB94,N=KB94,Ne=KB94,S=DMS14,Ar=KB94,Cl=L00")
    ap.add_argument("--apply-validity-limits", action="store_true", default=True)
    ap.add_argument("--no-apply-validity-limits", dest="apply_validity_limits", action="store_false")
    ap.add_argument("--output-dir", default="mc_reference_benchmark_outputs")
    ap.add_argument("--summary-csv", default="mc_reference_benchmark_summary.csv")
    ap.add_argument("--comparison-csv", default="mc_reference_benchmark_comparison.csv")
    ap.add_argument("--preferred-csv", default="mc_reference_benchmark_preferred.csv")
    ap.add_argument("--objects", default="", help="Comma-separated object-name or PNG substring filters.")
    ap.add_argument("--max-objects", type=int, default=0)
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()
    args.atomic_data_root = normalize_optional_path_arg(args.atomic_data_root)
    args.cpp_lib = normalize_optional_path_arg(args.cpp_lib)

    refs = parse_references(args.references)
    pref_map = parse_reference_map(args.preferred_reference_map)
    catalog_root, tmp = catalog_root_from_path(Path(args.catalog_path))
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    table1 = parse_table1(catalog_root)
    table6 = parse_table6(catalog_root)
    table13 = parse_table13(catalog_root)
    filters = [x.strip().lower() for x in args.objects.split(",") if x.strip()]

    summary_rows: List[Dict[str, object]] = []
    comp_rows: List[Dict[str, object]] = []
    pref_rows: List[Dict[str, object]] = []
    n_run = 0

    for key, meta in table1.items():
        png, obj = key
        full_label = f"{png} {obj}"
        if filters and not any(f in png.lower() or f in obj.lower() or f in full_label.lower() for f in filters):
            continue
        diag = table6.get(key, {})
        abund = table13.get(key, {})
        ref_icfs = collect_reference_icfs(abund, refs)

        te_label, te, te_sig = choose_te(diag, args.te_choice, args.missing_te_mode, args.typical_te)
        ne_label, ne, ne_sig = choose_ne(diag, args.ne_choice)
        teff = meta.get("teff")
        o_plus, o_plus_sig = get_val_err(abund, "O^+/H", "CEL")
        o_pp, o_pp_sig = get_val_err(abund, "O^2+/H", "CEL")
        he_plus, he_plus_sig = get_val_err(abund, "He^+/H", "ORL")
        he_pp, he_pp_sig = get_val_err(abund, "He^2+/H", "ORL")

        skip_reason = None
        if not (teff is not None and math.isfinite(float(teff)) and float(teff) > 0):
            skip_reason = "missing_teff"
        elif not (te is not None and te > 0):
            skip_reason = "missing_te"
        elif not (ne is not None and ne > 0):
            skip_reason = "missing_ne"
        elif not (o_plus is not None and o_plus > 0 and o_pp is not None and o_pp > 0):
            skip_reason = "missing_o_plus_or_o_plusplus"
        elif not (he_plus is not None and he_plus > 0):
            skip_reason = "missing_he_plus"
        elif he_pp is None:
            if args.missing_heplusplus_mode == "zero":
                he_pp = 0.0
                he_pp_sig = 0.0
            else:
                skip_reason = "missing_he_plusplus"
        if skip_reason:
            summary_rows.append({"png": png, "object": obj, "status": "skipped", "reason": skip_reason})
            continue

        if args.physical_condition_sigmas:
            te_sigma = te_sig or 0.0
            ne_sigma = ne_sig or 0.0
            teff_sigma = args.teff_sigma
        else:
            te_sigma = 0.0
            ne_sigma = 0.0
            teff_sigma = 0.0

        R_O = (o_pp / o_plus) if (o_plus and o_pp is not None) else None
        R_He = (he_pp / he_plus) if (he_plus and he_pp is not None) else None
        base = safe_name(f"{png}_{obj}_{te_label}")
        object_out = outdir / base
        object_out.mkdir(parents=True, exist_ok=True)
        csv_path = object_out / f"{base}_samples.csv"
        json_path = object_out / f"{base}_summary.json"

        print(f"\n=== {full_label} Te={te_label} ===")
        mc_mode = "solution_resample" if args.mc_mode == "family_resample" else args.mc_mode
        t0 = time.perf_counter()
        try:
            result = calc_icfs(
                teff=float(teff), te=float(te), ne=float(ne),
                o_plus=float(o_plus), o_plusplus=float(o_pp),
                he_plus=float(he_plus), he_plusplus=float(he_pp),
                teff_err=float(teff_sigma), te_err=float(te_sigma), ne_err=float(ne_sigma),
                o_plus_err=float(o_plus_sig or 0.0), o_plusplus_err=float(o_pp_sig or 0.0),
                he_plus_err=float(he_plus_sig or 0.0), he_plusplus_err=float(he_pp_sig or 0.0),
                atomic_data_root=args.atomic_data_root,
                error_method="mc", mc_mode=mc_mode,
                calib_nsample=int(args.mc_calibration_samples), nsample=int(args.samples),
                sample_distribution="normal", ci=68, seed=int(args.seed),
                solver=args.solver, pie_cpp_lib=args.cpp_lib,
                hheo_grid_size=int(args.hheo_grid_size), two_zone_nhigh=int(args.two_zone_nhigh),
                mc_reuse_rate_grid_cache=True,
                return_samples=True, return_diagnostics=True,
            )
            wall = time.perf_counter() - t0
            write_samples_csv(csv_path, result.samples)
            data = data_from_result(result, wall)
            json_path.write_text(json.dumps(data, indent=2, sort_keys=True))
            rc = 0
        except Exception as exc:
            wall = time.perf_counter() - t0
            data = None
            rc = 1
            if args.verbose:
                print(f"failed after {wall:.6f} s: {exc}")
        status = "ok" if rc == 0 and data else "failed"
        times = summary_times(data, wall)
        stats = elem_stats(data)

        row = {
            "png": png, "object": obj, "te_label": te_label, "status": status,
            "teff": teff, "te": te, "ne": ne,
            "te_sigma": te_sigma, "ne_sigma": ne_sigma, "teff_sigma": teff_sigma,
            "o_plus": o_plus, "o_plusplus": o_pp,
            "he_plus": he_plus, "he_plusplus": he_pp,
            "R_O": R_O, "R_He": R_He,
            "runtime_s": times.get("runtime_s"),
            "execution_time_s": times.get("execution_time_s"),
            "wall_runtime_s": wall,
            "n_ok": times.get("n_ok"), "n_failed": times.get("n_failed"),
            "references_available": ";".join(f"{e}:{','.join(sorted(ref_icfs.get(e,{})))}" for e in ELEMENTS if ref_icfs.get(e)),
        }
        final_stats: Dict[str, Dict[str, object]] = {}
        validity_info: Dict[str, Tuple[bool, str]] = {}
        for elem in ELEMENTS:
            sc = stats.get(elem, {})
            fsc, eligible, v_reason = apply_validity_to_stat(elem, sc, R_O, R_He, args.apply_validity_limits)
            final_stats[elem] = fsc
            validity_info[elem] = (eligible, v_reason)
            row[f"icf_{elem}_median"] = fsc.get("median")
            row[f"icf_{elem}_ci_low"] = fsc.get("ci_low")
            row[f"icf_{elem}_ci_high"] = fsc.get("ci_high")
            row[f"icf_{elem}_solver_validity_eligible"] = eligible
            row[f"icf_{elem}_validity_reason"] = v_reason

        finite_elements = [elem for elem in ELEMENTS if finite_number(final_stats.get(elem, {}).get("median"))]
        if status == "ok" and not finite_elements:
            status = "no_valid_mc_icfs"
            row["status"] = status
            row["reason"] = "no_finite_icf_medians"

        summary_rows.append(row)

        if status != "ok":
            print(f"status={status} wall={wall:.3g}s reason={row.get('reason', '')}")
            continue

        for elem in ELEMENTS:
            sc = final_stats.get(elem, stats.get(elem, {}))
            med = sc.get("median")
            ci_lo = sc.get("ci_low")
            ci_hi = sc.get("ci_high")
            eligible, v_reason = validity_info.get(elem, validity_reason(elem, R_O, R_He, args.apply_validity_limits))
            if not finite_number(med):
                continue
            for ref, (ref_val, ref_sig) in sorted(ref_icfs.get(elem, {}).items()):
                ratio = float(med) / ref_val if ref_val not in (None, 0) else None
                comp = {
                    "png": png, "object": obj, "te_label": te_label,
                    "element": elem, "reference": ref,
                    "model_icf_median": med,
                    "model_icf_ci_low": ci_lo,
                    "model_icf_ci_high": ci_hi,
                    "reference_icf": ref_val,
                    "reference_sigma": ref_sig,
                    "model_over_reference": ratio,
                    "log10_model_over_reference": math.log10(ratio) if ratio and ratio > 0 else None,
                    "R_O": R_O, "R_He": R_He,
                    "element_solver_validity_eligible": eligible,
                    "element_validity_reason": v_reason,
                    "preferred_reference": pref_map.get(elem, ""),
                    "is_preferred_reference": ref == pref_map.get(elem),
                }
                comp_rows.append(comp)
                if comp["is_preferred_reference"] and eligible:
                    pref_rows.append(comp.copy())

        print(f"status=ok runtime={times.get('runtime_s'):.6g}s wall={wall:.6g}s n_ok={times.get('n_ok')} refs={sum(len(ref_icfs.get(e,{})) for e in ELEMENTS)}")
        n_run += 1
        if args.max_objects and n_run >= args.max_objects:
            break

    def write_csv(path: Path, rows: List[Dict[str, object]]) -> None:
        if not rows:
            path.write_text("")
            return
        keys: List[str] = []
        for r in rows:
            for k in r:
                if k not in keys:
                    keys.append(k)
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader(); w.writerows(rows)

    summary_path = Path(args.summary_csv)
    comp_path = Path(args.comparison_csv)
    pref_path = Path(args.preferred_csv)
    write_csv(summary_path, summary_rows)
    write_csv(comp_path, comp_rows)
    write_csv(pref_path, pref_rows)

    ok = [r for r in summary_rows if r.get("status") == "ok"]
    print("\nCached MC reference benchmark complete")
    print("-------------------------------------")
    print(f"objects ok/rows : {len(ok)} / {len(summary_rows)}")
    print(f"comparison rows : {len(comp_rows)}")
    print(f"preferred rows  : {len(pref_rows)}")
    if ok:
        rt = [float(r["runtime_s"]) for r in ok if r.get("runtime_s") not in (None, "")]
        if rt:
            print(f"runtime median  : {sorted(rt)[len(rt)//2]:.6g} s")
            print(f"runtime total   : {sum(rt):.6g} s")
    print(f"summary CSV     : {summary_path}")
    print(f"comparison CSV  : {comp_path}")
    print(f"preferred CSV   : {pref_path}")
    print(f"per-object dirs : {outdir}")

    if tmp is not None:
        tmp.cleanup()


if __name__ == "__main__":
    main()
