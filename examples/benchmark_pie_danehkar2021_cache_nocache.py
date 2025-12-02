#!/usr/bin/env python3
"""Benchmark PIE-ICF MC cache versus no-cache for Danehkar et al. (2021).

For each usable object, this example calls ``chianti_tools.pie.calc_icfs`` twice
with the same seed and inputs:

1. cache enabled via ``mc_reuse_rate_grid_cache=True``;
2. cache disabled via ``mc_reuse_rate_grid_cache=False``.

It compares the cached and non-cached MC median/CI ICF outputs and measures the
speed-up.  The intended benchmark keeps physical conditions fixed
(``Teff``, ``Te``, and ``ne`` uncertainties set to zero) while propagating ionic
abundance uncertainties.  Missing He++ is treated as a non-detection
(``He++=0``) by default, matching the catalog reference runner.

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

    python benchmark_pie_danehkar2021_cache_nocache.py \
      --catalog-path ./J_ApJS_257_58 \
      --solver cpp \
      --mc-mode solution_resample \
      --mc-calibration-samples 200 \
      --samples 5000 \
      --te-choice nii \
      --ne-choice auto \
      --summary-csv mc_cache_benchmark_summary.csv \
      --element-csv mc_cache_benchmark_elements.csv \
      --output-dir mc_cache_benchmark_outputs

``--atomic-data-root`` is optional.  By default, ``chianti_tools.pie`` searches
for the bundled/source-tree ``atomic`` directory and the packaged ``libctpie``
backend automatically.  Specify ``--atomic-data-root`` or ``--cpp-lib`` only
when benchmarking an external atomic-data tree or a non-standard backend build.

Benchmark interpretation
------------------------
A correct cache benchmark should give identical cached and non-cached ICF
medians/CIs for the same seed and fixed physical conditions.  The reported
``max_abs_rel_diff_median`` should therefore be zero or at roundoff level.  Large
speed-ups are expected because the no-cache run rebuilds the PIE rate grid for
many MC calibration draws.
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
    """Return a symmetric sigma from lower/upper errors when available."""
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


def choose_te(diag: Mapping[Tuple[str, str], Tuple[float, Optional[float]]], choice: str, missing_mode: str, typical_te: float) -> Tuple[str, Optional[float], Optional[float]]:
    choice_l = choice.lower()
    labels = {
        "nii": "[N II]", "n_ii": "[N II]", "low": "[N II]",
        "oiii": "[O III]", "o_iii": "[O III]", "high": "[O III]",
    }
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
    aliases = {
        "sii": "[S II]", "s_ii": "[S II]", "low": "[S II]",
        "oii": "[O II]", "o_ii": "[O II]",
        "cliii": "[Cl III]", "cl_iii": "[Cl III]",
        "ariv": "[Ar IV]", "ar_iv": "[Ar IV]", "high": "[Ar IV]",
    }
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


def main() -> None:
    ap = argparse.ArgumentParser(description="Benchmark cache vs no-cache MC for all usable Danehkar+2021 objects.")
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
    ap.add_argument("--fixed-physical-conditions", action="store_true", default=True,
                    help="Set Teff/Te/ne sigmas to zero. Default true for cache benchmarking.")
    ap.add_argument("--physical-condition-sigmas", action="store_true",
                    help="Use Te/ne uncertainties from catalog where available; Teff sigma remains default 0 unless --teff-sigma is set.")
    ap.add_argument("--teff-sigma", type=float, default=0.0)
    ap.add_argument("--output-dir", default="mc_cache_benchmark_outputs")
    ap.add_argument("--summary-csv", default="mc_cache_benchmark_summary.csv")
    ap.add_argument("--element-csv", default="mc_cache_benchmark_elements.csv")
    ap.add_argument("--objects", default="", help="Comma-separated object-name or PNG substring filters.")
    ap.add_argument("--max-objects", type=int, default=0)
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()
    args.atomic_data_root = normalize_optional_path_arg(args.atomic_data_root)
    args.cpp_lib = normalize_optional_path_arg(args.cpp_lib)

    catalog_root, tmp = catalog_root_from_path(Path(args.catalog_path))
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    table1 = parse_table1(catalog_root)
    table6 = parse_table6(catalog_root)
    table13 = parse_table13(catalog_root)

    filters = [x.strip().lower() for x in args.objects.split(",") if x.strip()]

    summary_rows: List[Dict[str, object]] = []
    elem_rows: List[Dict[str, object]] = []
    n_run = 0

    for key, meta in table1.items():
        png, obj = key
        full_label = f"{png} {obj}"
        if filters and not any(f in png.lower() or f in obj.lower() or f in full_label.lower() for f in filters):
            continue
        diag = table6.get(key, {})
        abund = table13.get(key, {})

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

        base = safe_name(f"{png}_{obj}_{te_label}")
        object_out = outdir / base
        object_out.mkdir(parents=True, exist_ok=True)

        def run_calc(cache: bool) -> Tuple[int, float, str, Optional[dict]]:
            tag = "cache" if cache else "nocache"
            csv_path = object_out / f"{base}_{tag}_samples.csv"
            json_path = object_out / f"{base}_{tag}_summary.json"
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
                    mc_reuse_rate_grid_cache=bool(cache),
                    return_samples=True, return_diagnostics=True,
                )
                wall = time.perf_counter() - t0
                write_samples_csv(csv_path, result.samples)
                data = data_from_result(result, wall)
                json_path.write_text(json.dumps(data, indent=2, sort_keys=True))
                if args.verbose:
                    print(f"{tag}: wall runtime {wall:.6f} s")
                return 0, wall, "", data
            except Exception as exc:
                wall = time.perf_counter() - t0
                if args.verbose:
                    print(f"{tag} failed after {wall:.6f} s: {exc}")
                return 1, wall, str(exc), None

        print(f"\n=== {full_label} Te={te_label} ===")
        rc_c, wall_c, out_c, data_c = run_calc(True)
        rc_n, wall_n, out_n, data_n = run_calc(False)

        status = "ok" if rc_c == 0 and rc_n == 0 and data_c and data_n else "failed"
        times_c = summary_times(data_c, wall_c)
        times_n = summary_times(data_n, wall_n)
        speed = (times_n.get("runtime_s") or wall_n) / (times_c.get("runtime_s") or wall_c) if (times_c.get("runtime_s") or wall_c) else math.nan

        stats_c = elem_stats(data_c)
        stats_n = elem_stats(data_n)
        finite_pairs = [
            elem for elem in ELEMENTS
            if finite_number(stats_c.get(elem, {}).get("median"))
            and finite_number(stats_n.get(elem, {}).get("median"))
        ]
        status_reason = ""
        if status == "ok" and not finite_pairs:
            status = "no_valid_mc_icfs"
            status_reason = "no_finite_cache_or_nocache_icf_medians"
        max_rel = 0.0
        max_elem = ""
        for elem in ELEMENTS:
            sc = stats_c.get(elem, {})
            sn = stats_n.get(elem, {})
            med_c = sc.get("median")
            med_n = sn.get("median")
            rel = None
            if med_c is not None and med_n is not None and med_n != 0:
                rel = abs(float(med_c) - float(med_n)) / abs(float(med_n))
                if rel > max_rel:
                    max_rel = rel
                    max_elem = elem
            elem_rows.append({
                "png": png, "object": obj, "te_label": te_label, "element": elem,
                "cache_median": med_c, "nocache_median": med_n,
                "abs_rel_diff_median": rel,
                "cache_ci_low": sc.get("ci_low"), "cache_ci_high": sc.get("ci_high"),
                "nocache_ci_low": sn.get("ci_low"), "nocache_ci_high": sn.get("ci_high"),
            })

        row = {
            "png": png, "object": obj, "te_label": te_label, "status": status,
            "teff": teff, "te": te, "ne": ne,
            "o_plus": o_plus, "o_plusplus": o_pp,
            "he_plus": he_plus, "he_plusplus": he_pp,
            "R_O": o_pp / o_plus if o_plus else None,
            "R_He": he_pp / he_plus if he_plus else None,
            "cache_runtime_s": times_c.get("runtime_s"),
            "nocache_runtime_s": times_n.get("runtime_s"),
            "cache_execution_time_s": times_c.get("execution_time_s"),
            "nocache_execution_time_s": times_n.get("execution_time_s"),
            "cache_wall_runtime_s": wall_c,
            "nocache_wall_runtime_s": wall_n,
            "speedup_nocache_over_cache": speed,
            "cache_n_ok": times_c.get("n_ok"),
            "nocache_n_ok": times_n.get("n_ok"),
            "cache_n_failed": times_c.get("n_failed"),
            "nocache_n_failed": times_n.get("n_failed"),
            "max_abs_rel_diff_median": max_rel,
            "max_diff_element": max_elem,
            "reason": status_reason or None,
        }
        summary_rows.append(row)
        print(f"status={status} cache={row['cache_runtime_s']:.6g}s nocache={row['nocache_runtime_s']:.6g}s speedup={speed:.2f} max_rel_diff={max_rel:.3e} ({max_elem})")
        if status_reason:
            print(f"  reason={status_reason}")

        n_run += 1
        if args.max_objects and n_run >= args.max_objects:
            break

    # Write outputs.
    summary_path = Path(args.summary_csv)
    elem_path = Path(args.element_csv)
    if summary_rows:
        keys = []
        for r in summary_rows:
            for k in r:
                if k not in keys:
                    keys.append(k)
        with summary_path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader(); w.writerows(summary_rows)
    if elem_rows:
        keys = list(elem_rows[0].keys())
        with elem_path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader(); w.writerows(elem_rows)

    ok_rows = [r for r in summary_rows if r.get("status") == "ok"]
    if ok_rows:
        sp = [float(r["speedup_nocache_over_cache"]) for r in ok_rows if r.get("speedup_nocache_over_cache") not in (None, "") and math.isfinite(float(r["speedup_nocache_over_cache"]))]
        diffs = [float(r["max_abs_rel_diff_median"]) for r in ok_rows if r.get("max_abs_rel_diff_median") not in (None, "")]
        print("\nCatalog MC cache benchmark complete")
        print("-----------------------------------")
        print(f"objects run      : {len(ok_rows)} ok / {len(summary_rows)} total rows")
        if sp:
            print(f"speedup median   : {sorted(sp)[len(sp)//2]:.3g}x")
            print(f"speedup min/max  : {min(sp):.3g}x / {max(sp):.3g}x")
        if diffs:
            print(f"max median diff  : {max(diffs):.3e}")
        print(f"summary CSV      : {summary_path}")
        print(f"element CSV      : {elem_path}")
        print(f"per-object output: {outdir}")
    else:
        print("No successful object benchmarks.")
        print(f"summary CSV: {summary_path}")

    if tmp is not None:
        tmp.cleanup()


if __name__ == "__main__":
    main()
