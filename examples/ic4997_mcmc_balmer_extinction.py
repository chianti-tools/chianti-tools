#!/usr/bin/env python3
"""IC 4997 multi-Balmer c(Hbeta) benchmark.

This example reproduces the style of the extinction analysis in Danehkar &
Parthasarathy (2022, MNRAS, 514, 1217).  It estimates c(Hbeta) from multiple
observed Balmer lines relative to Hbeta using H I Case-B Storey & Hummer (1995)
predictions and the default Galactic Seaton/Howarth reddening law.

Example command:
  python examples/ic4997_mcmc_balmer_extinction.py tablea1.dat table3.dat \
      --nsample 10000 --ci 90

CDS/VizieR data:
  https://doi.org/10.26093/cds/vizier.75141217
  https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/514/1217
"""
from __future__ import annotations

import argparse
import math
import time
from pathlib import Path
from typing import Any

import numpy as np

from chianti_tools import ext, rc


def _split_row(line: str) -> list[str]:
    return [x.strip() for x in line.rstrip("\n").split("|")]


def read_tablea1_balmer(path: str | Path, *, name: str = "IC 4997") -> list[dict[str, Any]]:
    """Read observed Balmer fluxes from tablea1.dat."""

    rows: list[dict[str, Any]] = []
    for raw in Path(path).read_text(errors="replace").splitlines():
        parts = _split_row(raw)
        if len(parts) < 12:
            continue
        obj = parts[1].strip()
        if name and obj != name:
            continue
        ion = parts[4].strip()
        mult = parts[11].strip()
        if not (ion.startswith("H") and mult.startswith("H") and mult[1:].isdigit()):
            continue
        try:
            n_upper = int(mult[1:])
            if n_upper == 4:  # Hbeta denominator
                continue
            wave = float(parts[3])
            flux = float(parts[6])
            e_percent = float(parts[7])
        except Exception:
            continue
        # The IC 4997 paper did not use saturated Halpha.  The CDS table3
        # comparison contains B17, B15, B13, B12, B11, B10, B9, B7, B6, B5.
        if n_upper == 3:
            continue
        rows.append({
            "wavelength": wave,
            "n_upper": n_upper,
            "label": f"B{n_upper}",
            "observed": flux,
            "err": e_percent,
            "err_is_percent": True,
        })
    rows.sort(key=lambda r: r["wavelength"])
    return rows


def read_table3_extinction(path: str | Path, *, name: str = "IC 4997") -> dict[str, dict[str, Any]]:
    """Read published c(Hbeta) values from table3.dat."""

    out: dict[str, dict[str, Any]] = {}
    for raw in Path(path).read_text(errors="replace").splitlines():
        parts = _split_row(raw)
        if len(parts) < 9:
            continue
        obj = parts[1].strip()
        if name and obj != name:
            continue
        line = parts[2].strip()
        mult = parts[4].strip() if len(parts) > 4 else ""
        label = "Mean" if line == "H I Mean" else mult
        try:
            wave = float(parts[3]) if parts[3].strip() else math.nan
        except Exception:
            wave = math.nan
        try:
            weight = int(parts[5]) if parts[5].strip() else 0
        except Exception:
            weight = 0
        out[label] = {
            "line": line,
            "wavelength": wave,
            "weight": weight,
            "value": float(parts[6]),
            "err_minus": abs(float(parts[7])),
            "err_plus": abs(float(parts[8])),
        }
    return out


def _fmt_ext(value: float, em: float | None, ep: float | None) -> str:
    if em is None or ep is None or not np.isfinite(em) or not np.isfinite(ep):
        return f"{value:9.5f}"
    return f"{value:9.5f} -{em:8.5f} +{ep:8.5f}"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tablea1", help="CDS tablea1.dat observed/dereddened line list")
    p.add_argument("table3", help="CDS table3.dat published Balmer extinctions")
    p.add_argument("--name", default="IC 4997", help="object name to select")
    p.add_argument("--temperature", type=float, default=17990.0, help="Te for H I Case-B predictions [K]")
    p.add_argument("--density", type=float, default=30400.0, help="ne for H I Case-B predictions [cm^-3]")
    p.add_argument("--nsample", type=int, default=10000)
    p.add_argument("--sample-distribution", choices=("normal", "uniform"), default="normal")
    p.add_argument("--ci", type=float, default=90.0)
    p.add_argument("--keep-samples", action="store_true")
    p.add_argument("--seed", type=int, default=12345)
    p.add_argument("--law", default="GAL", help="reddening law; GAL is Seaton/Howarth")
    p.add_argument("--balmer-set", choices=("short", "full", "strong", "ic4997", "selected"), default="short",
                   help="Balmer-line set: short/ic4997 matches the published IC 4997 table3 subset; full uses all available Balmer lines from the pyEQUIB ext_list-style list; selected uses --balmer-wavelengths")
    p.add_argument("--balmer-wavelengths", default=None,
                   help="comma-separated custom Balmer wavelengths to use, e.g. 3697.15,3711.97,4340.47")
    p.add_argument("--line-match-tolerance", type=float, default=1.0, help="wavelength matching tolerance [Angstrom]")
    p.add_argument("--include-halpha", action="store_true", help="include Halpha/B3 when selected or present; disabled by default because Halpha was saturated in IC 4997")
    p.add_argument("--rc-root", default=None, help="path to rc_data; optional if configured")
    args = p.parse_args(argv)

    t0 = time.perf_counter()
    balmer_all = read_tablea1_balmer(args.tablea1, name=args.name)
    selected_waves = None
    if args.balmer_set == "selected":
        if not args.balmer_wavelengths:
            raise SystemExit("--balmer-set selected requires --balmer-wavelengths")
        selected_waves = [float(x) for x in args.balmer_wavelengths.replace(";", ",").split(",") if x.strip()]
    balmer = ext.filter_balmer_lines(
        balmer_all,
        line_set=("short" if args.balmer_set == "selected" else args.balmer_set),
        wavelengths=selected_waves,
        tolerance=args.line_match_tolerance,
        include_halpha=args.include_halpha,
    )
    published = read_table3_extinction(args.table3, name=args.name)
    h_i = rc.read_h_i_aeff(rc_root=args.rc_root, case="b", atomneb_compatible=True)
    result = ext.c_hbeta_from_balmer_multi(
        balmer,
        temperature=args.temperature,
        density=args.density,
        h_i_aeff_data=h_i,
        ext_law=args.law,
        error_method="mc",
        nsample=args.nsample,
        sample_distribution=args.sample_distribution,
        ci=args.ci,
        random_seed=args.seed,
        keep_samples=args.keep_samples,
    )

    print("IC 4997 multi-Balmer c(Hbeta) Monte Carlo benchmark")
    print("-----------------------------------------------------")
    print(f"tablea1     : {args.tablea1}")
    print(f"table3      : {args.table3}")
    print(f"object      : {args.name}")
    print(f"Balmer set  : {args.balmer_set}")
    if selected_waves is not None:
        print("selected λ  : " + ", ".join(f"{w:.2f}" for w in selected_waves))
    print(f"Balmer lines: {len(result.lines or [])}")
    print(f"temperature : {args.temperature:g} K")
    print(f"density     : {args.density:g} cm^-3")
    print(f"law         : {args.law} (Seaton/Howarth Galactic law for GAL)")
    print(f"nsample     : {args.nsample}")
    print(f"distribution: {args.sample_distribution}")
    print(f"ci          : {args.ci:g}%")
    print(f"keep_samples: {args.keep_samples}")
    print("backend     : NumPy H I Case-B interpolation; no C++/Fortran solver")
    print()
    print("Comparison with published table3 Balmer extinctions")
    print("----------------------------------------------------")
    print(f"{'Line':<6} {'wave':>9} {'wgt':>4} {'chianti-tools MC':>31} {'Published table3':>31} {'Delta':>10} {'samples':>8}")
    print("-" * 104)
    nsamp = 0 if result.samples is None else len(result.samples)
    for row in result.lines or []:
        label = str(row["label"]).replace("H", "B")
        pub = published.get(label, {})
        cval = float(row["c_hbeta"])
        # Per-line uncertainty from flux MC only.
        single = ext.c_hbeta_from_balmer_multi(
            [row],
            temperature=args.temperature,
            density=args.density,
            h_i_aeff_data=h_i,
            ext_law=args.law,
            error_method="mc",
            nsample=args.nsample,
            sample_distribution=args.sample_distribution,
            ci=args.ci,
            random_seed=args.seed,
            keep_samples=False,
        )
        pubtxt = ""
        delta = math.nan
        wgt = int(round(row["weight"] / max(result.weights) * 40)) if result.weights is not None and max(result.weights) > 0 else 0
        if pub:
            pubtxt = _fmt_ext(pub["value"], pub["err_minus"], pub["err_plus"])
            delta = single.value - pub["value"]
            wgt = pub.get("weight", wgt)
        else:
            pubtxt = "--"
        print(f"{label:<6} {row['wavelength']:9.2f} {wgt:4d} {_fmt_ext(single.value, single.err_minus, single.err_plus):>31} {pubtxt:>31} {delta:+10.5f} {0:8d}")
    pub_mean = published.get("Mean", {})
    delta = result.value - pub_mean.get("value", math.nan) if pub_mean else math.nan
    pubtxt = _fmt_ext(pub_mean["value"], pub_mean["err_minus"], pub_mean["err_plus"]) if pub_mean else "--"
    print("-" * 104)
    print(f"{'Mean':<6} {'':>9} {'':>4} {_fmt_ext(result.value, result.err_minus, result.err_plus):>31} {pubtxt:>31} {delta:+10.5f} {nsamp:8d}")
    print()
    print("Notes")
    print("-----")
    print("* Observed Balmer fluxes are read from tablea1.dat on the F(Hbeta)=100 scale.")
    print("* Use --balmer-set full for all available Balmer lines, --balmer-set short/ic4997 for the")
    print("  published IC 4997 subset, or --balmer-set selected --balmer-wavelengths ... for a custom list.")
    print("* Halpha is not used by default, matching the IC 4997 analysis where Halpha was saturated;")
    print("  pass --include-halpha to include it when appropriate.")
    print("* Intrinsic ratios use H I Case-B Storey & Hummer (1995) data from rc_data.")
    print("* The weighted mean uses weights proportional to predicted intrinsic Balmer intensities.")
    print("* Download data from https://doi.org/10.26093/cds/vizier.75141217 or")
    print("  https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/514/1217")
    print(f"* Elapsed time: {time.perf_counter() - t0:.3f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
