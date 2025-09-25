#!/usr/bin/env python3
"""Demonstrate ORL ionic-abundance Monte Carlo propagation.

This example is the recombination-line counterpart of
``cel_abundance_monte_carlo.py``.  It samples synthetic uncertainties in
line intensity, H-beta intensity, electron temperature, and electron density,
then propagates them through the generic ``rc.calc_abund_rl(...)`` dispatcher.

The example uses ionic-abundance labels such as ``He+``, ``O++``, and
``N2+``.  For heavy-element ORLs, the label names the recombining ion
abundance: O II lines measure O++/H+, N II lines measure N2+/H+, C II lines
measure C++/H+, C III lines measure C3+/H+, and N III lines measure N3+/H+.

O++ defaults to the Storey, Sochi & Bastin (2017) O II source (SSB17), and
N2+ defaults to Fang, Storey & Liu (2013) N II source (FSL13).  Alternative
sources can be selected with the ``source`` entry in the line list or via the
command-line ``--o-ii-source`` and ``--n-ii-source`` options.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from typing import Iterable

import numpy as np

import chianti_tools as ct
from chianti_tools import rc


@dataclass(frozen=True)
class ORLLine:
    ion: str
    wavelength: float
    line_flux: float
    line_err: float
    source: str | None = None
    label: str | None = None



@dataclass
class ORLLineCache:
    """Preloaded atomic data for one ORL line/source.

    The first version of this example intentionally used the public generic
    dispatcher for every MC draw.  That is simple but slow because data readers
    may be called repeatedly.  This cache keeps the example pedagogical while
    making the MC loop use preloaded rc_data objects.
    """

    source: str | None
    kwargs: dict


def _normalize_ion_label(ion: str) -> str:
    return str(ion).strip().lower().replace(" ", "").replace("_", "")


def _line_source(line: ORLLine, o_ii_source: str, n_ii_source: str) -> str | None:
    source = line.source
    key = _normalize_ion_label(line.ion)
    if source is None and key in {"o++", "o2+"}:
        source = o_ii_source
    if source is None and key in {"n2+", "n++"}:
        source = n_ii_source
    return source


def _prepare_orl_line_cache(line: ORLLine, *, h_i_aeff_data, o_ii_source: str, n_ii_source: str) -> ORLLineCache:
    """Load source-specific ORL atomic data once for a line.

    This avoids re-reading H I and metal/He recombination tables inside every
    Monte Carlo sample.  It keeps the numerical path identical to the public
    rc.calc_abund_* functions, but passes preloaded data objects through.
    """

    source = _line_source(line, o_ii_source, n_ii_source)
    key = _normalize_ion_label(line.ion)
    kwargs = {"h_i_aeff_data": h_i_aeff_data}

    if key in {"he+", "he1", "hei"}:
        kwargs["he_i_aeff_data"] = rc.read_he_i_aeff(source=source or "PFSD13")
    elif key in {"he++", "he2+", "heii"}:
        # SH95 is the default for He II 4686.  PPB91 uses a separate line table.
        chosen = str(source or "SH95").strip().lower()
        if chosen in {"ppb91", "ppb", "pequignot1991"}:
            kwargs["he_ii_line_data"] = rc.read_he_ii_line_data()
        else:
            # Use the native chianti-tools SH95 Case-B reader object.
            # Do not use the AtomNeb-compatible compact array here: the direct
            # abundance path for He II 4686 is Case B, and the cached path must
            # carry the same native metadata so _sh95_emissivity reconstructs
            # the correct temperature/density grid.
            kwargs["he_ii_aeff_data"] = rc.read_he_ii_aeff(case="b")
    elif key in {"c++", "c2+", "cii"}:
        kwargs["c_ii_rc_data"] = rc.read_c_ii_rc_data()
    elif key in {"c3+", "c+++", "ciii"}:
        kwargs["c_iii_rc_data"] = rc.read_c_iii_rc_data(source=source or "PPB91")
    elif key in {"n2+", "n++", "nii"}:
        src = str(source or "FSL13").strip().lower()
        if src in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
            n_data, n_br = rc.read_n_ii_rc_data()
            kwargs["n_ii_rc_data"] = n_data
            kwargs["n_ii_rc_br"] = n_br
        else:
            kwargs["n_ii_rc_data"] = rc.read_n_ii_fsl13_data()
    elif key in {"n3+", "n+++", "niii"}:
        kwargs["n_iii_rc_data"] = rc.read_n_iii_rc_data(source=source or "PPB91")
    elif key in {"o++", "o2+", "oii"}:
        src = str(source or "SSB17").strip().lower()
        if src in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
            o_data, o_br = rc.read_o_ii_rc_data()
            kwargs["o_ii_rc_data"] = o_data
            kwargs["o_ii_rc_br"] = o_br
        else:
            kwargs["o_ii_rc_data"] = rc.read_o_ii_ssb17_data(o_ii_source=source or "SSB17")
    return ORLLineCache(source=source, kwargs=kwargs)


def _calc_orl_abundance_scalar(line: ORLLine, *, temperature: float, density: float, hbeta_flux: float, source: str | None, cache_kwargs: dict | None = None) -> float:
    """Evaluate one nominal ORL abundance, optionally using preloaded cache data."""

    kwargs = dict(cache_kwargs or {})
    return float(rc.calc_abund_rl(
        line.ion,
        float(temperature),
        float(density),
        line.wavelength,
        line_flux=float(line.line_flux),
        hbeta_flux=float(hbeta_flux),
        source=source,
        **kwargs,
    ))


def _check_cached_abundance_matches_direct(
    line: ORLLine,
    *,
    temperature: float,
    density: float,
    hbeta_flux: float,
    cache: ORLLineCache,
    rtol: float = 1.0e-10,
    atol: float = 1.0e-30,
) -> tuple[float, float, float]:
    """Return direct/cached nominal abundances and raise on disagreement."""

    direct = _calc_orl_abundance_scalar(
        line,
        temperature=temperature,
        density=density,
        hbeta_flux=hbeta_flux,
        source=cache.source,
        cache_kwargs=None,
    )
    cached = _calc_orl_abundance_scalar(
        line,
        temperature=temperature,
        density=density,
        hbeta_flux=hbeta_flux,
        source=cache.source,
        cache_kwargs=cache.kwargs,
    )
    diff = abs(cached - direct)
    scale = max(abs(direct), atol)
    if diff > atol + rtol * scale:
        label = line.label or f"{line.wavelength:.2f}"
        raise RuntimeError(
            f"Cached ORL abundance path disagrees with direct path for {line.ion} {label}: "
            f"direct={direct:.16e}, cached={cached:.16e}, rel={diff / scale:.3e}."
        )
    return direct, cached, diff


def _sample_symmetric(value: float, err: float, nsample: int, rng: np.random.Generator, distribution: str) -> np.ndarray:
    value = float(value)
    err = abs(float(err))
    if err == 0.0:
        return np.full(nsample, value, dtype=float)
    if distribution == "uniform":
        samples = rng.uniform(value - err, value + err, size=nsample)
    else:
        samples = rng.normal(value, err, size=nsample)
    return np.clip(samples, 0.0, None)


def _summarize(samples: np.ndarray, ci: float) -> tuple[float, float, float]:
    samples = np.asarray(samples, dtype=float)
    samples = samples[np.isfinite(samples)]
    if samples.size == 0:
        return float("nan"), float("nan"), float("nan")
    alpha = (100.0 - float(ci)) / 2.0
    lo, med, hi = np.percentile(samples, [alpha, 50.0, 100.0 - alpha])
    return float(med), float(med - lo), float(hi - med)


def _calc_orl_abundance_mc(
    line: ORLLine,
    *,
    te_samples: np.ndarray,
    ne_samples: np.ndarray,
    hbeta_samples: np.ndarray,
    nsample: int,
    ci: float,
    distribution: str,
    rng: np.random.Generator,
    keep_samples: bool,
    cache: ORLLineCache,
) -> ct.DiagnosticResult:
    flux_samples = _sample_symmetric(line.line_flux, line.line_err, nsample, rng, distribution)
    abund_samples = np.empty(nsample, dtype=float)

    # The MC loop still uses the public rc.calc_abund_rl dispatcher, but all
    # heavy data objects are passed in through cache.kwargs.  This avoids the
    # repeated rc_data file reads that made the first example very slow.
    for i in range(nsample):
        abund_samples[i] = rc.calc_abund_rl(
            line.ion,
            float(te_samples[i]),
            float(ne_samples[i]),
            line.wavelength,
            line_flux=float(flux_samples[i]),
            hbeta_flux=float(hbeta_samples[i]),
            source=cache.source,
            **cache.kwargs,
        )

    value, err_minus, err_plus = _summarize(abund_samples, ci)
    return ct.DiagnosticResult(
        value=value,
        err_minus=err_minus,
        err_plus=err_plus,
        unit=None,
        samples=abund_samples if keep_samples else None,
        ratio=float(line.line_flux) / 100.0,
        ratio_samples=flux_samples / hbeta_samples if keep_samples else None,
        info={
            "ion": line.ion,
            "wavelength": line.wavelength,
            "source": cache.source,
            "line_flux": line.line_flux,
            "line_err": line.line_err,
            "hbeta_flux": 100.0,
            "ci": ci,
            "sample_distribution": distribution,
        },
    )

def _default_lines() -> list[ORLLine]:
    return [
        ORLLine("He+", 5875.66, 12.0, 0.4, source="PFSD13", label="He I 5876"),
        ORLLine("He++", 4686.0, 0.40, 0.03, source="SH95", label="He II 4686"),
        ORLLine("C++", 6151.43, 0.028, 0.004, source="rc_collection", label="C II 6151"),
        ORLLine("C3+", 4647.42, 0.030, 0.004, source="PPB91", label="C III 4647"),
        ORLLine("N2+", 5679.56, 0.35, 0.03, source=None, label="N II 5679"),
        ORLLine("N3+", 4640.64, 0.040, 0.006, source="PPB91", label="N III 4641"),
        ORLLine("O++", 4649.13, 1.20, 0.10, source=None, label="O II 4649"),
    ]


def _print_sources() -> None:
    print("Available ORL source families:")
    try:
        for ion, sources in rc.available_rl_sources().items():
            print(f"  {ion:6s}: {', '.join(sources)}")
    except Exception as exc:
        print(f"  could not list sources: {exc}")


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Synthetic ORL ionic-abundance Monte Carlo example.")
    parser.add_argument("--temperature", type=float, default=10000.0, help="Nominal electron temperature in K.")
    parser.add_argument("--temperature-err", type=float, default=500.0, help="Symmetric 1-sigma or half-width Te uncertainty.")
    parser.add_argument("--density", type=float, default=5000.0, help="Nominal electron density in cm^-3.")
    parser.add_argument("--density-err", type=float, default=1000.0, help="Symmetric 1-sigma or half-width density uncertainty.")
    parser.add_argument("--hbeta-flux", type=float, default=100.0, help="Nominal H-beta intensity normalization.")
    parser.add_argument("--hbeta-err", type=float, default=2.0, help="Symmetric H-beta uncertainty.")
    parser.add_argument("--nsample", type=int, default=1000, help="Number of Monte Carlo samples.")
    parser.add_argument("--sample-distribution", choices=["normal", "uniform"], default="normal")
    parser.add_argument("--ci", type=float, default=68.0, help="Central confidence interval percentage.")
    parser.add_argument("--seed", type=int, default=123, help="Random seed.")
    parser.add_argument("--keep-samples", action="store_true", help="Keep sample arrays in returned DiagnosticResult objects.")
    parser.add_argument("--o-ii-source", default="SSB17", help="O II source for O++ ORL abundance; default SSB17.")
    parser.add_argument("--n-ii-source", default="FSL13", help="N II source for N2+ ORL abundance; default FSL13.")
    parser.add_argument("--list-sources", action="store_true", help="Print supported ORL sources before running.")
    parser.add_argument("--no-cache-check", action="store_true", help="Skip direct-vs-cached nominal abundance consistency checks.")
    args = parser.parse_args(list(argv) if argv is not None else None)

    if args.nsample <= 0:
        raise ValueError("--nsample must be positive")

    rng = np.random.default_rng(args.seed)
    te_samples = _sample_symmetric(args.temperature, args.temperature_err, args.nsample, rng, args.sample_distribution)
    ne_samples = _sample_symmetric(args.density, args.density_err, args.nsample, rng, args.sample_distribution)
    hbeta_samples = _sample_symmetric(args.hbeta_flux, args.hbeta_err, args.nsample, rng, args.sample_distribution)

    # H beta data are shared by every abundance calculation.  Read once.
    h_i_aeff_data = rc.read_h_i_aeff()

    print("ORL ionic-abundance Monte Carlo example")
    print("--------------------------------------")
    print(f"temperature        : {args.temperature:g} +/- {args.temperature_err:g} K")
    print(f"density            : {args.density:g} +/- {args.density_err:g} cm^-3")
    print(f"Hbeta              : {args.hbeta_flux:g} +/- {args.hbeta_err:g}")
    print(f"nsample            : {args.nsample}")
    print(f"distribution       : {args.sample_distribution}")
    print(f"ci                 : {args.ci:g}%")
    print(f"O II source         : {args.o_ii_source}")
    print(f"N II source         : {args.n_ii_source}")
    print(f"keep_samples       : {args.keep_samples}")
    print("cache              : preloaded H I and source-specific ORL data")
    print()

    if args.list_sources:
        _print_sources()
        print()

    print(f"{'Ion':8s} {'Line':14s} {'Source':12s} {'Nominal':>14s} {'MC median':>14s} {'-err':>12s} {'+err':>12s} {'samples':>8s}")
    print("-" * 103)
    for line in _default_lines():
        try:
            cache = _prepare_orl_line_cache(
                line,
                h_i_aeff_data=h_i_aeff_data,
                o_ii_source=args.o_ii_source,
                n_ii_source=args.n_ii_source,
            )
            if args.no_cache_check:
                nominal = _calc_orl_abundance_scalar(
                    line,
                    temperature=args.temperature,
                    density=args.density,
                    hbeta_flux=args.hbeta_flux,
                    source=cache.source,
                    cache_kwargs=cache.kwargs,
                )
            else:
                nominal, _cached_nominal, _cache_diff = _check_cached_abundance_matches_direct(
                    line,
                    temperature=args.temperature,
                    density=args.density,
                    hbeta_flux=args.hbeta_flux,
                    cache=cache,
                )
            result = _calc_orl_abundance_mc(
                line,
                te_samples=te_samples,
                ne_samples=ne_samples,
                hbeta_samples=hbeta_samples,
                nsample=args.nsample,
                ci=args.ci,
                distribution=args.sample_distribution,
                rng=rng,
                keep_samples=args.keep_samples,
                cache=cache,
            )
        except Exception as exc:
            label = line.label or f"{line.wavelength:.2f}"
            source = _line_source(line, args.o_ii_source, args.n_ii_source) or "default"
            print(f"{line.ion:8s} {label:14s} {source:12s} skipped: {exc}")
            continue
        label = line.label or f"{line.wavelength:.2f}"
        source = str(result.info.get("source", "default") if result.info else "default")
        ns = 0 if result.samples is None else len(result.samples)
        print(
            f"{line.ion:8s} {label:14s} {source:12s} "
            f"{nominal:14.6e} {result.value:14.6e} {result.err_minus:12.3e} {result.err_plus:12.3e} {ns:8d}"
        )

    print()
    print("Notes")
    print("-----")
    print("* This is a synthetic API example, not a PB 6 reproduction benchmark.")
    print("* O++ uses O II recombination lines; N2+ uses N II recombination lines.")
    print("* O II SSB17 and N II FSL13 are the default modern optical sources.")
    print("* Use --sample-distribution uniform --ci 90 for paper-style uniform intervals.")
    print("* The Nominal column is the direct scalar abundance at central Te/ne/flux values.")
    print("* Cached nominal abundances are checked against direct rc.calc_abund_rl calls by default.")
    print("* The example preloads H I and source-specific ORL data once; the first run may still")
    print("  spend time reading large rc_data files such as the O II SSB17 cache.")
    print("* Some optional lines may be skipped if the corresponding rc_data source is not installed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
