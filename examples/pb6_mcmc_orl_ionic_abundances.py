#!/usr/bin/env python3
"""Benchmark PB 6 ORL ionic-abundance Monte Carlo results against ApJS 257, 58 table12.

This example is the recombination-line counterpart of
``pb6_mcmc_cel_ionic_abundances.py``.  It reads the PB 6 line intensities from
Danehkar (2021, ApJS, 257, 58) ``table4.dat``, computes line-by-line ORL ionic
abundances with Monte Carlo uncertainty propagation, and compares them with the
published ORL ionic abundances in ``table12.dat``.

Data
----
This example uses the CDS/VizieR machine-readable tables associated with
Danehkar (2021, ApJS, 257, 58).  The required files are not distributed with
chianti-tools.  Download ``table4.dat``, ``table7.dat``, ``table8.dat`` and
``table12.dat`` from either:

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58

Usage
-----
python examples/pb6_mcmc_orl_ionic_abundances.py table4.dat table12.dat
python examples/pb6_mcmc_orl_ionic_abundances.py table4.dat table12.dat table7.dat table8.dat \
    --nsample 10000 --sample-distribution uniform --ci 90 --keep-samples

Notes
-----
This is a line-by-line ORL workflow benchmark.  The future combined abundance
analysis will be a separate example, e.g. ``pb6_mcmc_abundance_analysis.py``,
which will combine CEL and ORL ionic abundances into ADFs, ICFs, and total
elemental abundances.
"""

from __future__ import annotations

import argparse
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np

import chianti_tools as ct
from chianti_tools import obs, rc

# Reuse the cached/vectorized ORL machinery from the main package.
# This keeps the PB 6 benchmark runnable from any working directory and avoids
# importing another file from the examples directory.
from chianti_tools.rc_mc import (
    RLLine,
    _calc_rl_abundance_scalar,
    _check_cached_abundance_matches_direct,
    _hbeta_emissivity_vectorized,
    _line_emissivity_vectorized,
    _line_source,
    _prepare_rl_line_cache,
    _sample_symmetric,
    _summarize,
)


@dataclass(frozen=True)
class PB6ORLSpec:
    ion: str
    wavelength: float
    published_ion: str
    line_label: str
    source: str | None
    condition_key: str
    description: str


PB6_ORL_SPECS: list[PB6ORLSpec] = [
    PB6ORLSpec("He+", 4471.50, "He^+", "He I", "PFSD13", "he", "He+/H+ He I 4471"),
    PB6ORLSpec("He+", 5875.66, "He^+", "He I", "PFSD13", "he", "He+/H+ He I 5876"),
    PB6ORLSpec("He+", 6678.16, "He^+", "He I", "PFSD13", "he", "He+/H+ He I 6678"),
    PB6ORLSpec("He++", 4685.68, "He^2+", "He II", "SH95", "he", "He++/H+ He II 4686"),
    PB6ORLSpec("C++", 6461.95, "C^2+", "C II", "collection", "heavy", "C++/H+ C II 6462"),
    PB6ORLSpec("N2+", 4613.87, "N^2+", "N II", None, "heavy", "N++/H+ N II 4614"),
    PB6ORLSpec("N2+", 4788.13, "N^2+", "N II", None, "heavy", "N++/H+ N II 4788"),
    PB6ORLSpec("N2+", 5676.02, "N^2+", "N II", None, "heavy", "N++/H+ N II 5676"),
    PB6ORLSpec("N2+", 5931.78, "N^2+", "N II", None, "heavy", "N++/H+ N II 5932"),
    PB6ORLSpec("N3+", 4640.64, "N^3+", "N III", "PPB91", "heavy", "N3+/H+ N III 4641"),
    PB6ORLSpec("O++", 4491.23, "O^2+", "O II", None, "heavy", "O++/H+ O II 4491"),
]


PB6_TABLE10_ORL_CONDITIONS = {
    # Paper-style ORL assumptions for PB 6: Te(He I) and Ne([S II])
    # for both He and heavy-element recombination-line abundances.  The
    # command-line interface uses symmetric Te/ne uncertainties for these
    # default paper-style conditions.
    "he": (5580.0, 1110.0, 1110.0, 1800.0, 400.0, 400.0),
    "heavy": (5580.0, 1110.0, 1110.0, 1800.0, 400.0, 400.0),
}


PB6_TABLE7_TABLE8_ORL_CONDITIONS = {
    # Diagnostic values from the ORL Te/ne tables.  This mode is useful for
    # sensitivity tests, but it is not the default PB 6 table12 reproduction
    # mode because the paper adopted CEL densities for the ORL abundances.
    "he": (5580.0, 1020.0, 1110.0, 80600.0, 79900.0, 0.0),
    "heavy": (6300.0, 3100.0, 9700.0, 80600.0, 79900.0, 0.0),
}


def _read_table4(path: str | Path):
    try:
        return obs.read_line_table(path, format="apjs257_58_table4")
    except Exception:
        return obs.read_line_table(path, format="cds")


def _read_table12(path: str | Path, *, name: str = "PB 6", png: str | None = None):
    rows: dict[tuple[str, str, float], tuple[float, float, float, int]] = {}
    name_norm = name.strip().lower() if name else None
    png_norm = png.strip().lower() if png else None
    with Path(path).open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = [p.strip() for p in line.rstrip("\n").split("|")]
            if len(parts) != 9:
                continue
            row_png, row_name, ion, line_label, wave, weight, abund, err_low, err_high = parts
            if name_norm and row_name.strip().lower() != name_norm:
                continue
            if png_norm and row_png.strip().lower() != png_norm:
                continue
            try:
                rows[(ion, line_label, round(float(wave), 2))] = (
                    float(abund), float(err_low), float(err_high), int(weight)
                )
            except ValueError:
                continue
    return rows


def _read_orl_conditions(
    table7: str | Path | None,
    table8: str | Path | None,
    *,
    name: str = "PB 6",
    png: str | None = None,
    mode: str = "table10",
):
    """Read/adopt PB 6 ORL Te/ne conditions.

    The default ``mode="table10"`` uses the paper-style ORL assumptions
    that reproduce table12 most closely for PB 6: Te(He I) and Ne([S II]) for
    both He and heavy-element recombination-line abundances, with symmetric
    uncertainties.

    ``mode="table7-table8"`` preserves the previous sensitivity-test behavior:
    He lines use the He I temperature from table7 and the heavy-element ORL
    density from table8, while heavy-element ORLs use the N II ORL Te/ne from
    table8 when available.
    """

    if mode == "table10":
        return dict(PB6_TABLE10_ORL_CONDITIONS)

    cond = dict(PB6_TABLE7_TABLE8_ORL_CONDITIONS)
    name_norm = name.strip().lower() if name else None
    png_norm = png.strip().lower() if png else None

    if table7 is not None:
        with Path(table7).open("r", encoding="utf-8") as fh:
            for line in fh:
                parts = [p.strip() for p in line.rstrip("\n").split("|")]
                if len(parts) != 8:
                    continue
                row_png, row_name, kind, ion, diagnos, value, err_low, err_high = parts
                if name_norm and row_name.strip().lower() != name_norm:
                    continue
                if png_norm and row_png.strip().lower() != png_norm:
                    continue
                if kind == "Te" and ion == "He I" and diagnos == "Mean":
                    try:
                        te = float(value); em = abs(float(err_low)); ep = abs(float(err_high))
                        _, _, _, ne, nem, nep = cond["he"]
                        cond["he"] = (te, em, ep, ne, nem, nep)
                    except ValueError:
                        pass

    if table8 is not None:
        te_heavy = None
        ne_heavy = None
        with Path(table8).open("r", encoding="utf-8") as fh:
            for line in fh:
                parts = [p.strip() for p in line.rstrip("\n").split("|")]
                if len(parts) != 8:
                    continue
                row_png, row_name, kind, ion, _diagnos, value, err_low, err_high = parts
                if name_norm and row_name.strip().lower() != name_norm:
                    continue
                if png_norm and row_png.strip().lower() != png_norm:
                    continue
                if ion == "N II" and kind == "Te":
                    try:
                        te_heavy = (float(value), abs(float(err_low)), abs(float(err_high)))
                    except ValueError:
                        pass
                if ion == "N II" and kind == "Ne":
                    try:
                        ne_heavy = (float(value), abs(float(err_low)), abs(float(err_high)))
                    except ValueError:
                        pass
        if te_heavy is not None or ne_heavy is not None:
            te, tem, tep, ne, nem, nep = cond["heavy"]
            if te_heavy is not None:
                te, tem, tep = te_heavy
            if ne_heavy is not None:
                ne, nem, nep = ne_heavy
            cond["heavy"] = (te, tem, tep, ne, nem, nep)
            # Use the same density default for He lines unless the user overrides.
            he_te, he_tem, he_tep, _old_ne, _old_nem, _old_nep = cond["he"]
            cond["he"] = (he_te, he_tem, he_tep, ne, nem, nep)
    return cond


def _apply_condition_overrides(cond: dict, args) -> dict:
    """Apply optional symmetric command-line Te/ne overrides.

    Table 7/8 values can have asymmetric lower/upper errors.  For simple
    sensitivity tests, the command-line overrides use one symmetric error value,
    e.g. ``--heavy-temperature 10000 --heavy-temperature-err 500`` means
    ``10000 +/- 500 K``.  If a central value is supplied without an error, the
    existing table/fallback error is retained; use an explicit error of zero for
    a fixed value.
    """

    out = {key: tuple(value) for key, value in cond.items()}

    def update(key: str, *, temperature, temperature_err, density, density_err):
        te, tem, tep, ne, nem, nep = out[key]
        if temperature is not None:
            te = float(temperature)
        if temperature_err is not None:
            tem = tep = abs(float(temperature_err))
        if density is not None:
            ne = float(density)
        if density_err is not None:
            nem = nep = abs(float(density_err))
        out[key] = (te, tem, tep, ne, nem, nep)

    update(
        "he",
        temperature=args.he_temperature,
        temperature_err=args.he_temperature_err,
        density=args.he_density,
        density_err=args.he_density_err,
    )
    update(
        "heavy",
        temperature=args.heavy_temperature,
        temperature_err=args.heavy_temperature_err,
        density=args.heavy_density,
        density_err=args.heavy_density_err,
    )
    return out


def _sample_asymmetric(value: float, err_minus: float, err_plus: float, nsample: int, rng: np.random.Generator, distribution: str) -> np.ndarray:
    value = float(value)
    em = abs(float(err_minus))
    ep = abs(float(err_plus))
    if em == 0.0 and ep == 0.0:
        return np.full(nsample, value, dtype=float)
    if distribution == "uniform":
        samples = rng.uniform(value - em, value + ep, size=nsample)
    else:
        # Split-normal approximation: choose lower/upper sigma depending on the draw side.
        z = rng.normal(0.0, 1.0, size=nsample)
        sigma = np.where(z < 0.0, em, ep)
        samples = value + z * sigma
    return np.clip(samples, 0.0, None)


def _find_line_row(table: Iterable[dict], *, ion_label: str, wavelength: float, tolerance: float = 2.0):
    candidates = []
    for row in table:
        if row.get("is_blend"):
            continue
        if str(row.get("ion_label", "")).strip() != ion_label:
            continue
        wave = row.get("wavelength_lab")
        val = row.get("intensity_dered")
        if wave is None or val is None:
            continue
        delta = abs(float(wave) - float(wavelength))
        if delta <= tolerance:
            candidates.append((delta, row))
    if not candidates:
        raise KeyError(f"No table4 line found for ion_label={ion_label!r}, wavelength={wavelength!r}")
    candidates.sort(key=lambda item: item[0])
    return candidates[0][1]


def _line_from_table4(table, spec: PB6ORLSpec, *, tolerance: float) -> RLLine:
    row = _find_line_row(table, ion_label=spec.line_label, wavelength=spec.wavelength, tolerance=tolerance)
    value = float(row["intensity_dered"])
    low_pct = abs(float(row.get("intensity_err_low_percent") or 0.0))
    high_pct = abs(float(row.get("intensity_err_high_percent") or low_pct))
    # Store the mean absolute uncertainty for scalar helpers; the MC function below
    # samples the asymmetric table errors directly from metadata in ``line_meta``.
    err = value * 0.5 * (low_pct + high_pct) / 100.0
    return RLLine(spec.ion, spec.wavelength, value, err, source=spec.source, label=f"{spec.line_label} {spec.wavelength:.0f}")


def _table4_line_errors(table, spec: PB6ORLSpec, *, tolerance: float) -> tuple[float, float, float]:
    row = _find_line_row(table, ion_label=spec.line_label, wavelength=spec.wavelength, tolerance=tolerance)
    value = float(row["intensity_dered"])
    low_pct = abs(float(row.get("intensity_err_low_percent") or 0.0))
    high_pct = abs(float(row.get("intensity_err_high_percent") or low_pct))
    return value, value * low_pct / 100.0, value * high_pct / 100.0


def _published_lookup(table12, spec: PB6ORLSpec):
    key = (spec.published_ion, spec.line_label, round(float(spec.wavelength), 2))
    return table12.get(key)


def _mc_orl_abundance_for_line(
    line: RLLine,
    cache,
    *,
    temperature_samples: np.ndarray,
    density_samples: np.ndarray,
    hbeta_samples: np.ndarray,
    line_flux_samples: np.ndarray,
    ci: float,
    keep_samples: bool,
) -> ct.DiagnosticResult:
    try:
        line_emiss = _line_emissivity_vectorized(line, cache, temperature_samples, density_samples)
        hbeta_emiss = _hbeta_emissivity_vectorized(cache.kwargs["h_i_aeff_data"], temperature_samples, density_samples)
        abund_samples = (line_flux_samples / hbeta_samples) * hbeta_emiss / line_emiss
    except NotImplementedError:
        abund_samples = np.empty_like(line_flux_samples, dtype=float)
        for i in range(line_flux_samples.size):
            abund_samples[i] = rc.calc_abund_rl(
                line.ion,
                float(temperature_samples[i]),
                float(density_samples[i]),
                line.wavelength,
                line_flux=float(line_flux_samples[i]),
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
        ratio_samples=line_flux_samples / hbeta_samples if keep_samples else None,
        info={"ion": line.ion, "wavelength": line.wavelength, "source": cache.source},
    )


def _fmt_result(result: ct.DiagnosticResult) -> str:
    return f"{result.value:.5e} - {result.err_minus:.2e} + {result.err_plus:.2e}"


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="PB 6 ORL ionic-abundance Monte Carlo benchmark.")
    parser.add_argument("table4", help="Danehkar (2021) table4.dat line-intensity file.")
    parser.add_argument("table12", help="Danehkar (2021) table12.dat ORL ionic-abundance file.")
    parser.add_argument("table7", nargs="?", default=None, help="Optional table7.dat He I recombination temperature file.")
    parser.add_argument("table8", nargs="?", default=None, help="Optional table8.dat heavy-element ORL Te/ne file.")
    parser.add_argument("--name", default="PB 6", help="Object name to select.")
    parser.add_argument("--png", default="PNG278.8+04.9", help="PNG identifier to select.")
    parser.add_argument("--nsample", type=int, default=1000, help="Number of Monte Carlo samples.")
    parser.add_argument("--seed", type=int, default=123, help="Random seed.")
    parser.add_argument("--sample-distribution", choices=["normal", "uniform"], default="uniform")
    parser.add_argument("--ci", type=float, default=90.0, help="Central confidence interval percentage.")
    parser.add_argument("--hbeta-flux", type=float, default=100.0, help="H-beta intensity normalization.")
    parser.add_argument("--hbeta-err", type=float, default=0.0, help="Optional H-beta uncertainty; table4 intensities are already Hbeta-normalized.")
    parser.add_argument(
        "--condition-mode",
        choices=["table10", "table7-table8"],
        default="table10",
        help=(
            "ORL Te/ne assumptions. Default table10 uses paper-style PB 6 ORL "
            "conditions: Te(He I)=5580+/-1110 K and Ne([S II])=1800+/-400 cm^-3 "
            "for both He and heavy-element RLs. table7-table8 uses the older "
            "table7/table8 diagnostic values for sensitivity tests."
        ),
    )
    parser.add_argument("--he-temperature", type=float, default=None, help="Override He-line Te central value in K.")
    parser.add_argument("--he-temperature-err", type=float, default=None, help="Symmetric He-line Te error, e.g. 5580 +/- 500 K.")
    parser.add_argument("--he-density", type=float, default=None, help="Override He-line density central value in cm^-3.")
    parser.add_argument("--he-density-err", type=float, default=None, help="Symmetric He-line density error, e.g. 5000 +/- 1000 cm^-3.")
    parser.add_argument("--heavy-temperature", type=float, default=None, help="Override heavy-ORL Te central value in K.")
    parser.add_argument("--heavy-temperature-err", type=float, default=None, help="Symmetric heavy-ORL Te error, e.g. 10000 +/- 500 K.")
    parser.add_argument("--heavy-density", type=float, default=None, help="Override heavy-ORL density central value in cm^-3.")
    parser.add_argument("--heavy-density-err", type=float, default=None, help="Symmetric heavy-ORL density error, e.g. 5000 +/- 1000 cm^-3.")
    parser.add_argument("--o-ii-source", default="SSB17", help="O II source for O++ ORL abundance; default SSB17.")
    parser.add_argument("--n-ii-source", default="FSL13", help="N II source for N2+ ORL abundance; default FSL13.")
    parser.add_argument("--line-tolerance", type=float, default=2.0, help="Wavelength matching tolerance for table4 lines in Angstrom.")
    parser.add_argument("--keep-samples", action="store_true", help="Keep abundance sample arrays in returned results.")
    parser.add_argument("--no-cache-check", action="store_true", help="Skip direct-vs-cached nominal abundance consistency checks.")
    args = parser.parse_args(list(argv) if argv is not None else None)

    start = time.perf_counter()
    rng = np.random.default_rng(args.seed)
    table4 = _read_table4(args.table4)
    obj = obs.select_object(table4, name=args.name, png=args.png)
    table12 = _read_table12(args.table12, name=args.name, png=args.png)
    conditions = _apply_condition_overrides(
        _read_orl_conditions(args.table7, args.table8, name=args.name, png=args.png, mode=args.condition_mode),
        args,
    )
    h_i_aeff_data = rc.read_h_i_aeff()
    hbeta_samples = _sample_symmetric(args.hbeta_flux, args.hbeta_err, args.nsample, rng, args.sample_distribution)

    print("PB 6 Monte Carlo ORL ionic-abundance benchmark")
    print("------------------------------------------------")
    print(f"table4       : {args.table4}")
    print(f"table12      : {args.table12}")
    if args.table7:
        print(f"table7       : {args.table7}")
    if args.table8:
        print(f"table8       : {args.table8}")
    print(f"object       : {args.name} ({args.png})")
    print(f"selected rows: {len(obj)}")
    print(f"nsample      : {args.nsample}")
    print(f"distribution : {args.sample_distribution}")
    print(f"ci           : {args.ci:g}%")
    print(f"condition mode: {args.condition_mode}")
    print(f"O II source  : {args.o_ii_source}")
    print(f"N II source  : {args.n_ii_source}")
    override_used = any(
        value is not None
        for value in (
            args.he_temperature, args.he_temperature_err, args.he_density, args.he_density_err,
            args.heavy_temperature, args.heavy_temperature_err, args.heavy_density, args.heavy_density_err,
        )
    )
    if override_used:
        print("Te/ne override : command-line symmetric overrides applied where supplied")
    print(f"keep_samples : {args.keep_samples}")
    print("cache        : preloaded H I and source-specific ORL data")
    print("MC backend   : vectorized NumPy interpolation when supported")
    print()
    print("ORL physical conditions used")
    print("----------------------------")
    for key, label in [("he", "He lines"), ("heavy", "heavy ORLs")]:
        te, tem, tep, ne, nem, nep = conditions[key]
        print(f"{label:12s}: Te={te:8.0f} -{tem:.0f} +{tep:.0f} K,  Ne={ne:8.0f} -{nem:.0f} +{nep:.0f} cm^-3")
    print()

    header = (
        f"{'Ion/line':28s} {'Source':10s} {'Te/Ne':7s} "
        f"{'chianti-tools MC':34s} {'Published table12':34s} {'Delta':>11s} {'Rel':>10s} {'samples':>8s}"
    )
    print("Comparison with published table12 ORL ionic abundances")
    print("------------------------------------------------------")
    print(header)
    print("-" * len(header))

    for idx, spec in enumerate(PB6_ORL_SPECS, start=1):
        try:
            line = _line_from_table4(obj, spec, tolerance=args.line_tolerance)
            line_val, line_em, line_ep = _table4_line_errors(obj, spec, tolerance=args.line_tolerance)
            source = _line_source(line, args.o_ii_source, args.n_ii_source)
            cache = _prepare_rl_line_cache(line, h_i_aeff_data=h_i_aeff_data, o_ii_source=args.o_ii_source, n_ii_source=args.n_ii_source)
            if not args.no_cache_check:
                _check_cached_abundance_matches_direct(
                    line,
                    temperature=conditions[spec.condition_key][0],
                    density=conditions[spec.condition_key][3],
                    hbeta_flux=args.hbeta_flux,
                    cache=cache,
                )
            te, tem, tep, ne, nem, nep = conditions[spec.condition_key]
            # Offset the RNG stream by line index but keep Te/ne/Hbeta/line samples correlated within the line.
            te_samples = _sample_asymmetric(te, tem, tep, args.nsample, rng, args.sample_distribution)
            ne_samples = _sample_asymmetric(ne, nem, nep, args.nsample, rng, args.sample_distribution)
            line_samples = _sample_asymmetric(line_val, line_em, line_ep, args.nsample, rng, args.sample_distribution)
            result = _mc_orl_abundance_for_line(
                line,
                cache,
                temperature_samples=te_samples,
                density_samples=ne_samples,
                hbeta_samples=hbeta_samples,
                line_flux_samples=line_samples,
                ci=args.ci,
                keep_samples=args.keep_samples,
            )
            pub = _published_lookup(table12, spec)
            if pub is None:
                pub_text = "not found"
                delta_text = ""
                rel_text = ""
            else:
                pub_val, pub_em, pub_ep, _weight = pub
                pub_text = f"{pub_val:.5e} {pub_em:+.2e} {pub_ep:+.2e}"
                delta = result.value - pub_val
                rel = delta / pub_val if pub_val else float("nan")
                delta_text = f"{delta:+.2e}"
                rel_text = f"{100.0 * rel:+.2f}%"
            ns = 0 if result.samples is None else len(result.samples)
            label = f"{spec.published_ion} {spec.line_label} {spec.wavelength:.2f}"
            print(
                f"{label:28s} {str(source or 'default'):10s} {spec.condition_key:7s} "
                f"{_fmt_result(result):34s} {pub_text:34s} {delta_text:>11s} {rel_text:>10s} {ns:8d}"
            )
        except Exception as exc:
            label = f"{spec.published_ion} {spec.line_label} {spec.wavelength:.2f}"
            print(f"{label:28s} {str(spec.source or 'default'):10s} {spec.condition_key:7s} skipped: {exc}")

    print()
    print("Notes")
    print("-----")
    print("* This ORL benchmark is separate from the CEL benchmark and does not compute ADFs, ICFs or total abundances.")
    print("* A future pb6_mcmc_abundance_analysis.py example should combine CEL and ORL samples for ADF/ICF/total abundances.")
    print("* O++ uses O II recombination lines; N2+ uses N II recombination lines.")
    print("* O II SSB17 and N II FSL13 are the default modern sources; use --o-ii-source/--n-ii-source to change them.")
    print("* Default --condition-mode table10 uses Te(He I)=5580+/-1110 K and Ne([S II])=1800+/-400 cm^-3 for both He and heavy RLs.")
    print("* Use --condition-mode table7-table8 to reproduce the older table7/table8 ORL diagnostic sensitivity test.")
    print("* table4 intensities are already normalized to Hbeta=100, so --hbeta-err defaults to 0 to avoid double counting.")
    print("* Use --he-temperature/--he-density and --heavy-temperature/--heavy-density with matching -err options to test fixed or symmetric Te/ne assumptions.")
    print("* Exact equality with table12 is not expected because source choices, Te/ne assumptions and line selections may differ from the paper.")
    print(f"* Elapsed time: {time.perf_counter() - start:.3f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
