#!/usr/bin/env python3
"""Plot an IC 4997 [N II]--[Cl III] cross diagnostic in the Ne--Te plane.

This example makes a fast diagnostic-grid overlay for IC 4997 using the observed line table from Danehkar & Parthasarathy
(2022):

* temperature diagnostic: [N II] 5755 / (6548 + 6584)
* density diagnostic: [Cl III] 5538 / 5518

By default the diagnostic curves are drawn as contours on precomputed
temperature-density ratio grids, matching the fast ``diagnostic_grid_plot.py``
overlay style.  This is much faster than solving a 1-D root problem at every
plotted density/temperature.  The [Cl III] ratio uses the observed line fluxes
by default because 5518 and 5538 A are close in wavelength.  The [N II]
temperature ratio can be computed from observed fluxes or from a table
dereddened by a supplied c(Hbeta).

Example::

    python examples/ic4997_cross_diagnostic_plot.py tablea1.dat \
        --c-hbeta 0.65 \
        --expected-temperature 18480 --expected-density 3.0e4

To plot a recombination-corrected [N II] 5755 temperature contour, add fixed
ORL inputs, for example::

    python examples/ic4997_cross_diagnostic_plot.py tablea1.dat \
        --c-hbeta 0.65 \
        --temp-recombination-correction liu2000 \
        --recombination-temperature 8000 \
        --recombination-abundance 1e-4
"""
from __future__ import annotations

import argparse
import math
import re
import time
from pathlib import Path
from typing import Any, Iterable

import numpy as np

import chianti_tools as ct
from chianti_tools import ext, obs

_ROMAN = {
    "I": 1,
    "II": 2,
    "III": 3,
    "IV": 4,
    "V": 5,
    "VI": 6,
    "VII": 7,
    "VIII": 8,
    "IX": 9,
    "X": 10,
}


def _split_row(line: str) -> list[str]:
    return [x.strip() for x in line.rstrip("\n").split("|")]


def _parse_float(text: str) -> float | None:
    text = str(text).strip().replace("*", "")
    if not text or text in {"---", "--"}:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _ion_to_chianti(ion_label: str) -> str | None:
    text = str(ion_label).strip().replace("[", "").replace("]", "")
    text = re.sub(r"\s+", " ", text).strip()
    if not text:
        return None
    if re.fullmatch(r"H\s*\d+", text, flags=re.IGNORECASE):
        return "h_i"
    m = re.match(r"^([A-Za-z]{1,2})\s*([IVXLCDM]+|\d+)?", text)
    if not m:
        return None
    elem = m.group(1).lower()
    stage_token = m.group(2)
    if not stage_token:
        stage_roman = "i"
    elif stage_token.isdigit():
        stage = int(stage_token)
        stage_roman = next((k.lower() for k, v in _ROMAN.items() if v == stage), str(stage))
    else:
        stage_roman = stage_token.lower()
    return f"{elem}_{stage_roman}"


def read_tablea1_line_table(path: str | Path, *, name: str = "IC 4997") -> list[dict[str, Any]]:
    """Read the IC 4997 CDS ``tablea1.dat`` into normalized dictionaries."""
    rows: list[dict[str, Any]] = []
    for line_no, raw in enumerate(Path(path).read_text(errors="replace").splitlines(), start=1):
        parts = _split_row(raw)
        if len(parts) < 12:
            continue
        obj = parts[1].strip()
        if name and obj != name:
            continue
        wave = _parse_float(parts[3])
        flux = _parse_float(parts[6])
        err_percent = _parse_float(parts[7])
        ion_label = parts[4].strip()
        if wave is None or flux is None or not ion_label:
            continue
        note = "*" if "*" in parts[6] else ""
        rows.append({
            "row_index": len(rows),
            "source_line_number": line_no,
            "object_name": obj,
            "wavelength_lab": wave,
            "wavelength": wave,
            "ion_label": ion_label,
            "ion": _ion_to_chianti(ion_label),
            "flux_obs": flux,
            "observed": flux,
            "flux_obs_note": note,
            "flux_obs_err_percent": err_percent,
            "err": err_percent,
            "err_is_percent": True,
            "multiplet": parts[11].strip(),
            "is_blend": bool(note),
        })
    return rows


def _ratio_terms(expr: str) -> tuple[list[str], list[str]]:
    text = str(expr).replace(" ", "")
    if "/" not in text:
        raise ValueError("ratio expression must contain '/'")
    num, den = text.split("/", 1)
    if num.startswith("(") and num.endswith(")"):
        num = num[1:-1]
    if den.startswith("(") and den.endswith(")"):
        den = den[1:-1]
    return [t for t in num.split("+") if t], [t for t in den.split("+") if t]


def _line_rows_for_ratio(
    table: Iterable[dict[str, Any]],
    *,
    ion: str,
    wave_ratio: str,
    value_col: str,
    tolerance: float,
) -> tuple[list[tuple[str, dict[str, Any], float]], list[tuple[str, dict[str, Any], float]]]:
    num_terms, den_terms = _ratio_terms(wave_ratio)

    def find(term: str) -> tuple[str, dict[str, Any], float]:
        target = float(term)
        candidates: list[tuple[float, dict[str, Any]]] = []
        for row in table:
            if row.get("ion") != ion:
                continue
            wave = row.get("wavelength_lab", row.get("wavelength"))
            if wave is None:
                continue
            delta = abs(float(wave) - target)
            if delta <= tolerance and row.get(value_col) is not None:
                candidates.append((delta, row))
        if not candidates:
            raise KeyError(f"No {ion} line near {target:g} A in column {value_col!r}.")
        candidates.sort(key=lambda x: x[0])
        row = candidates[0][1]
        return term, row, float(row[value_col])

    return [find(t) for t in num_terms], [find(t) for t in den_terms]


def _sum_flux(matches: list[tuple[str, dict[str, Any], float]]) -> float:
    return float(sum(item[2] for item in matches))


def _correct_temperature_ratio_for_recombination(
    *,
    temp_ion: str,
    temp_wave_ratio: str,
    numerator_matches: list[tuple[str, dict[str, Any], float]],
    denominator_matches: list[tuple[str, dict[str, Any], float]],
    recombination_correction: str | None,
    recombination_temperature: float | None,
    recombination_abundance: float | None,
    recombination_hbeta_flux: float,
) -> tuple[float, float | None]:
    num = _sum_flux(numerator_matches)
    den = _sum_flux(denominator_matches)
    if recombination_correction is None:
        return num / den, None
    if recombination_temperature is None or recombination_abundance is None:
        raise ValueError("recombination_temperature and recombination_abundance are required for recombination correction.")
    corr = ct.recombination_auroral_contribution(
        temp_ion,
        recombination_temperature,
        recombination_abundance,
        hbeta_flux=recombination_hbeta_flux,
    )
    corrected_num = num - corr
    if corrected_num <= 0:
        raise ValueError(
            f"Recombination correction {corr:g} is larger than the auroral numerator {num:g}."
        )
    return corrected_num / den, float(corr)


def _fmt(value: float, fmt: str = ".6g") -> str:
    try:
        if not math.isfinite(float(value)):
            return "nan"
    except Exception:
        return "nan"
    return format(float(value), fmt)


def _print_matches(title: str, matches: list[tuple[str, dict[str, Any], float]]) -> None:
    print(title)
    for term, row, value in matches:
        print(
            f"  {term:>8s} A -> row {row.get('source_line_number', '?'):>4} "
            f"{row.get('ion_label', ''):>8s} {float(row.get('wavelength_lab', np.nan)):10.2f} A  "
            f"flux={value:12.6g}  blend={row.get('is_blend', False)}"
        )


def _solve_temperature_curve(args: argparse.Namespace, densities: np.ndarray, ratio: float) -> np.ndarray:
    """Solve Te(ne) for the requested temperature diagnostic ratio."""
    out = np.full_like(densities, np.nan, dtype=float)
    guess = float(args.temperature_init)
    for i, ne in enumerate(densities):
        try:
            value = ct.calc_temperature(
                args.temp_ion,
                line_flux_ratio=float(ratio),
                density=float(ne),
                wave_ratio=args.temp_wave_ratio,
                level_num=args.temp_level_num,
                temp_min=args.temp_min,
                temp_max=args.temp_max,
                temperature_guess=guess,
                diag_solver=args.diag_solver,
                pop_solver=args.pop_solver,
                root=args.root,
            )
            value = float(value)
            if np.isfinite(value):
                out[i] = value
                if args.temp_min < value < args.temp_max:
                    guess = value
        except Exception:
            pass
    return out


def _solve_density_curve(args: argparse.Namespace, temperatures: np.ndarray, ratio: float) -> np.ndarray:
    """Solve ne(Te) for the requested density diagnostic ratio."""
    out = np.full_like(temperatures, np.nan, dtype=float)
    guess = float(args.density_init)
    for i, temperature in enumerate(temperatures):
        try:
            value = ct.calc_density(
                args.dens_ion,
                line_flux_ratio=float(ratio),
                temperature=float(temperature),
                wave_ratio=args.dens_wave_ratio,
                level_num=args.dens_level_num,
                dens_min=args.dens_min,
                dens_max=args.dens_max,
                density_guess=guess,
                diag_solver=args.diag_solver,
                pop_solver=args.pop_solver,
                root=args.root,
            )
            value = float(value)
            if np.isfinite(value):
                out[i] = value
                if args.dens_min < value < args.dens_max:
                    guess = value
        except Exception:
            pass
    return out


def _inside_plot_temperature_curve(densities: np.ndarray, temperatures: np.ndarray, args: argparse.Namespace) -> np.ndarray:
    return (
        np.isfinite(densities)
        & np.isfinite(temperatures)
        & (temperatures >= args.temp_min)
        & (temperatures <= args.temp_max)
        & (densities >= args.dens_min)
        & (densities <= args.dens_max)
    )


def _inside_plot_density_curve(densities: np.ndarray, temperatures: np.ndarray, args: argparse.Namespace) -> np.ndarray:
    return (
        np.isfinite(densities)
        & np.isfinite(temperatures)
        & (temperatures >= args.temp_min)
        & (temperatures <= args.temp_max)
        & (densities >= args.dens_min)
        & (densities <= args.dens_max)
    )


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tablea1", help="CDS/VizieR tablea1.dat line list")
    p.add_argument("--name", default="IC 4997", help="object name to select")
    p.add_argument("--temp-ion", default="n_ii")
    p.add_argument("--temp-wave-ratio", default="5755/(6548+6584)")
    p.add_argument("--dens-ion", default="cl_iii")
    p.add_argument("--dens-wave-ratio", default="5538/5518")
    p.add_argument("--temp-level-num", type=int, default=5)
    p.add_argument("--dens-level-num", type=int, default=5)
    p.add_argument("--temp-value-col", default="dereddened", choices=("observed", "dereddened"))
    p.add_argument("--dens-value-col", default="observed", choices=("observed", "dereddened"))
    p.add_argument("--c-hbeta", type=float, default=None, help="deredden the table with this c(Hbeta) before the temperature ratio")
    p.add_argument("--law", default="GAL", help="reddening law used when --c-hbeta is supplied")
    p.add_argument("--line-match-tolerance", type=float, default=2.0)
    p.add_argument("--temp-recombination-correction", default=None, choices=("liu2000", "auto", "auroral"))
    p.add_argument("--recombination-temperature", type=float, default=None)
    p.add_argument("--recombination-abundance", type=float, default=None)
    p.add_argument("--recombination-hbeta-flux", type=float, default=100.0)
    p.add_argument("--temperature-init", type=float, default=18000.0)
    p.add_argument("--density-init", type=float, default=3.0e4)
    p.add_argument("--temp-min", type=float, default=5000.0)
    p.add_argument("--temp-max", type=float, default=30000.0)
    p.add_argument("--dens-min", type=float, default=1.0e4)
    p.add_argument("--dens-max", type=float, default=1.0e6)
    p.add_argument("--ntemp", type=int, default=80)
    p.add_argument("--ndens", type=int, default=90)
    p.add_argument("--curve-mode", choices=("contour", "solve"), default="contour",
                   help="plot diagnostic curves by fast 2-D contour grids or by slower direct 1-D solves")
    p.add_argument("--diag-solver", default=None)
    p.add_argument("--pop-solver", default="auto")
    p.add_argument("--root", default=None)
    p.add_argument("--expected-temperature", type=float, default=None, help="optional reference Te marker")
    p.add_argument("--expected-density", type=float, default=None, help="optional reference ne marker")
    p.add_argument("--output", default="ic4997_cross_diagnostic_plot.png")
    p.add_argument("--output-eps", default="ic4997_cross_diagnostic_plot.eps")
    args = p.parse_args(argv)

    t0 = time.perf_counter()
    table = read_tablea1_line_table(args.tablea1, name=args.name)
    if not table:
        raise SystemExit(f"No usable rows found for object {args.name!r} in {args.tablea1}")

    dered = table
    if args.c_hbeta is not None:
        dered = ext.deredden_line_table(
            table,
            args.c_hbeta,
            value_col="flux_obs",
            output_col="intensity_dered_plot",
            relative=True,
            law=args.law,
        )

    temp_table = dered if args.temp_value_col == "dereddened" and args.c_hbeta is not None else table
    temp_col = "intensity_dered_plot" if temp_table is dered and args.c_hbeta is not None else "flux_obs"
    dens_table = dered if args.dens_value_col == "dereddened" and args.c_hbeta is not None else table
    dens_col = "intensity_dered_plot" if dens_table is dered and args.c_hbeta is not None else "flux_obs"

    temp_num, temp_den = _line_rows_for_ratio(
        temp_table,
        ion=args.temp_ion,
        wave_ratio=args.temp_wave_ratio,
        value_col=temp_col,
        tolerance=args.line_match_tolerance,
    )
    dens_num, dens_den = _line_rows_for_ratio(
        dens_table,
        ion=args.dens_ion,
        wave_ratio=args.dens_wave_ratio,
        value_col=dens_col,
        tolerance=args.line_match_tolerance,
    )

    temp_ratio_raw = _sum_flux(temp_num) / _sum_flux(temp_den)
    temp_ratio, recomb_flux = _correct_temperature_ratio_for_recombination(
        temp_ion=args.temp_ion,
        temp_wave_ratio=args.temp_wave_ratio,
        numerator_matches=temp_num,
        denominator_matches=temp_den,
        recombination_correction=args.temp_recombination_correction,
        recombination_temperature=args.recombination_temperature,
        recombination_abundance=args.recombination_abundance,
        recombination_hbeta_flux=args.recombination_hbeta_flux,
    )
    dens_ratio = _sum_flux(dens_num) / _sum_flux(dens_den)

    temperatures = np.linspace(args.temp_min, args.temp_max, args.ntemp)
    densities = np.logspace(np.log10(args.dens_min), np.log10(args.dens_max), args.ndens)
    log_densities = np.log10(densities)

    temp_curve = None
    dens_curve = None
    temp_grid_ratio = None
    dens_grid_ratio = None
    dens_grid = None
    temp_grid = None

    if args.curve_mode == "solve":
        temp_curve = _solve_temperature_curve(args, densities, temp_ratio)
        dens_curve = _solve_density_curve(args, temperatures, dens_ratio)
    else:
        # Fast diagnostic_grid_plot.py-style overlay: compute the ratio on a
        # Te-ne grid once, then draw the measured-ratio contour.
        dens_grid, temp_grid = np.meshgrid(log_densities, temperatures, indexing="xy")
        temp_grid_ratio = ct.calc_ratio_grid(
            args.temp_ion,
            temperature=temperatures,
            density=densities,
            wave_ratio=args.temp_wave_ratio,
            level_num=args.temp_level_num,
            root=args.root,
            pop_solver=args.pop_solver,
        )
        dens_grid_ratio = ct.calc_ratio_grid(
            args.dens_ion,
            temperature=temperatures,
            density=densities,
            wave_ratio=args.dens_wave_ratio,
            level_num=args.dens_level_num,
            root=args.root,
            pop_solver=args.pop_solver,
        )

    cross = ct.calc_cross_temden(
        temp_ion=args.temp_ion,
        temp_ratio=temp_ratio,
        temp_wave_ratio=args.temp_wave_ratio,
        dens_ion=args.dens_ion,
        dens_ratio=dens_ratio,
        dens_wave_ratio=args.dens_wave_ratio,
        temperature_init=args.temperature_init,
        density_init=args.density_init,
        temp_level_num=args.temp_level_num,
        dens_level_num=args.dens_level_num,
        temp_min=args.temp_min,
        temp_max=args.temp_max,
        dens_min=args.dens_min,
        dens_max=args.dens_max,
        diag_solver=args.diag_solver,
        pop_solver=args.pop_solver,
        root=args.root,
        return_info=True,
    )
    cross_te = float(cross["temperature"])
    cross_ne = float(cross["density"])
    on_boundary = (
        np.isclose(cross_te, args.temp_min) or np.isclose(cross_te, args.temp_max)
        or np.isclose(cross_ne, args.dens_min) or np.isclose(cross_ne, args.dens_max)
    )

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover
        raise SystemExit("This example requires matplotlib: pip install matplotlib") from exc

    fig, ax = plt.subplots(figsize=(7.8, 5.2), constrained_layout=True)
    temp_mask = np.zeros_like(densities, dtype=bool)
    dens_mask = np.zeros_like(temperatures, dtype=bool)
    temp_contour_count = 0
    dens_contour_count = 0

    if args.curve_mode == "contour" and temp_grid_ratio is not None and dens_grid_ratio is not None:
        cs_t = ax.contour(
            dens_grid,
            temp_grid,
            temp_grid_ratio,
            levels=[temp_ratio],
            colors=["tab:purple"],
            linestyles=["-"],
            linewidths=[2.2],
        )
        cs_n = ax.contour(
            dens_grid,
            temp_grid,
            dens_grid_ratio,
            levels=[dens_ratio],
            colors=["tab:blue"],
            linestyles=["--"],
            linewidths=[2.2],
        )
        temp_contour_count = sum(len(seg) for segs in cs_t.allsegs for seg in segs)
        dens_contour_count = sum(len(seg) for segs in cs_n.allsegs for seg in segs)
        if temp_contour_count:
            ax.clabel(cs_t, inline=True, fontsize=9, fmt={temp_ratio: f"[N II] {temp_ratio:.4g}"})
        if dens_contour_count:
            ax.clabel(cs_n, inline=True, fontsize=9, fmt={dens_ratio: f"[Cl III] {dens_ratio:.4g}"})
        # Add legend proxies because contour labels do not always create useful
        # legend handles.
        ax.plot([], [], color="tab:purple", lw=2.2, label=f"[N II] {temp_ratio:.4g}")
        ax.plot([], [], color="tab:blue", lw=2.2, ls="--", label=f"[Cl III] {dens_ratio:.4g}")
    else:
        assert temp_curve is not None and dens_curve is not None
        temp_mask = _inside_plot_temperature_curve(densities, temp_curve, args)
        dens_mask = _inside_plot_density_curve(dens_curve, temperatures, args)
        if np.any(temp_mask):
            ax.plot(np.log10(densities[temp_mask]), temp_curve[temp_mask], color="tab:purple", lw=2.2, label=f"[N II] {temp_ratio:.4g}")
            i0 = np.flatnonzero(temp_mask)[0]
            ax.text(np.log10(densities[i0]), temp_curve[i0], f" [N II] {temp_ratio:.4g}", color="tab:purple", fontsize=9)
        if np.any(dens_mask):
            ax.plot(np.log10(dens_curve[dens_mask]), temperatures[dens_mask], color="tab:blue", lw=2.2, ls="--", label=f"[Cl III] {dens_ratio:.4g}")
            i0 = np.flatnonzero(dens_mask)[0]
            ax.text(np.log10(dens_curve[i0]), temperatures[i0], f" [Cl III] {dens_ratio:.4g}", color="tab:blue", fontsize=9)

    ax.plot(np.log10(cross_ne), cross_te, "ko", ms=5, label="cross solution")
    label = f"$T_e$={cross_te:.0f} K\n$n_e$={cross_ne:.0f} cm$^{{-3}}$"
    if on_boundary:
        label += "\n(boundary)"
    ax.annotate(
        label,
        xy=(np.log10(cross_ne), cross_te),
        xytext=(0.04, 0.06),
        textcoords="axes fraction",
        fontsize=9,
        bbox={"boxstyle": "round", "fc": "white", "alpha": 1.0},
    )
    if args.expected_temperature is not None and args.expected_density is not None:
        ax.plot(np.log10(args.expected_density), args.expected_temperature, marker="*", ms=12, color="tab:red", label="reference")

    ax.set_xlim(np.log10(args.dens_min), np.log10(args.dens_max))
    ax.set_ylim(args.temp_min, args.temp_max)
    ax.set_xlabel(r"log($N_e$) [cm$^{-3}$]")
    ax.set_ylabel(r"$T_e$ (K)")
    ax.set_title(r"IC 4997 cross diagnostic: [N II] and [Cl III]")
    ax.legend(loc="best")
    fig.savefig(args.output, dpi=200)
    fig.savefig(args.output_eps, format="eps")
    plt.close(fig)

    print("IC 4997 [N II]--[Cl III] cross diagnostic plot")
    print("------------------------------------------------")
    print(f"tablea1      : {args.tablea1}")
    print(f"object       : {args.name}")
    print(f"c(Hbeta)     : {args.c_hbeta if args.c_hbeta is not None else 'not applied'}")
    print(f"temperature  : {args.temp_ion} {args.temp_wave_ratio} ({temp_col})")
    print(f"density      : {args.dens_ion} {args.dens_wave_ratio} ({dens_col})")
    _print_matches("Temperature numerator", temp_num)
    _print_matches("Temperature denominator", temp_den)
    _print_matches("Density numerator", dens_num)
    _print_matches("Density denominator", dens_den)
    print()
    print(f"raw Te ratio       : {_fmt(temp_ratio_raw)}")
    if recomb_flux is not None:
        print(f"I_R(auroral)       : {_fmt(recomb_flux)} on Hbeta={args.recombination_hbeta_flux:g} scale")
        print(f"corrected Te ratio : {_fmt(temp_ratio)}")
    print(f"ne ratio           : {_fmt(dens_ratio)}")
    if args.curve_mode == "contour":
        print(f"[N II] contour pts : {temp_contour_count}")
        print(f"[Cl III] contour pts : {dens_contour_count}")
        if not temp_contour_count:
            print("warning           : [N II] contour is outside the requested plotting range")
        if not dens_contour_count:
            print("warning           : [Cl III] contour is outside the requested plotting range; try the inverse ratio or larger density bounds")
    else:
        print(f"visible [N II] pts : {int(np.count_nonzero(temp_mask))} / {len(temp_mask)}")
        print(f"visible [Cl III] pts : {int(np.count_nonzero(dens_mask))} / {len(dens_mask)}")
        if not np.any(temp_mask):
            print("warning           : [N II] curve is outside the requested plotting range")
        if not np.any(dens_mask):
            print("warning           : [Cl III] curve is outside the requested plotting range; try the inverse ratio or larger density bounds")
    print(f"cross Te           : {_fmt(cross_te, '.2f')} K")
    print(f"cross ne           : {_fmt(cross_ne, '.2f')} cm^-3")
    print(f"cross converged    : {cross.get('converged')}")
    print(f"boundary solution  : {on_boundary}")
    print(f"wrote              : {args.output}")
    print(f"wrote              : {args.output_eps}")
    print(f"elapsed time       : {time.perf_counter() - t0:.3f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
