#!/usr/bin/env python3
"""Heavy-element ORL plasma diagnostics with weighted least squares.

This example demonstrates the first-pass ORL plasma-diagnostic API using
Danehkar (2021) CDS/VizieR table values.

Examples::

    python examples/orl_plasma_diagnostics.py

It writes two diagnostic plots when Matplotlib is available::

    orl_diagnostic_ic1297_cii.png
    orl_diagnostic_ngc6578_cii_oii_nii.png
"""
from __future__ import annotations

import time

import numpy as np

from chianti_tools import rc


def _print_result(title: str, result) -> None:
    print(title)
    print("-" * len(title))
    print(f"ion          : {result.ion}")
    print(f"Te           : {result.temperature:.2f} K")
    print(f"ne           : {result.density:.2f} cm^-3")
    print(f"abundance    : {result.abundance:.5e}")
    print(f"chi2         : {result.chi2:.5g}")
    print(f"reduced chi2 : {result.reduced_chi2:.5g}")
    print("lines:")
    for row in result.line_set:
        model_wave = row.get("model_wavelength", row["wavelength"])
        wave_note = "" if abs(model_wave - row["wavelength"]) < 1.0e-6 else f" model_wave={model_wave:.2f}"
        print(
            f"  {row['wavelength']:8.2f} A{wave_note:18s} "
            f"obs={row['observed']:10.4g}  model={row['model']:10.4g}  "
            f"resid={row['residual']: .3g}"
        )
    print()


def _run_optional(title: str, func):
    """Run an optional diagnostic block without stopping the whole example."""

    t_block = time.perf_counter()
    try:
        result = func()
    except Exception as exc:
        print(title)
        print("-" * len(title))
        print("skipped      : no finite solution for the selected lines/grid")
        print(f"reason       : {exc}")
        print(f"elapsed      : {time.perf_counter() - t_block:.3f} s")
        print()
        return None
    _print_result(title, result)
    print(f"elapsed      : {time.perf_counter() - t_block:.3f} s\n")
    return result


def _plot_cii(result, title, output, reference_temperature=None):
    """Paper-style C II log chi-square curve."""

    try:
        import matplotlib.pyplot as plt
    except Exception:
        return
    if result is None or "chi2_grid" not in result:
        return
    temps = np.asarray(result["temperature_grid"], dtype=float)
    chi = np.asarray(result["chi2_grid"], dtype=float)[:, 0]
    mask = np.isfinite(temps) & np.isfinite(chi) & (chi > 0)
    if not np.any(mask):
        return
    fig, ax = plt.subplots(figsize=(4.8, 4.0), constrained_layout=True)
    ax.plot(np.log10(temps[mask]), np.log10(chi[mask]), color="black", lw=1.3)
    if reference_temperature is not None and reference_temperature > 0:
        ax.axvline(np.log10(reference_temperature), color="0.75", lw=1.0)
    if np.isfinite(result.temperature) and result.temperature > 0:
        ax.axvline(np.log10(result.temperature), color="0.45", lw=1.0, ls="--")
    ax.set_xlim(2.0, 4.5)
    ax.tick_params(direction="in", top=True, right=True, which="both")
    ax.minorticks_on()
    ax.set_xlabel(r"log $T_e$")
    ax.set_ylabel(r"log $\chi^2$")
    ax.set_title(title)
    fig.savefig(output, dpi=160)
    plt.close(fig)


def _relative_log_chi2(chi):
    """Return a paper-style relative log chi-square image."""

    chi = np.asarray(chi, dtype=float)
    finite = np.isfinite(chi)
    if not np.any(finite):
        return chi
    cmax = float(np.nanmax(chi[finite]))
    if cmax <= 0:
        cmax = 1.0
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.log10(chi / cmax)


def _plot_ngc6578(results):
    """Paper-style NGC 6578 C II/O II/N II ORL diagnostic plots."""

    try:
        import matplotlib.pyplot as plt
    except Exception:
        return
    cii, oii, nii = results
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 3.6), constrained_layout=True)

    if cii is not None and "chi2_grid" in cii:
        temps = np.asarray(cii["temperature_grid"], dtype=float)
        chi = np.asarray(cii["chi2_grid"], dtype=float)[:, 0]
        mask = np.isfinite(temps) & np.isfinite(chi) & (chi > 0)
        if np.any(mask):
            axes[0].plot(np.log10(temps[mask]), np.log10(chi[mask]), color="black", lw=1.2)
            axes[0].axvline(np.log10(1300.0), color="0.75", lw=1.0)
            axes[0].axvline(np.log10(cii.temperature), color="0.45", lw=1.0, ls="--")
    axes[0].set_title("NGC 6578: C II ORLs")
    axes[0].set_xlim(2.0, 4.5)
    axes[0].set_xlabel(r"log $T_e$")
    axes[0].set_ylabel(r"log $\chi^2$")
    axes[0].tick_params(direction="in", top=True, right=True, which="both")
    axes[0].minorticks_on()

    references = {
        "O II": (2100.0, 80600.0),
        "N II": (6600.0, 80600.0),
    }
    for ax, result, ion_label in [(axes[1], oii, "O II"), (axes[2], nii, "N II")]:
        ax.set_title(f"NGC 6578: relative log $\\chi^2$ ({ion_label} ORLs)")
        if result is not None and "chi2_grid" in result:
            temps = np.asarray(result["temperature_grid"], dtype=float)
            dens = np.asarray(result["density_grid"], dtype=float)
            chi = np.asarray(result["chi2_grid"], dtype=float)
            z = _relative_log_chi2(chi)
            x = np.log10(dens)
            y = np.log10(temps)
            im = ax.pcolormesh(x, y, z, shading="auto")
            ref_te, ref_ne = references[ion_label]
            ax.axhline(np.log10(ref_te), color="white", lw=1.0)
            ax.axvline(np.log10(ref_ne), color="white", lw=1.0)
            if np.isfinite(result.temperature) and np.isfinite(result.density):
                ax.axhline(np.log10(result.temperature), color="0.8", lw=0.8, ls="--")
                ax.axvline(np.log10(result.density), color="0.8", lw=0.8, ls="--")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        ax.set_xlim(2.0, 5.0)
        ax.set_ylim(2.0, 4.4)
        ax.set_xlabel(r"log $N_e$")
        ax.set_ylabel(r"log $T_e$")
        ax.tick_params(direction="in", top=True, right=True, which="both")
        ax.minorticks_on()

    fig.savefig("orl_diagnostic_ngc6578_cii_oii_nii.png", dpi=160)
    plt.close(fig)


def main() -> int:
    print("Heavy-element ORL plasma diagnostics")
    print("====================================")
    print("Dereddened ORL intensities are on an I(Hbeta)=100 scale.")
    print("Gray/white reference lines in the plots mark the published Danehkar (2021)")
    print("Table 8 values; dashed gray lines mark the minima from the current")
    print("chianti-tools coefficient/fitting layer, which may differ.")
    print("The example uses abundance_mode='idl_iterative' to follow the IDL")
    print("run_abund_v3.pro algorithm more closely than the default best-fit scale.")
    print()
    try:
        rc.read_h_i_aeff()
    except Exception as exc:
        print("This example requires AtomNeb/rc2atomneb recombination data.")
        print("Set the rc_data path with chianti_tools.rc.set_rc_root(...),")
        print("or run chianti_tools.download_rc() before using the example.")
        print(f"Reason: {exc}")
        return 1

    # IC 1297 D21 C II values from Danehkar (2021), table 4:
    # 6151.43: I=0.036, +24.8/-21.6 percent
    # 6461.95: I=0.081, +24.1/-22.8 percent
    # Table 8 reference: Te(C II)=7500 K, -2100/+5800 K.
    # Use the adopted CEL density Ne([S II])=2400 cm^-3.
    ic1297_cii = _run_optional(
        "IC 1297 C II temperature-only ORL diagnostic",
        lambda: rc.calc_orl_temperature_diagnostic(
            "c_ii",
            {
                6151.43: (0.036, 0.036 * 0.248),
                6461.95: (0.081, 0.081 * 0.241),
            },
            density=2400.0,
            temperature_grid=np.logspace(2.0, 4.4, 180),
            min_error_fraction=0.05,
            abundance_mode="idl_iterative",
            initial_temperature=7500.0,
            initial_density=2400.0,
        ),
    )
    _plot_cii(ic1297_cii, "IC 1297: C II ORLs", "orl_diagnostic_ic1297_cii.png", reference_temperature=7500.0)

    # NGC 6578 D21 C II values from Danehkar (2021), tables 4 and 8:
    # 6151.43: I=0.030, +39.3/-41.8 percent
    # 6461.95: I=0.127, +7.6/-7.9 percent
    # Table 8 reference: Te(C II)=1300 K.
    ngc6578_cii = _run_optional(
        "NGC 6578 C II temperature-only ORL diagnostic",
        lambda: rc.calc_orl_temperature_diagnostic(
            "c_ii",
            {
                6151.43: (0.030, 0.030 * 0.393),
                6461.95: (0.127, 0.127 * 0.076),
            },
            density=2400.0,
            temperature_grid=np.logspace(2.0, 4.4, 180),
            min_error_fraction=0.05,
            abundance_mode="idl_iterative",
            initial_temperature=1300.0,
            initial_density=2400.0,
        ),
    )

    # NGC 6578 O II line set from Danehkar (2021), tables 4 and 8:
    # 4477.90 I=0.133; 4491.23 I=0.106; 4602.13 I=0.039;
    # 4661.63 I=0.381; 4890.86 I=0.108.
    # Reference: Te=2100 K (-900/+17300), Ne=80600 cm^-3 (-78000/+0).
    ngc6578_oii = _run_optional(
        "NGC 6578 O II Te-Ne ORL diagnostic",
        lambda: rc.calc_orl_plasma_diagnostic(
            "o_ii",
            {
                4477.90: (0.133, 0.133 * 0.339),
                4491.23: (0.106, 0.106 * 0.713),
                4602.13: (0.039, 0.039 * 0.750),
                4661.63: (0.381, 0.381 * 0.110),
                4890.86: (0.108, 0.108 * 0.234),
            },
            temperature_grid=np.logspace(2.0, 4.4, 80),
            density_grid=np.logspace(2.0, 5.0, 70),
            min_error_fraction=0.05,
            wavelength_tolerance=1.5,
            abundance_mode="idl_iterative",
            initial_temperature=2100.0,
            initial_density=80600.0,
        ),
    )

    # NGC 6578 N II line set from Danehkar (2021), tables 4 and 8:
    # 4432.73 I=0.108; 4788.13 I=0.055; 5676.02 I=0.040;
    # 5686.21 I=0.059; 5927.81 I=0.026; 5941.65 I=0.024.
    # Reference: Te=6600 K (-3200/+12800), Ne=80600 cm^-3 (-80100/+0).
    ngc6578_nii = _run_optional(
        "NGC 6578 N II Te-Ne ORL diagnostic",
        lambda: rc.calc_orl_plasma_diagnostic(
            "n_ii",
            {
                4432.73: (0.108, 0.108 * 0.486),
                4788.13: (0.055, 0.055 * 0.445),
                5676.02: (0.040, 0.040 * 0.336),
                5686.21: (0.059, 0.059 * 0.230),
                5927.81: (0.026, 0.026 * 0.406),
                5941.65: (0.024, 0.024 * 0.175),
            },
            temperature_grid=np.logspace(2.0, 4.4, 80),
            density_grid=np.logspace(2.0, 5.0, 70),
            min_error_fraction=0.05,
            wavelength_tolerance=1.5,
            abundance_mode="idl_iterative",
            initial_temperature=6600.0,
            initial_density=80600.0,
        ),
    )

    _plot_ngc6578((ngc6578_cii, ngc6578_oii, ngc6578_nii))
    print("wrote        : orl_diagnostic_ic1297_cii.png")
    print("wrote        : orl_diagnostic_ngc6578_cii_oii_nii.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
