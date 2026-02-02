"""Compare DM90 and PIE line-ratio Teff diagnostics for PB 6.

Run from the source tree with, for example:

    python examples/pie_teff_logu_from_o_he.py

The DM90 benchmark uses the nebular emission-line excitation-class scale.  The
default PIE emission-line example uses the current flux-proxy estimator, which
fits the same observable ratios, [O III] 5007/Hbeta and He II 4686/Hbeta, using
PIE O++ and He++ response curves and calibrated proxy scales.  This default
flux-proxy Teff estimate does not use O/H, He/H, or ionic abundances.  The PB 6
ionic abundances are used only by the optional ionic-fraction diagnostics.
Use ``--include-ionic-diagnostics`` to print them.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from chianti_tools import pie, diagnostics

ATOMIC = ROOT / "atomic"

# PB 6 emission-line benchmark from the Hbeta=100 dereddened line scale.
H_BETA = 100.0
OIII_5007 = 1189.087
HEII_4686 = 137.443
STELLAR_SPECTRUM_TEFF = 103000.0
# Use the PB 6 [O III] CEL temperature from table6 for the [O III]/Hbeta line-ratio benchmark.
# Earlier versions used 11300 K here, which made this standalone example inconsistent
# with benchmark_pie_line_ratio_dm90_apjs257.py.
TE = 14220.0
NE = 1800.0
O_PLUS = 4.92764e-5
O_PLUSPLUS = 1.45255e-4
HE_PLUS = 4.571410e-2
HE_PLUSPLUS = 1.028380e-1
HE_H_ICF = HE_PLUS + HE_PLUSPLUS
O_H_ICF = (O_PLUS + O_PLUSPLUS) * (HE_H_ICF / HE_PLUS) ** (2.0 / 3.0)


def _is_flux_proxy_result(line_res) -> bool:
    """Return True for the current abundance-free flux-proxy result object."""
    return str(getattr(line_res, "abundance_mode", "")).lower() == "flux_proxy" or hasattr(line_res, "proxy_feasible")


def _print_line_ratio_result(line_res):
    is_proxy = _is_flux_proxy_result(line_res)
    print(f"success      : {line_res.success}")
    print(f"Teff_BB [K]  : {line_res.teff_bb:.6g}")
    print(f"logU         : {line_res.logu:.6g}")
    status = getattr(line_res, "status", None)
    if status:
        print(f"status       : {status}")
    r = getattr(line_res, "residuals", (float("nan"), float("nan")))
    print(f"residuals    : [O III]={r[0]:.3e}, He II={r[1]:.3e}")
    print(f"[O III]5007/Hbeta obs/model : {line_res.oiii_hbeta_obs:.6g} / {line_res.oiii_hbeta_model:.6g}")
    print(f"He II4686/Hbeta obs/model   : {line_res.heii4686_hbeta_obs:.6g} / {line_res.heii4686_hbeta_model:.6g}")

    if is_proxy:
        print(f"required proxy f(O++)        : {line_res.f_o2_required:.6g}")
        print(f"required proxy f(He++)       : {line_res.f_he2_required:.6g}")
        print(f"model proxy f(O++), f(He++) : {line_res.f_o2_model:.6g}, {line_res.f_he2_model:.6g}")
        print(f"proxy feasible?              : {line_res.line_ratio_feasible_from_abundances}")
    else:
        print(f"required f(O++) from lines   : {line_res.f_o2_required:.6g}")
        print(f"required f(He++) from lines  : {line_res.f_he2_required:.6g}")
        print(f"model f(O++), f(He++)        : {line_res.f_o2_model:.6g}, {line_res.f_he2_model:.6g}")
        print(f"abundance feasible?          : {line_res.line_ratio_feasible_from_abundances}")
        if getattr(line_res, "o_h_min_required", float("nan")) == getattr(line_res, "o_h_min_required", float("nan")):
            print(f"min O/H for [O III] ratio    : {line_res.o_h_min_required:.6g}")
        if getattr(line_res, "he_h_min_required", float("nan")) == getattr(line_res, "he_h_min_required", float("nan")):
            print(f"min He/H for He II ratio     : {line_res.he_h_min_required:.6g}")

    if getattr(line_res, "infeasibility_reasons", ()):  # works for both result types
        for reason in line_res.infeasibility_reasons:
            print(f"warning      : {reason}")
    if not line_res.success:
        if is_proxy:
            print("note         : no exact one-zone flux-proxy solution was found for the adopted proxy scales, SED, and bounds")
            print("note         : Teff_BB is the best one-zone proxy estimate; inspect Teff_O3/Teff_HeII when printed by the benchmark for line-specific tension")
        else:
            print("note         : no exact one-zone abundance-dependent line-ratio solution was found for the adopted abundances, SED, and bounds")

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--include-ionic-diagnostics",
        action="store_true",
        help="Also print the O/He ionic-fraction one-zone and two-zone diagnostics.",
    )
    parser.add_argument(
        "--include-he-rich-sensitivity",
        action="store_true",
        help="Also print the older fixed He/H=0.24 abundance-sensitivity diagnostic.",
    )
    args = parser.parse_args()

    dm_ec = diagnostics.calc_ec(
        hbeta=H_BETA,
        oiii_5007=OIII_5007,
        heii_4686=HEII_4686,
        method="DM90",
    )
    dm_teff = diagnostics.calc_teff(ec=dm_ec, method="DM90")

    print("Dopita--Meatheringham emission-line EC/Teff benchmark")
    print("-------------------------------------------------------")
    print(f"EC_DM90      : {dm_ec:.7g}")
    print(f"Teff_DM90 [K]: {dm_teff:.6g}")
    print(f"Teff_stellar : {STELLAR_SPECTRUM_TEFF:.6g}  (stellar-spectrum reference, not the EC result)")
    print("note         : DM90 is an emission-line excitation scale; it can exceed the visible stellar-spectrum Teff if an additional hard ionizing source is present.")
    print()

    try:
        line_res = pie.calc_teff_emis(
            te=TE,
            ne=NE,
            hbeta=H_BETA,
            oiii_5007=OIII_5007,
            heii_4686=HEII_4686,
            sed="blackbody",
            teff_guess=dm_teff,
            logu_guess=-2.5,
            teff_bounds=(30000.0, 600000.0),
            atomic_data_root=ATOMIC,
        )
    except Exception as exc:
        line_res = None
        print("One-zone blackbody PIE flux-proxy Teff/logU estimate")
        print("------------------------------------------------------")
        print("available    : False")
        print(f"note         : {exc}")
        print()
    else:
        print("One-zone blackbody PIE flux-proxy Teff/logU estimate")
        print("------------------------------------------------------")
        _print_line_ratio_result(line_res)
        print(f"adopted Te   : {TE:.6g} K  ([O III] CEL temperature used for this one-temperature benchmark)")
        print("note         : this flux-proxy estimate uses only [O III]5007/Hbeta and He II4686/Hbeta, not O/H, He/H, or ionic abundances.")
        print("note         : it is intended for DM90-like emission-line comparisons; it is not the empirical DM90 formula.")
        print()

        if args.include_he_rich_sensitivity:
            # Diagnostic only: PB 6 and other Type-I / H-deficient PN systems can be
            # He-rich.  A larger adopted He/H reduces the required He++ fraction and
            # can move the one-zone blackbody line-ratio solution toward the DM90
            # scale.  This is not part of the final clean API output; it is an
            # explicit abundance-sensitivity check in this example.
            line_res_he_rich = pie.calc_teff_emis(
                method="abundance",
                te=TE,
                ne=NE,
                hbeta=H_BETA,
                oiii_5007=OIII_5007,
                heii_4686=HEII_4686,
                o_h=4.9e-4,
                he_h=0.24,
                sed="blackbody",
                teff_guess=dm_teff,
                logu_guess=-3.6,
                teff_bounds=(30000.0, 600000.0),
                atomic_data_root=ATOMIC,
            )
            print("One-zone blackbody PIE abundance-dependent line-ratio diagnostic: He-rich case")
            print("--------------------------------------------------------------------------------")
            print("adopted He/H : 0.24  (diagnostic sensitivity value only)")
            _print_line_ratio_result(line_res_he_rich)
            print("note         : this optional section uses the older abundance-dependent inverse, not the default flux-proxy estimator.")
            print()

    if not args.include_ionic_diagnostics:
        print("O/He ionic-fraction diagnostics")
        print("-------------------------------")
        print("not printed by default; run with --include-ionic-diagnostics to show them")
        print("note         : these diagnostics fit ionic fractions, not the DM90 line-ratio excitation scale.")
        return

    res = pie.calc_teff_ions(
        te=TE,
        ne=NE,
        o_plus=O_PLUS,
        o_plusplus=O_PLUSPLUS,
        he_plus=HE_PLUS,
        he_plusplus=HE_PLUSPLUS,
        sed="blackbody",
        teff_guess=100000.0,
        logu_guess=-2.5,
        atomic_data_root=ATOMIC,
    )

    print("One-zone blackbody PIE O/He ionic-fraction Teff/logU solve")
    print("------------------------------------------------------------")
    print(f"success      : {res.success}")
    print(f"Teff_BB [K]  : {res.teff_bb:.6g}")
    print(f"logU         : {res.logu:.6g}")
    print(f"residuals    : O={res.residuals[0]:.3e}, He={res.residuals[1]:.3e}")
    print(f"O++/(O+ + O++) obs/model   : {res.f_o2_obs:.6f} / {res.f_o2_model:.6f}")
    print(f"He++/(He+ + He++) obs/model: {res.f_he2_obs:.6f} / {res.f_he2_model:.6f}")
    if not res.success:
        print("note         : no exact one-zone ionic-fraction solution was found within the configured bounds")
    print("note         : this diagnostic fits ionic fractions, not the DM90 line-ratio excitation scale.")

    print()
    res2 = pie.calc_teff_twozone_ions(
        te=TE,
        ne=NE,
        o_plus=O_PLUS,
        o_plusplus=O_PLUSPLUS,
        he_plus=HE_PLUS,
        he_plusplus=HE_PLUSPLUS,
        sed="blackbody",
        teff_guess=100000.0,
        teff_bounds=(30000.0, 600000.0),
        n_teff=13,
        logu_high_min=-4.0,
        logu_high_max=-2.0,
        n_high=13,
        representative="softest",
        atomic_data_root=ATOMIC,
    )

    print("Two-zone blackbody PIE O/He ionic-fraction diagnostic")
    print("-------------------------------------------------------")
    print(f"available    : {res2.available}")
    print(f"success      : {res2.success}")
    if res2.available:
        print(f"selection    : {res2.selection_method}")
        print(f"Teff_BB rep  : {res2.teff_bb:.6g}")
        print(f"Teff_BB range: {res2.teff_min:.6g} -- {res2.teff_max:.6g}")
        print(f"Teff_BB soft : {res2.teff_bb_softest:.6g}")
        print(f"Teff_BB reg  : {res2.teff_bb_regularized:.6g}")
        print(f"logU_low     : {res2.logu_low:.6g}")
        print(f"logU_high    : {res2.logu_high:.6g}")
        print(f"logU_eff     : {res2.logu_eff_linear_u:.6g}  (linear-U weighted summary)")
        print(f"weight_high  : {res2.weight_high:.6g}")
        print(f"n_Teff_valid : {res2.n_teff_valid} / {res2.n_teff}")
        print(f"n_valid      : {res2.n_valid_total}")
        print(f"residuals    : O={res2.residuals[0]:.3e}, He={res2.residuals[1]:.3e}")
        print(f"O++/(O+ + O++) obs/model   : {res2.f_o2_obs:.6f} / {res2.f_o2_model:.6f}")
        print(f"He++/(He+ + He++) obs/model: {res2.f_he2_obs:.6f} / {res2.f_he2_model:.6f}")
        print("note         : Teff is selected without empirical Teff input; two-zone result remains model/selection dependent")
        print("note         : this O/He ionic-fraction diagnostic is not calibrated to reproduce the DM90 EC--Teff scale.")
    else:
        print(f"note         : {res2.message}")


if __name__ == "__main__":
    main()
