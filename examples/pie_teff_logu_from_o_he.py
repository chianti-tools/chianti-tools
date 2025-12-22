"""Solve one-zone blackbody-equivalent Teff and logU from O/He ions.

Run from the source tree with, for example:

    python examples/pie_teff_logu_from_o_he.py

The solver uses the PIE atomic data in ``atomic/`` and fits the adjacent-stage
fractions O++/(O+ + O++) and He++/(He+ + He++).  The returned temperature is a
one-zone blackbody-equivalent Teff, not a model-independent stellar-atmosphere
fit.
"""

from __future__ import annotations

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from chianti_tools import pie, diagnostics
ATOMIC = ROOT / "atomic"

# PB 6 emission-line benchmark from the Hbeta=100 dereddened line scale.
# This is the Dopita--Meatheringham excitation-class Teff inferred from
# nebular emission lines; it is different from the literature stellar-spectrum
# Teff listed in table metadata for visible central stars.
H_BETA = 100.0
OIII_5007 = 1189.087
HEII_4686 = 137.443
STELLAR_SPECTRUM_TEFF = 103000.0

res = pie.solve_teff_logu_from_o_he(
    te=11300.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    sed="blackbody",
    teff_guess=100000.0,
    logu_guess=-2.5,
    atomic_data_root=ATOMIC,
)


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
print("note         : PIE Teff bounds below extend to 600,000 K so this benchmark is not excluded by the search interval.")
print()

print("One-zone blackbody PIE Teff/logU solve")
print("---------------------------------------")
print(f"success      : {res.success}")
print(f"Teff_BB [K]  : {res.teff_bb:.6g}")
print(f"logU         : {res.logu:.6g}")
print(f"residuals    : O={res.residuals[0]:.3e}, He={res.residuals[1]:.3e}")
print(f"O++/(O+ + O++) obs/model   : {res.f_o2_obs:.6f} / {res.f_o2_model:.6f}")
print(f"He++/(He+ + He++) obs/model: {res.f_he2_obs:.6f} / {res.f_he2_model:.6f}")
if not res.success:
    print("note         : no exact one-zone solution was found within the configured bounds")

print()
res2 = pie.solve_teff_logu_twozone_from_o_he(
    te=11300.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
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

print("Two-zone blackbody PIE Teff/logU diagnostic")
print("---------------------------------------------")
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
