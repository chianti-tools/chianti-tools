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

from chianti_tools import pie
ATOMIC = ROOT / "atomic"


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

print("One-zone blackbody PIE Teff/logU solve")
print("---------------------------------------")
print(f"success      : {res.success}")
print(f"Teff_BB [K]  : {res.teff_bb:.6g}")
print(f"logU         : {res.logu:.6g}")
print(f"residuals    : O={res.residuals[0]:.3e}, He={res.residuals[1]:.3e}")
print(f"O++/(O+ + O++) obs/model   : {res.f_o2_obs:.6f} / {res.f_o2_model:.6f}")
print(f"He++/(He+ + He++) obs/model: {res.f_he2_obs:.6f} / {res.f_he2_model:.6f}")
if not res.success:
    print("note         : no exact one-zone solution was found within the default bounds")
