#!/usr/bin/env python3
"""Fast PB 6 MC PIE-ICF example using solution_resample."""
from __future__ import annotations

from pathlib import Path
from chianti_tools import pie

ROOT = Path(__file__).resolve().parents[1]

result = pie.calc_icfs(
    teff=103000.0,
    te=11300.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    o_plus_err=2.5e-6,
    o_plusplus_err=7.3e-6,
    he_plus_err=2.3e-3,
    he_plusplus_err=5.1e-3,
    teff_err=0.0,
    te_err=0.0,
    ne_err=0.0,
    atomic_data_root=ROOT / "atomic",
    error_method="mc",
    mc_mode="solution_resample",
    calib_nsample=50,
    nsample=1000,
    sample_distribution="normal",
    ci=68,
    seed=12345,
    solver="cpp",
)

print("PB 6 MC PIE ICFs")
for elem in ("O", "N", "Ne", "S", "Cl", "Ar"):
    val = result.icf[elem]
    print(f"ICF({elem}) = {val.median:.6e} [{val.lower:.6e}, {val.upper:.6e}]")
print("timing:", result.timing)
