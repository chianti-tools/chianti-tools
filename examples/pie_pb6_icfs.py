#!/usr/bin/env python3
"""PB 6 two-zone PIE ICF example using chianti_tools.pie."""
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
    atomic_data_root=ROOT / "atomic",
    solver="cpp",
)

print("PB 6 PIE ICFs")
for elem in ("O", "N", "Ne", "S", "Cl", "Ar"):
    print(f"ICF({elem}) = {result.icf[elem].value:.6e}")
print("two-zone solution:")
print(f"  logU_low    = {result.two_zone.logu_low:.6f}")
print(f"  logU_high   = {result.two_zone.logu_high:.6f}")
print(f"  weight_high = {result.two_zone.weight_high:.6e}")
