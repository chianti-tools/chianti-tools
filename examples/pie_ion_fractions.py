#!/usr/bin/env python3
"""One-zone PIE ion-fraction example."""
from __future__ import annotations

from pathlib import Path
from chianti_tools import pie

ROOT = Path(__file__).resolve().parents[1]
fractions = pie.calc_ion_fractions(
    "O",
    te=11300.0,
    ne=1800.0,
    teff=103000.0,
    logu=-3.5,
    atomic_data_root=ROOT / "atomic",
    solver="cpp",
)

print("Oxygen PIE ion fractions at logU=-3.5")
for ion, frac in fractions.items():
    if frac > 1e-8:
        print(f"{ion:5s} {frac:.6e}")
