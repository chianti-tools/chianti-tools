"""Line emissivity utilities."""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from .atom import levels_to_pairs
from .solver import HC_ERG_A, calc_populations


def wavelength_for_pair(aij_data: dict[str, Any], lower: int, upper: int) -> float:
    """Return wavelength for a 1-based lower/upper transition pair."""

    if "wavelength" in aij_data and "level1" in aij_data and "level2" in aij_data:
        l1 = np.asarray(aij_data["level1"], dtype=int)
        l2 = np.asarray(aij_data["level2"], dtype=int)
        w = np.asarray(aij_data["wavelength"], dtype=float)
        idx = np.where((l1 == lower) & (l2 == upper))[0]
        if idx.size:
            return float(w[int(idx[0])])
    if "wavelength_matrix" in aij_data:
        return float(np.asarray(aij_data["wavelength_matrix"])[lower - 1, upper - 1])
    return np.nan


def calc_emissivity(
    temperature: float,
    density: float,
    atomic_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None = None,
    level_num: int | None = None,
) -> float:
    """Return line emissivity coefficient per ion per electron.

    The result is approximately ``j_line`` in erg cm^3 s^-1, so volume
    emissivity is ``ne * n_ion * j_line``.
    """

    if nlevels is None:
        nlevels = level_num
    pairs = levels_to_pairs(atomic_levels)
    pop = calc_populations(temperature, density, elj_data, omij_data, aij_data, nlevels=nlevels)
    A = np.asarray(aij_data["aij"], dtype=float)
    total = 0.0
    for lower, upper in pairs:
        if lower < 1 or upper < 1 or lower > A.shape[0] or upper > A.shape[1] or upper > len(pop):
            continue
        aval = float(A[lower - 1, upper - 1])
        if aval <= 0:
            continue
        wave = wavelength_for_pair(aij_data, lower, upper)
        if not np.isfinite(wave) or wave <= 0:
            e = np.asarray(elj_data["ej"], dtype=float)
            de = float(e[upper - 1] - e[lower - 1])
            wave = 1.0e8 / de if de > 0 else np.nan
        if np.isfinite(wave) and wave > 0:
            total += float(pop[upper - 1]) * aval * HC_ERG_A / wave
    ne = max(float(density), 1.0e-300)
    return float(total / ne)


def line_ratio(
    temperature: float,
    density: float,
    upper_levels: str | Sequence[int],
    lower_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None = None,
    level_num: int | None = None,
) -> float:
    """Return emissivity ratio between two transition groups."""

    if nlevels is None:
        nlevels = level_num
    num = calc_emissivity(temperature, density, upper_levels, elj_data, omij_data, aij_data, nlevels=nlevels)
    den = calc_emissivity(temperature, density, lower_levels, elj_data, omij_data, aij_data, nlevels=nlevels)
    return num / den if den > 0 else np.nan
