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


def _calc_emissivity_from_data(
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


def calc_emissivity(
    ion_or_temperature=None,
    temperature: float | None = None,
    density: float | None = None,
    atomic_levels: str | Sequence[int] | None = None,
    elj_data: dict[str, Any] | None = None,
    omij_data: dict[str, Any] | None = None,
    aij_data: dict[str, Any] | None = None,
    nlevels: int | None = None,
    level_num: int | None = None,
    root: str | None = None,
) -> float:
    """Return line emissivity coefficient per ion per electron.

    Supports explicit-data style and ion-name style:

    ``calc_emissivity('o_iii', temperature=10000, density=5000, atomic_levels='3,4/', level_num=5)``
    """

    if nlevels is None:
        nlevels = level_num

    if isinstance(ion_or_temperature, str):
        if temperature is None or density is None or atomic_levels is None:
            raise ValueError("Use calc_emissivity('o_iii', temperature=..., density=..., atomic_levels=...).")
        if elj_data is None or omij_data is None or aij_data is None:
            from . import io
            elj_data = io.read_elj(ion_or_temperature, root=root, level_num=nlevels)
            aij_data = io.read_aij(ion_or_temperature, root=root, level_num=nlevels)
            omij_data = io.read_omij(ion_or_temperature, root=root, level_num=nlevels)
        return _calc_emissivity_from_data(float(temperature), float(density), atomic_levels, elj_data, omij_data, aij_data, nlevels=nlevels)

    # Old positional style: calc_emissivity(T, ne, levels, elj, omij, aij)
    if ion_or_temperature is not None and not isinstance(ion_or_temperature, str):
        if isinstance(density, (str, list, tuple)) and isinstance(atomic_levels, dict) and isinstance(elj_data, dict) and isinstance(omij_data, dict):
            return _calc_emissivity_from_data(float(ion_or_temperature), float(temperature), density, atomic_levels, elj_data, omij_data, nlevels=nlevels)
        if temperature is None:
            temperature = ion_or_temperature

    if temperature is None or density is None or atomic_levels is None or elj_data is None or omij_data is None or aij_data is None:
        raise ValueError("temperature, density, atomic_levels, elj_data, omij_data, and aij_data are required.")
    return _calc_emissivity_from_data(float(temperature), float(density), atomic_levels, elj_data, omij_data, aij_data, nlevels=nlevels)
