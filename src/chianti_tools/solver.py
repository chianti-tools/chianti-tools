"""N-level atom solver."""

from __future__ import annotations

import math
from typing import Any

import numpy as np

RYD_K = 157887.518
HC_ERG_A = 1.9864458571489286e-8
COLL_COEFF = 8.629e-6


def _nlevels(elj_data: dict[str, Any], aij_data: dict[str, Any] | None = None) -> int:
    n = len(elj_data.get("level", []))
    if aij_data is not None and "aij" in aij_data:
        n = min(n, np.asarray(aij_data["aij"]).shape[0])
    return int(n)


def _omega_for_transition(omij_data: dict[str, Any], lower: int, upper: int, temperature: float) -> float:
    """Return effective collision strength for a 1-based transition."""

    l1 = np.asarray(omij_data.get("level1", []), dtype=int)
    l2 = np.asarray(omij_data.get("level2", []), dtype=int)
    strength = np.asarray(omij_data.get("strength", []), dtype=float)
    temps = np.asarray(omij_data.get("temperature", []), dtype=float)

    if strength.size == 0 or l1.size == 0 or l2.size == 0:
        return 0.0

    idx = np.where((l1 == lower) & (l2 == upper))[0]
    if idx.size == 0:
        idx = np.where((l1 == upper) & (l2 == lower))[0]
    if idx.size == 0:
        return 0.0

    row = np.asarray(strength[int(idx[0])], dtype=float)
    if row.ndim == 0:
        return float(row)
    if temps.size < 2:
        return float(row[0]) if row.size else 0.0

    mask = (temps > 0) & np.isfinite(temps) & np.isfinite(row)
    if mask.sum() < 2:
        return float(row[mask][0]) if mask.any() else 0.0
    return float(np.interp(np.log10(max(float(temperature), 1e-300)), np.log10(temps[mask]), row[mask]))


def collisional_rate_matrix(
    temperature: float,
    density: float,
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    nlevels: int | None = None,
) -> np.ndarray:
    """Return electron-collision rate matrix in s^-1.

    ``C[i,j]`` is the rate from zero-based level ``i`` to level ``j``.
    """

    T = max(float(temperature), 1e-300)
    ne = max(float(density), 0.0)
    n = int(nlevels or len(elj_data["level"]))
    g = np.asarray(elj_data["g"], dtype=float)[:n]
    e = np.asarray(elj_data["ej"], dtype=float)[:n]
    C = np.zeros((n, n), dtype=float)
    sqrtT = math.sqrt(T)

    for lower in range(1, n + 1):
        for upper in range(lower + 1, n + 1):
            ups = _omega_for_transition(omij_data, lower, upper, T)
            if ups <= 0 or not np.isfinite(ups):
                continue
            gl = max(float(g[lower - 1]), 1e-300)
            gu = max(float(g[upper - 1]), 1e-300)
            de_cm = max(float(e[upper - 1] - e[lower - 1]), 0.0)
            de_over_k = 1.438776877 * de_cm
            boltz = math.exp(-de_over_k / T) if de_over_k > 0 else 1.0
            q_lu = COLL_COEFF * ups / (gl * sqrtT) * boltz
            q_ul = COLL_COEFF * ups / (gu * sqrtT)
            C[lower - 1, upper - 1] += ne * q_lu
            C[upper - 1, lower - 1] += ne * q_ul
    return C


def _normalize_population_solver(solver: str | None = None) -> str:
    """Return the normalized population-solver backend name.

    ``auto`` uses the optional C++ shared library when it is available and
    otherwise falls back to NumPy.  ``cpp`` requires the shared library and
    raises a clear error if it has not been built or cannot be loaded.
    """

    name = "numpy" if solver is None else str(solver).lower()
    if name in {"numpy", "python"}:
        return "numpy"
    if name in {"cpp", "c++"}:
        from . import cpp_backend
        cpp_backend.load_library()
        return "cpp"
    if name in {"f90", "fortran", "fortran90"}:
        from . import f90_backend
        f90_backend.load_library()
        return "f90"
    if name == "auto":
        try:
            from . import cpp_backend
            cpp_backend.load_library()
            return "cpp"
        except Exception:
            try:
                from . import f90_backend
                f90_backend.load_library()
                return "f90"
            except Exception:
                return "numpy"
    raise ValueError("Unknown population solver {!r}; use 'numpy', 'auto', 'cpp', or 'f90'.".format(solver))


def _solve_populations_numpy_from_rates(rate_matrix: np.ndarray) -> np.ndarray:
    """Solve statistical equilibrium from a zero-based rate matrix using NumPy."""

    R = np.asarray(rate_matrix, dtype=float)
    n = int(R.shape[0])
    M = np.zeros((n, n), dtype=float)
    b = np.zeros(n, dtype=float)
    for i in range(n):
        M[i, i] = -np.sum(R[i, :])
        for j in range(n):
            if j != i:
                M[i, j] = R[j, i]
    M[-1, :] = 1.0
    b[-1] = 1.0

    try:
        pop = np.linalg.solve(M, b)
    except np.linalg.LinAlgError:
        pop = np.zeros(n, dtype=float)
        pop[0] = 1.0
    return _clean_population(pop)


def _clean_population(pop: np.ndarray) -> np.ndarray:
    """Return finite, non-negative, normalized populations."""

    out = np.asarray(pop, dtype=float)
    out = np.where(np.isfinite(out), out, 0.0)
    out = np.maximum(out, 0.0)
    s = float(out.sum())
    if s > 0:
        out = out / s
    return out


def _solve_populations_from_rates(rate_matrix: np.ndarray, solver: str | None = None) -> np.ndarray:
    """Solve populations from a zero-based rate matrix with the requested backend."""

    backend = _normalize_population_solver(solver)
    if backend == "cpp":
        from . import cpp_backend
        try:
            return _clean_population(cpp_backend.solve_populations_from_rates(rate_matrix))
        except RuntimeError:
            # Match the robustness of the NumPy path for singular or
            # ill-conditioned systems by falling back to the established NumPy
            # behavior.  Missing-library errors are raised earlier by
            # _normalize_population_solver for explicit ``cpp`` requests.
            return _solve_populations_numpy_from_rates(rate_matrix)
    if backend == "f90":
        from . import f90_backend
        try:
            return _clean_population(f90_backend.solve_populations_from_rates(rate_matrix))
        except RuntimeError:
            return _solve_populations_numpy_from_rates(rate_matrix)
    return _solve_populations_numpy_from_rates(rate_matrix)


def _calc_populations_from_data(
    temperature: float,
    density: float,
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None = None,
    solver: str | None = None,
) -> np.ndarray:
    """Solve statistical-equilibrium populations for one ion."""

    n = int(nlevels or _nlevels(elj_data, aij_data))
    A_lower_upper = np.asarray(aij_data["aij"], dtype=float)[:n, :n]
    R = np.zeros((n, n), dtype=float)

    # Radiative decay upper -> lower. aij[lower-1, upper-1].
    for lower in range(n):
        for upper in range(n):
            aval = A_lower_upper[lower, upper]
            if aval > 0:
                R[upper, lower] += aval

    R += collisional_rate_matrix(temperature, density, elj_data, omij_data, nlevels=n)
    return _solve_populations_from_rates(R, solver=solver)


def _calc_crit_density_from_data(
    temperature: float,
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None = None,
) -> np.ndarray:
    """Estimate critical density for each level.

    Uses ``ncrit = sum(A_ul) / sum(q_ul)`` for downward transitions.
    Level 1 is returned as 0 by convention.
    """

    n = int(nlevels or _nlevels(elj_data, aij_data))
    A = np.asarray(aij_data["aij"], dtype=float)[:n, :n]
    C = collisional_rate_matrix(temperature, 1.0, elj_data, omij_data, nlevels=n)
    ncrit = np.zeros(n, dtype=float)
    for upper in range(1, n):
        arad = float(np.sum(A[:upper, upper]))
        # Critical density is estimated from all collisional depopulation
        # channels out of the level, not only downward transitions.
        qout = float(np.sum(C[upper, :]) - C[upper, upper])
        ncrit[upper] = arad / qout if qout > 0 else np.inf
    return ncrit


def _load_atomic_data_for_solver(ion_name: str, level_num: int | None = None, root: str | None = None):
    from . import io
    elj = io.read_elj(ion_name, root=root, level_num=level_num)
    aij = io.read_aij(ion_name, root=root, level_num=level_num)
    omij = io.read_omij(ion_name, root=root, level_num=level_num)
    return elj, omij, aij


def calc_populations(
    ion_or_temperature=None,
    temperature: float | None = None,
    density: float | None = None,
    elj_data: dict[str, Any] | None = None,
    omij_data: dict[str, Any] | None = None,
    aij_data: dict[str, Any] | None = None,
    nlevels: int | None = None,
    level_num: int | None = None,
    root: str | None = None,
    solver: str | None = None,
    pop_solver: str | None = None,
) -> np.ndarray:
    """Solve statistical-equilibrium populations.

    Supports both explicit-data style and ion-name style.

    Examples
    --------
    ``calc_populations(10000.0, 1000.0, elj, omij, aij)``

    ``calc_populations("s_ii", temperature=10000.0, density=1000.0, level_num=5)``

    ``solver`` and ``pop_solver`` are aliases for the population backend.
    Supported values are ``"numpy"``, ``"auto"``, ``"cpp"``, and ``"f90"``.  ``"auto"``
    uses the optional C++ shared library when it is available and otherwise
    falls back to NumPy.  ``"cpp"`` requires the shared library and raises a
    clear error if it has not been built.
    """

    if nlevels is None:
        nlevels = level_num
    backend = pop_solver if pop_solver is not None else solver

    # Ion-name style
    if isinstance(ion_or_temperature, str):
        if temperature is None or density is None:
            raise ValueError("Use calc_populations('s_ii', temperature=..., density=...).")
        if elj_data is None or omij_data is None or aij_data is None:
            elj_data, omij_data, aij_data = _load_atomic_data_for_solver(ion_or_temperature, level_num=nlevels, root=root)
        return _calc_populations_from_data(float(temperature), float(density), elj_data, omij_data, aij_data, nlevels=nlevels, solver=backend)

    # Old positional style: calc_populations(T, ne, elj, omij, aij)
    if ion_or_temperature is not None and not isinstance(ion_or_temperature, str):
        if isinstance(density, dict) and isinstance(elj_data, dict) and isinstance(omij_data, dict):
            return _calc_populations_from_data(float(ion_or_temperature), float(temperature), density, elj_data, omij_data, nlevels=nlevels, solver=backend)
        if temperature is not None and density is not None and elj_data is not None and omij_data is not None and aij_data is not None:
            return _calc_populations_from_data(float(ion_or_temperature), float(temperature), density, elj_data, omij_data, nlevels=nlevels, solver=backend)

    # Keyword explicit-data style
    if temperature is None or density is None or elj_data is None or omij_data is None or aij_data is None:
        raise ValueError("temperature, density, elj_data, omij_data, and aij_data are required.")
    return _calc_populations_from_data(float(temperature), float(density), elj_data, omij_data, aij_data, nlevels=nlevels, solver=backend)


def calc_crit_density(
    ion_or_temperature=None,
    temperature: float | None = None,
    elj_data: dict[str, Any] | None = None,
    omij_data: dict[str, Any] | None = None,
    aij_data: dict[str, Any] | None = None,
    nlevels: int | None = None,
    level_num: int | None = None,
    root: str | None = None,
) -> np.ndarray:
    """Estimate critical density for each level.

    Supports ``calc_crit_density('s_ii', temperature=10000, level_num=5)`` and
    the explicit-data styles.
    """

    if nlevels is None:
        nlevels = level_num

    if isinstance(ion_or_temperature, str):
        if temperature is None:
            raise ValueError("Use calc_crit_density('s_ii', temperature=...).")
        if elj_data is None or omij_data is None or aij_data is None:
            elj_data, omij_data, aij_data = _load_atomic_data_for_solver(ion_or_temperature, level_num=nlevels, root=root)
        return _calc_crit_density_from_data(float(temperature), elj_data, omij_data, aij_data, nlevels=nlevels)

    # Old positional style: calc_crit_density(T, elj, omij, aij)
    if ion_or_temperature is not None and not isinstance(ion_or_temperature, str):
        if isinstance(temperature, dict) and isinstance(elj_data, dict) and isinstance(omij_data, dict):
            return _calc_crit_density_from_data(float(ion_or_temperature), temperature, elj_data, omij_data, nlevels=nlevels)
        if temperature is None:
            temperature = ion_or_temperature

    if temperature is None or elj_data is None or omij_data is None or aij_data is None:
        raise ValueError("temperature, elj_data, omij_data, and aij_data are required.")
    return _calc_crit_density_from_data(float(temperature), elj_data, omij_data, aij_data, nlevels=nlevels)
