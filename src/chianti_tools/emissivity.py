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



def _parse_wavelength_expression(wave):
    """Parse a wavelength expression such as "5007" or "6731+6716"."""
    if wave is None:
        return []
    if isinstance(wave, str):
        text = wave.strip().replace("/", "+")
        for sep in (",", ";", " "):
            text = text.replace(sep, "+")
        vals = []
        for part in text.split("+"):
            part = part.strip()
            if not part:
                continue
            # Accept simple suffixes for convenience; wavelengths are Angstrom.
            for suffix in ("angstrom", "Angstrom", "A"):
                if part.endswith(suffix):
                    part = part[: -len(suffix)].strip()
            vals.append(float(part))
        return vals
    if np.isscalar(wave):
        return [float(wave)]
    return [float(x) for x in wave]


def pairs_for_wavelengths(
    wave,
    aij_data: dict[str, Any],
    nlevels: int | None = None,
    *,
    max_delta: float | None = None,
) -> list[tuple[int, int]]:
    """Return nearest CHIANTI lower/upper level pairs for wavelength(s).

    The input wavelengths are interpreted as Angstrom.  Values may be passed as
    numbers, sequences, or strings such as ``"5007"`` or ``"6731+6716"``.
    The nearest available radiative transition in ``aij_data`` is selected.
    """

    targets = _parse_wavelength_expression(wave)
    if not targets:
        return []
    waves = np.asarray(aij_data.get("wavelength", []), dtype=float)
    l1 = np.asarray(aij_data.get("level1", []), dtype=int)
    l2 = np.asarray(aij_data.get("level2", []), dtype=int)
    aval = np.asarray(aij_data.get("a_value", aij_data.get("aij", [])), dtype=float)
    if waves.size == 0 or l1.size != waves.size or l2.size != waves.size:
        raise ValueError("aij_data must contain wavelength, level1, and level2 arrays for wavelength lookup.")
    mask = np.isfinite(waves) & (waves > 0.0) & (l1 > 0) & (l2 > 0)
    if aval.shape == waves.shape:
        mask &= np.isfinite(aval) & (aval > 0.0)
    if nlevels is not None:
        mask &= (l1 <= int(nlevels)) & (l2 <= int(nlevels))
    if not np.any(mask):
        raise ValueError("No finite radiative transitions are available for wavelength lookup.")
    ww = waves[mask]
    ll1 = l1[mask]
    ll2 = l2[mask]
    out: list[tuple[int, int]] = []
    for target in targets:
        idx = int(np.nanargmin(np.abs(ww - float(target))))
        delta = abs(float(ww[idx]) - float(target))
        if max_delta is not None and delta > float(max_delta):
            raise ValueError(f"No transition found within {max_delta} A of wavelength {target} A.")
        pair = (int(ll1[idx]), int(ll2[idx]))
        if pair not in out:
            out.append(pair)
    return out


def match_wavelengths_in_aij(
    wave,
    aij_data: dict[str, Any],
    nlevels: int | None = None,
    *,
    max_delta: float | None = None,
) -> list[dict[str, Any]]:
    """Return detailed nearest-transition matches for wavelength(s).

    Wavelengths are interpreted as Angstrom.  The input may be a number, a
    sequence, or a simple ``+`` expression such as ``"5007+4959"``.
    """

    targets = _parse_wavelength_expression(wave)
    if not targets:
        return []
    waves = np.asarray(aij_data.get("wavelength", []), dtype=float)
    l1 = np.asarray(aij_data.get("level1", []), dtype=int)
    l2 = np.asarray(aij_data.get("level2", []), dtype=int)
    aval = np.asarray(aij_data.get("a_value", aij_data.get("aij", [])), dtype=float)
    if waves.size == 0 or l1.size != waves.size or l2.size != waves.size:
        raise ValueError("aij_data must contain wavelength, level1, and level2 arrays for wavelength lookup.")
    mask = np.isfinite(waves) & (waves > 0.0) & (l1 > 0) & (l2 > 0)
    if aval.shape == waves.shape:
        mask &= np.isfinite(aval) & (aval > 0.0)
    if nlevels is not None:
        mask &= (l1 <= int(nlevels)) & (l2 <= int(nlevels))
    if not np.any(mask):
        raise ValueError("No finite radiative transitions are available for wavelength lookup.")
    idx_all = np.nonzero(mask)[0]
    ww = waves[mask]
    out: list[dict[str, Any]] = []
    seen: set[tuple[int, int]] = set()
    for target in targets:
        local = int(np.nanargmin(np.abs(ww - float(target))))
        global_idx = int(idx_all[local])
        delta = float(waves[global_idx]) - float(target)
        if max_delta is not None and abs(delta) > float(max_delta):
            raise ValueError(f"No transition found within {max_delta} A of wavelength {target} A.")
        pair = (int(l1[global_idx]), int(l2[global_idx]))
        if pair in seen:
            continue
        seen.add(pair)
        entry = {
            "target_wavelength": float(target),
            "matched_wavelength": float(waves[global_idx]),
            "delta_wavelength": float(delta),
            "level1": pair[0],
            "level2": pair[1],
            "lower_level": pair[0],
            "upper_level": pair[1],
            "transition": f"{pair[1]}->{pair[0]}",
        }
        if aval.shape == waves.shape:
            entry["a_value"] = float(aval[global_idx])
        if "label" in aij_data:
            labels = np.asarray(aij_data.get("label", []), dtype=object)
            if labels.shape == waves.shape:
                entry["label"] = labels[global_idx]
        out.append(entry)
    return out


def format_wavelength_matches(matches: Sequence[dict[str, Any]]) -> str:
    """Format wavelength-match dictionaries for printing/logging."""

    parts = []
    for m in matches:
        parts.append(
            f"{m.get('target_wavelength', np.nan):g} A -> "
            f"{m.get('matched_wavelength', np.nan):.4f} A "
            f"({int(m.get('level2'))}->{int(m.get('level1'))}, "
            f"delta={float(m.get('delta_wavelength', np.nan)):+.4g} A)"
        )
    return "; ".join(parts)


def levels_from_wavelengths(wave, aij_data: dict[str, Any], nlevels: int | None = None) -> str:
    """Return a pyEQUIB-style level string for the nearest wavelength(s)."""

    pairs = [(int(m["level1"]), int(m["level2"])) for m in match_wavelengths_in_aij(wave, aij_data, nlevels=nlevels)]
    return ",".join(f"{lo},{up}" for lo, up in pairs) + ("/" if pairs else "")


def _strip_outer_parentheses(text: str) -> str:
    text = text.strip()
    while text.startswith("(") and text.endswith(")"):
        depth = 0
        ok = True
        for i, ch in enumerate(text):
            if ch == "(":
                depth += 1
            elif ch == ")":
                depth -= 1
                if depth == 0 and i != len(text) - 1:
                    ok = False
                    break
        if not ok:
            break
        text = text[1:-1].strip()
    return text


def split_wavelength_ratio_expression(expr: str) -> tuple[str, str]:
    """Split a simple wavelength ratio expression into numerator/denominator.

    Examples are ``"6716/6731"`` and ``"4363/(5007+4959)"``.
    Terms are wavelength values in Angstrom and may be grouped with ``+``.
    """

    text = str(expr).strip().replace("L(", "(")
    if not text:
        raise ValueError("A non-empty wavelength ratio expression is required.")
    depth = 0
    slash = None
    for i, ch in enumerate(text):
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth < 0:
                raise ValueError(f"Unbalanced parentheses in wavelength ratio expression: {expr!r}")
        elif ch == "/" and depth == 0:
            if slash is not None:
                raise ValueError(f"Only one top-level '/' is supported in wavelength ratio expression: {expr!r}")
            slash = i
    if depth != 0:
        raise ValueError(f"Unbalanced parentheses in wavelength ratio expression: {expr!r}")
    if slash is None:
        raise ValueError("Wavelength ratio expression must contain a top-level '/' such as '6716/6731'.")
    num = _strip_outer_parentheses(text[:slash])
    den = _strip_outer_parentheses(text[slash + 1:])
    if not num or not den:
        raise ValueError(f"Invalid wavelength ratio expression: {expr!r}")
    return num, den


def level_strings_from_wave_ratio(expr: str, aij_data: dict[str, Any], nlevels: int | None = None) -> tuple[str, str]:
    """Return numerator and denominator level strings from a wavelength ratio expression."""

    num_wave, den_wave = split_wavelength_ratio_expression(expr)
    return (
        levels_from_wavelengths(num_wave, aij_data, nlevels=nlevels),
        levels_from_wavelengths(den_wave, aij_data, nlevels=nlevels),
    )


def wavelength_ratio_match_report(expr: str, aij_data: dict[str, Any], nlevels: int | None = None) -> dict[str, Any]:
    """Return detailed wavelength matches for a wavelength ratio expression."""

    num_wave, den_wave = split_wavelength_ratio_expression(expr)
    numerator = match_wavelengths_in_aij(num_wave, aij_data, nlevels=nlevels)
    denominator = match_wavelengths_in_aij(den_wave, aij_data, nlevels=nlevels)
    return {
        "expression": expr,
        "numerator_wave": num_wave,
        "denominator_wave": den_wave,
        "numerator_levels": ",".join(f"{m['level1']},{m['level2']}" for m in numerator) + ("/" if numerator else ""),
        "denominator_levels": ",".join(f"{m['level1']},{m['level2']}" for m in denominator) + ("/" if denominator else ""),
        "numerator_matches": numerator,
        "denominator_matches": denominator,
    }


def _calc_emissivity_from_data(
    temperature: float,
    density: float,
    atomic_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None = None,
    level_num: int | None = None,
    pop_solver: str | None = None,
) -> float:
    """Return line emissivity coefficient per ion per electron.

    The result is approximately ``j_line`` in erg cm^3 s^-1, so volume
    emissivity is ``ne * n_ion * j_line``.
    """

    if nlevels is None:
        nlevels = level_num
    pairs = levels_to_pairs(atomic_levels)
    pop = calc_populations(temperature, density, elj_data, omij_data, aij_data, nlevels=nlevels, pop_solver=pop_solver)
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




def _emissivity_from_pop(
    pop: np.ndarray,
    density: float,
    atomic_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    aij_data: dict[str, Any],
) -> float:
    """Return a line emissivity coefficient from an already solved population vector."""

    pairs = levels_to_pairs(atomic_levels)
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
    pop_solver: str | None = None,
) -> float:
    """Return emissivity ratio between two transition groups.

    The statistical-equilibrium system is solved once and the same population
    vector is reused for numerator and denominator.  This is much faster than
    evaluating two independent emissivities during temperature/density root
    searches.
    """

    if nlevels is None:
        nlevels = level_num
    pop = calc_populations(
        temperature,
        density,
        elj_data,
        omij_data,
        aij_data,
        nlevels=nlevels,
        pop_solver=pop_solver,
    )
    num = _emissivity_from_pop(pop, float(density), upper_levels, elj_data, aij_data)
    den = _emissivity_from_pop(pop, float(density), lower_levels, elj_data, aij_data)
    return num / den if den > 0 else np.nan



def match_wavelength(
    ion: str,
    wave: str | float,
    *,
    level_num: int | None = None,
    nlevels: int | None = None,
    root: str | None = None,
    max_delta: float | None = None,
) -> dict[str, Any]:
    """Return the nearest CHIANTI CEL transition matching one wavelength.

    This is a reporting helper for wavelength-based CEL calculations.
    """

    matches = match_wavelengths(ion, wave, level_num=level_num, nlevels=nlevels, root=root, max_delta=max_delta)
    if not matches:
        raise ValueError(f"No wavelength match found for {ion!r} at {wave!r} A.")
    return matches[0]


def match_wavelengths(
    ion: str,
    wave,
    *,
    level_num: int | None = None,
    nlevels: int | None = None,
    root: str | None = None,
    max_delta: float | None = None,
) -> list[dict[str, Any]]:
    """Return nearest CHIANTI CEL transition matches for wavelength(s).

    ``wave`` may be a number, a sequence, or a simple sum expression such as
    ``"5007+4959"``.  Wavelengths are interpreted as Angstrom.
    """

    if nlevels is None:
        nlevels = level_num
    from . import io
    aij_data = io.read_aij(ion, root=root, level_num=nlevels)
    return match_wavelengths_in_aij(wave, aij_data, nlevels=nlevels, max_delta=max_delta)


def match_wave_ratio(
    ion: str,
    expression: str,
    *,
    level_num: int | None = None,
    nlevels: int | None = None,
    root: str | None = None,
) -> dict[str, Any]:
    """Return detailed transition matches for a wavelength-ratio expression."""

    if nlevels is None:
        nlevels = level_num
    from . import io
    aij_data = io.read_aij(ion, root=root, level_num=nlevels)
    return wavelength_ratio_match_report(expression, aij_data, nlevels=nlevels)




def print_transition(
    ion: str,
    wave,
    *,
    level_num: int | None = None,
    nlevels: int | None = None,
    root: str | None = None,
    max_delta: float | None = None,
) -> list[dict[str, Any]]:
    """Print nearest CHIANTI transition match(es) for wavelength(s).

    This is a human-readable wrapper around :func:`match_wavelengths`.  The
    input wavelength(s) are interpreted as Angstrom and may be supplied as a
    number, a sequence, or a simple expression such as ``"5007+4959"``.
    The list of match dictionaries is returned so the function can also be
    used in scripts.
    """

    matches = match_wavelengths(
        ion,
        wave,
        level_num=level_num,
        nlevels=nlevels,
        root=root,
        max_delta=max_delta,
    )
    print(f"{ion}: wavelength transition match")
    for m in matches:
        print(
            "  input {target:g} A -> matched {matched:.4f} A; "
            "transition {upper}->{lower}; delta={delta:+.4g} A".format(
                target=float(m.get("target_wavelength", np.nan)),
                matched=float(m.get("matched_wavelength", np.nan)),
                upper=int(m.get("level2")),
                lower=int(m.get("level1")),
                delta=float(m.get("delta_wavelength", np.nan)),
            )
        )
        if "a_value" in m:
            print(f"    A-value = {float(m['a_value']):.6e} s^-1")
    return matches


def _load_ion_data_for_emissivity(ion: str, *, level_num: int | None = None, nlevels: int | None = None, root: str | None = None):
    """Load level, collision, and radiative data for grid calculations."""

    if nlevels is None:
        nlevels = level_num
    from . import io
    elj_data = io.read_elj(ion, root=root, level_num=nlevels)
    aij_data = io.read_aij(ion, root=root, level_num=nlevels)
    omij_data = io.read_omij(ion, root=root, level_num=nlevels)
    return elj_data, omij_data, aij_data


def calc_emissivity_grid(
    ion: str,
    *,
    temperature,
    density,
    atomic_levels: str | Sequence[int] | None = None,
    wave: str | float | Sequence[float] | None = None,
    level_num: int | None = None,
    nlevels: int | None = None,
    root: str | None = None,
    pop_solver: str | None = None,
    return_info: bool = False,
) -> np.ndarray | dict[str, Any]:
    """Return a temperature-density grid of CEL emissivity coefficients.

    Parameters are the same as :func:`calc_emissivity`, but ``temperature`` and
    ``density`` may be scalars or arrays.  The returned array has shape
    ``(len(temperature), len(density))`` after applying ``np.atleast_1d``.
    """

    if nlevels is None:
        nlevels = level_num
    temps = np.atleast_1d(np.asarray(temperature, dtype=float))
    dens = np.atleast_1d(np.asarray(density, dtype=float))
    elj_data, omij_data, aij_data = _load_ion_data_for_emissivity(ion, nlevels=nlevels, root=root)
    match_info = []
    if atomic_levels is None and wave is not None:
        match_info = match_wavelengths_in_aij(wave, aij_data, nlevels=nlevels)
        atomic_levels = ",".join(f"{m['level1']},{m['level2']}" for m in match_info) + ("/" if match_info else "")
    if atomic_levels is None:
        raise ValueError("atomic_levels or wave is required for calc_emissivity_grid.")
    grid = np.empty((temps.size, dens.size), dtype=float)
    for i, T in enumerate(temps):
        for j, ne in enumerate(dens):
            grid[i, j] = _calc_emissivity_from_data(float(T), float(ne), atomic_levels, elj_data, omij_data, aij_data, nlevels=nlevels, pop_solver=pop_solver)
    if return_info:
        return {
            "value": grid,
            "temperature": temps,
            "density": dens,
            "atomic_levels": atomic_levels,
            "matches": match_info,
        }
    return grid


def calc_ratio_grid(
    ion: str,
    *,
    temperature,
    density,
    wave_ratio: str | None = None,
    upper_levels: str | Sequence[int] | None = None,
    lower_levels: str | Sequence[int] | None = None,
    upper_wave: str | float | Sequence[float] | None = None,
    lower_wave: str | float | Sequence[float] | None = None,
    level_num: int | None = None,
    nlevels: int | None = None,
    root: str | None = None,
    pop_solver: str | None = None,
    return_info: bool = False,
) -> np.ndarray | dict[str, Any]:
    """Return a temperature-density grid for a CEL line-ratio diagnostic.

    The ratio can be supplied with explicit level strings, separate wavelength
    groups, or a compact expression such as ``"4363/(5007+4959)"``.
    """

    if nlevels is None:
        nlevels = level_num
    temps = np.atleast_1d(np.asarray(temperature, dtype=float))
    dens = np.atleast_1d(np.asarray(density, dtype=float))
    elj_data, omij_data, aij_data = _load_ion_data_for_emissivity(ion, nlevels=nlevels, root=root)
    match_info = None
    if wave_ratio is not None:
        upper_levels, lower_levels = level_strings_from_wave_ratio(wave_ratio, aij_data, nlevels=nlevels)
        match_info = wavelength_ratio_match_report(wave_ratio, aij_data, nlevels=nlevels)
    else:
        if upper_levels is None and upper_wave is not None:
            upper_levels = levels_from_wavelengths(upper_wave, aij_data, nlevels=nlevels)
        if lower_levels is None and lower_wave is not None:
            lower_levels = levels_from_wavelengths(lower_wave, aij_data, nlevels=nlevels)
        if upper_wave is not None or lower_wave is not None:
            match_info = {
                "numerator_matches": match_wavelengths_in_aij(upper_wave, aij_data, nlevels=nlevels) if upper_wave is not None else [],
                "denominator_matches": match_wavelengths_in_aij(lower_wave, aij_data, nlevels=nlevels) if lower_wave is not None else [],
            }
    if upper_levels is None or lower_levels is None:
        raise ValueError("wave_ratio, upper/lower levels, or upper/lower wavelengths are required for calc_ratio_grid.")
    grid = np.empty((temps.size, dens.size), dtype=float)
    # Solve the statistical-equilibrium system once per (T, ne) point and reuse
    # the same population vector for numerator and denominator.  This avoids the
    # two full solves per grid point used by the scalar line_ratio() path and
    # makes diagnostic plots noticeably faster.
    for i, T in enumerate(temps):
        for j, ne in enumerate(dens):
            pop = calc_populations(float(T), float(ne), elj_data, omij_data, aij_data, nlevels=nlevels, pop_solver=pop_solver)
            num = _emissivity_from_pop(pop, float(ne), upper_levels, elj_data, aij_data)
            den = _emissivity_from_pop(pop, float(ne), lower_levels, elj_data, aij_data)
            grid[i, j] = num / den if den > 0 else np.nan
    if return_info:
        return {
            "value": grid,
            "temperature": temps,
            "density": dens,
            "upper_levels": upper_levels,
            "lower_levels": lower_levels,
            "matches": match_info,
        }
    return grid

def calc_emissivity(
    ion_or_temperature=None,
    temperature: float | None = None,
    density: float | None = None,
    atomic_levels: str | Sequence[int] | None = None,
    wave: str | float | Sequence[float] | None = None,
    elj_data: dict[str, Any] | None = None,
    omij_data: dict[str, Any] | None = None,
    aij_data: dict[str, Any] | None = None,
    nlevels: int | None = None,
    level_num: int | None = None,
    root: str | None = None,
    pop_solver: str | None = None,
    return_info: bool = False,
) -> float | dict[str, Any]:
    """Return line emissivity coefficient per ion per electron.

    Supports explicit-data style and ion-name style:

    ``calc_emissivity('o_iii', temperature=10000, density=5000, atomic_levels='3,4/', level_num=5)``
    or ``calc_emissivity('o_iii', temperature=10000, density=5000, wave=5007, level_num=5)``.

    Set ``return_info=True`` to include wavelength-match details when ``wave`` is
    used.
    """

    if nlevels is None:
        nlevels = level_num

    match_info = None

    if isinstance(ion_or_temperature, str):
        if temperature is None or density is None or (atomic_levels is None and wave is None):
            raise ValueError("Use calc_emissivity('o_iii', temperature=..., density=..., atomic_levels=... or wave=...).")
        if elj_data is None or omij_data is None or aij_data is None:
            from . import io
            elj_data = io.read_elj(ion_or_temperature, root=root, level_num=nlevels)
            aij_data = io.read_aij(ion_or_temperature, root=root, level_num=nlevels)
            omij_data = io.read_omij(ion_or_temperature, root=root, level_num=nlevels)
        if atomic_levels is None and wave is not None:
            match_info = match_wavelengths_in_aij(wave, aij_data, nlevels=nlevels)
            atomic_levels = ",".join(f"{m['level1']},{m['level2']}" for m in match_info) + ("/" if match_info else "")
        value = _calc_emissivity_from_data(float(temperature), float(density), atomic_levels, elj_data, omij_data, aij_data, nlevels=nlevels, pop_solver=pop_solver)
        if return_info:
            return {"value": value, "atomic_levels": atomic_levels, "matches": match_info or []}
        return value

    # Old positional style: calc_emissivity(T, ne, levels, elj, omij, aij)
    if ion_or_temperature is not None and not isinstance(ion_or_temperature, str):
        if isinstance(density, (str, list, tuple)) and isinstance(atomic_levels, dict) and isinstance(elj_data, dict) and isinstance(omij_data, dict):
            value = _calc_emissivity_from_data(float(ion_or_temperature), float(temperature), density, atomic_levels, elj_data, omij_data, nlevels=nlevels)
            if return_info:
                return {"value": value, "atomic_levels": density, "matches": []}
            return value
        if temperature is None:
            temperature = ion_or_temperature

    if aij_data is not None and atomic_levels is None and wave is not None:
        match_info = match_wavelengths_in_aij(wave, aij_data, nlevels=nlevels)
        atomic_levels = ",".join(f"{m['level1']},{m['level2']}" for m in match_info) + ("/" if match_info else "")
    if temperature is None or density is None or atomic_levels is None or elj_data is None or omij_data is None or aij_data is None:
        raise ValueError("temperature, density, atomic_levels or wave, elj_data, omij_data, and aij_data are required.")
    value = _calc_emissivity_from_data(float(temperature), float(density), atomic_levels, elj_data, omij_data, aij_data, nlevels=nlevels, pop_solver=pop_solver)
    if return_info:
        return {"value": value, "atomic_levels": atomic_levels, "matches": match_info or []}
    return value
