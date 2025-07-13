"""X-ray line, window, and band utilities.

The functions in this module are intentionally independent of AtomDB/PyAtomDB.
They provide small CHIANTI-side helpers for wavelength/energy conversions,
line-window definitions, band parsing, spectrum integration, and converting
`chianti_tools.calc_emissivity` coefficients into local volume emissivities.
Optional examples may use these helpers to compare CHIANTI line-only products
against external spectral packages such as AtomDB/APEC.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import numpy as np

ANGSTROM_KEV = 12.398419843320026
KEV_TO_ERG = 1.602176634e-9

XRAY_BANDS: dict[str, tuple[float, float]] = {
    "XRAY_0p5_2p0": (0.5, 2.0),
    "XRAY_0p3_2p0": (0.3, 2.0),
    "XRAY_0p3_0p6": (0.3, 0.6),
    "XRAY_0p6_1p0": (0.6, 1.0),
    "XRAY_1p0_2p0": (1.0, 2.0),
    "XRAY_2p0_10p0": (2.0, 10.0),
    "XRAY_2p0_4p0": (2.0, 4.0),
    "XRAY_4p0_10p0": (4.0, 10.0),
    "XRAY_6p0_7p2": (6.0, 7.2),
}

XRAY_BAND_PRESETS: dict[str, list[str]] = {
    "none": [],
    "erosita": ["XRAY_0p3_0p6", "XRAY_0p6_1p0", "XRAY_1p0_2p0", "XRAY_0p5_2p0"],
    "soft": ["XRAY_0p5_2p0"],
    "hard": ["XRAY_2p0_10p0"],
    "core": ["XRAY_0p5_2p0", "XRAY_2p0_10p0"],
}


@dataclass(frozen=True)
class XrayLineWindow:
    """A wavelength-centered X-ray line or complex integration window."""

    name: str
    wavelength_A: float
    half_width_A: float = 0.05

    @property
    def energy_range_keV(self) -> tuple[float, float]:
        return wavelength_window_to_energy_range(self.wavelength_A, self.half_width_A)


def wavelength_to_energy_keV(wavelength_A: float | np.ndarray) -> float | np.ndarray:
    """Convert wavelength in Angstrom to photon energy in keV."""

    out = ANGSTROM_KEV / np.asarray(wavelength_A, dtype=float)
    return float(out) if np.ndim(out) == 0 else out


# Backward-compatible aliases used by the superwind post-processing script.
wavelength_to_keV = wavelength_to_energy_keV


def energy_keV_to_wavelength_A(energy_keV: float | np.ndarray) -> float | np.ndarray:
    """Convert photon energy in keV to wavelength in Angstrom."""

    out = ANGSTROM_KEV / np.asarray(energy_keV, dtype=float)
    return float(out) if np.ndim(out) == 0 else out


keV_to_wavelength = energy_keV_to_wavelength_A


def xray_band_label(emin: float, emax: float) -> str:
    """Return the canonical internal X-ray band key, e.g. ``XRAY_0p5_2p0``."""

    def fmt(x: float) -> str:
        return f"{float(x):.1f}".replace(".", "p")

    lo, hi = sorted((float(emin), float(emax)))
    return f"XRAY_{fmt(lo)}_{fmt(hi)}"


def parse_band(band: str | tuple[float, float]) -> tuple[float, float]:
    """Parse an X-ray band string such as ``"0.5-2.0"`` or ``XRAY_0p5_2p0``."""

    if not isinstance(band, str):
        lo, hi = float(band[0]), float(band[1])
        return (lo, hi) if lo <= hi else (hi, lo)
    item = band.strip()
    if item in XRAY_BANDS:
        return XRAY_BANDS[item]
    if item.startswith("XRAY_"):
        body = item[5:]
        parts = body.split("_")
        if len(parts) >= 2:
            a = parts[0].replace("p", ".")
            b = parts[1].replace("p", ".")
            lo, hi = float(a), float(b)
            return (lo, hi) if lo <= hi else (hi, lo)
    a, b = item.replace("_", "-").split("-", 1)
    lo, hi = float(a), float(b)
    return (lo, hi) if lo <= hi else (hi, lo)


def parse_xray_band_list(s: str | Sequence[str] | None) -> list[str]:
    """Parse comma-separated band names/ranges into canonical ``XRAY_*`` keys."""

    if s is None:
        return []
    items: Sequence[str]
    if isinstance(s, str):
        items = [x.strip() for x in s.split(",") if x.strip()]
    else:
        items = [str(x).strip() for x in s if str(x).strip()]
    out: list[str] = []
    for raw in items:
        if raw in XRAY_BANDS:
            key = raw
        else:
            lo, hi = parse_band(raw)
            if not (0.0 < lo < hi):
                raise ValueError(f"Invalid X-ray band {raw!r}: require 0 < Emin < Emax")
            key = xray_band_label(lo, hi)
            XRAY_BANDS.setdefault(key, (lo, hi))
        if key not in out:
            out.append(key)
    return out


def xray_band_preset_list(name: str) -> list[str]:
    """Return band keys for a named preset: none, erosita, soft, hard, or core."""

    key = (name or "none").lower()
    if key not in XRAY_BAND_PRESETS:
        raise ValueError(f"Unknown X-ray band preset {name!r}. Available: {', '.join(sorted(XRAY_BAND_PRESETS))}")
    return list(XRAY_BAND_PRESETS[key])


def merge_xray_band_strings(preset_bands: str | Sequence[str] | None, user_bands: str | Sequence[str] | None) -> list[str]:
    """Merge preset and user band specifications while preserving order."""

    out: list[str] = []
    for src in (preset_bands, user_bands):
        for key in parse_xray_band_list(src):
            if key not in out:
                out.append(key)
    return out


def in_energy_band(wavelength_A: np.ndarray, band: str | tuple[float, float]) -> np.ndarray:
    """Return mask for wavelengths with photon energy inside a band."""

    lo, hi = parse_band(band)
    e = wavelength_to_energy_keV(wavelength_A)
    return (e >= lo) & (e <= hi)


def energy_mask(energy_keV: Sequence[float], band: str | tuple[float, float]) -> np.ndarray:
    """Return a Boolean mask for energy-bin centers inside a band."""

    lo, hi = parse_band(band)
    e = np.asarray(energy_keV, dtype=float)
    return (e >= lo) & (e <= hi)


def wavelength_window_to_energy_range(wavelength_A: float, half_width_A: float = 0.05) -> tuple[float, float]:
    """Convert a wavelength window to an increasing energy interval in keV."""

    lam = float(wavelength_A)
    dw = abs(float(half_width_A))
    lam1 = max(1.0e-12, lam - dw)
    lam2 = lam + dw
    e1 = wavelength_to_energy_keV(lam2)
    e2 = wavelength_to_energy_keV(lam1)
    return (float(min(e1, e2)), float(max(e1, e2)))


def line_window_mask(energy_keV: Sequence[float], wavelength_A: float, half_width_A: float = 0.05) -> np.ndarray:
    """Return a mask selecting an X-ray line window on an energy grid."""

    e1, e2 = wavelength_window_to_energy_range(wavelength_A, half_width_A)
    e = np.asarray(energy_keV, dtype=float)
    return (e >= e1) & (e <= e2)


def band_sum(wavelength_A: Sequence[float], emissivity: Sequence[float], band: str | tuple[float, float]) -> float:
    """Sum line emissivities whose wavelengths fall inside an X-ray energy band."""

    w = np.asarray(wavelength_A, dtype=float)
    eps = np.asarray(emissivity, dtype=float)
    return float(np.nansum(eps[in_energy_band(w, band)]))


def integrate_energy_spectrum(
    energy_keV: Sequence[float],
    spectral_values: Sequence[float],
    band: str | tuple[float, float] | None = None,
    *,
    mask: Sequence[bool] | None = None,
) -> float:
    """Sum a binned spectrum over a band or supplied mask.

    ``spectral_values`` should already be integrated per bin, as in PyAtomDB's
    raw spectrum arrays.  For differential spectra, multiply by the bin widths
    before calling this function.
    """

    values = np.asarray(spectral_values, dtype=float)
    if mask is None:
        if band is None:
            m = np.ones_like(values, dtype=bool)
        else:
            m = energy_mask(energy_keV, band)
    else:
        m = np.asarray(mask, dtype=bool)
    return float(np.nansum(values[m]))


def photon_spectrum_to_energy_spectrum(
    photon_spectrum: Sequence[float],
    energy_keV: Sequence[float],
    *,
    kev_to_erg: float = KEV_TO_ERG,
) -> np.ndarray:
    """Convert photon spectrum bins to energy spectrum bins.

    This matches the AtomDB/APEC convention used in the benchmark example:
    raw photon bins [ph cm^3 s^-1 bin^-1] are multiplied by bin-center energy
    and by ``1 keV`` in erg, giving [erg cm^3 s^-1 bin^-1].
    """

    return np.asarray(photon_spectrum, dtype=float) * np.asarray(energy_keV, dtype=float) * float(kev_to_erg)




def atomdb_linelist_mask(
    linelist: Any,
    *,
    element: int | None = None,
    ion: int | None = None,
    lower_level: int | None = None,
    upper_level: int | None = None,
    wavelength_min_A: float | None = None,
    wavelength_max_A: float | None = None,
) -> np.ndarray:
    """Return a mask for a PyAtomDB structured line list.

    The helper only inspects common field names returned by
    ``CIESession.return_linelist`` (``Lambda``, ``Epsilon``, ``Element``,
    ``Ion``, ``UpperLev``, and ``LowerLev``).  It does not import PyAtomDB and
    is safe to use in optional examples.
    """

    arr = np.asarray(linelist)
    if arr.dtype.names is None:
        raise ValueError("linelist must be a structured array with AtomDB line fields")
    names = set(arr.dtype.names)
    m = np.ones(arr.shape, dtype=bool)
    if wavelength_min_A is not None or wavelength_max_A is not None:
        if "Lambda" not in names:
            raise ValueError("linelist is missing required field 'Lambda'")
        lam = np.asarray(arr["Lambda"], dtype=float)
        if wavelength_min_A is not None:
            m &= lam >= float(wavelength_min_A)
        if wavelength_max_A is not None:
            m &= lam <= float(wavelength_max_A)
    if element is not None:
        if "Element" not in names:
            raise ValueError("linelist is missing required field 'Element'")
        m &= np.asarray(arr["Element"], dtype=int) == int(element)
    if ion is not None:
        if "Ion" not in names:
            raise ValueError("linelist is missing required field 'Ion'")
        m &= np.asarray(arr["Ion"], dtype=int) == int(ion)
    if lower_level is not None:
        if "LowerLev" not in names:
            raise ValueError("linelist is missing required field 'LowerLev'")
        m &= np.asarray(arr["LowerLev"], dtype=int) == int(lower_level)
    if upper_level is not None:
        if "UpperLev" not in names:
            raise ValueError("linelist is missing required field 'UpperLev'")
        m &= np.asarray(arr["UpperLev"], dtype=int) == int(upper_level)
    return m


def atomdb_linelist_energy_coeff(
    linelist: Any,
    *,
    mask: Sequence[bool] | None = None,
    kev_to_erg: float = KEV_TO_ERG,
) -> float:
    """Convert selected AtomDB line-list photon emissivities to an energy coefficient.

    PyAtomDB ``return_linelist`` stores line photon emissivities in the
    ``Epsilon`` field [ph cm^3 s^-1].  This helper returns
    ``sum(Epsilon * E_keV * keV_to_erg)`` in erg cm^3 s^-1 for the selected
    rows.
    """

    arr = np.asarray(linelist)
    if arr.dtype.names is None or "Lambda" not in arr.dtype.names or "Epsilon" not in arr.dtype.names:
        raise ValueError("linelist must contain 'Lambda' and 'Epsilon' fields")
    if mask is None:
        m = np.ones(arr.shape, dtype=bool)
    else:
        m = np.asarray(mask, dtype=bool)
    lam = np.asarray(arr["Lambda"], dtype=float)[m]
    eps_ph = np.asarray(arr["Epsilon"], dtype=float)[m]
    good = np.isfinite(lam) & (lam > 0.0) & np.isfinite(eps_ph)
    if not np.any(good):
        return 0.0
    return float(np.nansum(eps_ph[good] * wavelength_to_energy_keV(lam[good]) * float(kev_to_erg)))


def summarize_atomdb_linelist(
    linelist: Any,
    *,
    mask: Sequence[bool] | None = None,
) -> list[tuple[float, float, int, int, int, int]]:
    """Return compact AtomDB line-list rows for printing.

    Each tuple is ``(wavelength_A, epsilon_photon, element, ion, upper, lower)``.
    """

    arr = np.asarray(linelist)
    required = {"Lambda", "Epsilon", "Element", "Ion", "UpperLev", "LowerLev"}
    if arr.dtype.names is None or not required.issubset(set(arr.dtype.names)):
        raise ValueError("linelist is missing one or more required AtomDB fields")
    if mask is None:
        rows = arr
    else:
        rows = arr[np.asarray(mask, dtype=bool)]
    out: list[tuple[float, float, int, int, int, int]] = []
    for row in rows:
        out.append((
            float(row["Lambda"]),
            float(row["Epsilon"]),
            int(row["Element"]),
            int(row["Ion"]),
            int(row["UpperLev"]),
            int(row["LowerLev"]),
        ))
    out.sort(key=lambda r: (r[0], r[4], r[5]))
    return out

def spectrum_band_coefficients(
    energy_keV: Sequence[float],
    photon_spectrum: Sequence[float],
    bands: Sequence[str | tuple[float, float]],
) -> dict[str, float]:
    """Integrate a raw photon spectrum into energy coefficients for bands."""

    spec_e = photon_spectrum_to_energy_spectrum(photon_spectrum, energy_keV)
    out: dict[str, float] = {}
    for band in bands:
        lo, hi = parse_band(band)
        key = xray_band_label(lo, hi)
        out[key] = integrate_energy_spectrum(energy_keV, spec_e, (lo, hi))
    return out


def line_volume_emissivity(
    emissivity_coeff: float | np.ndarray,
    electron_density: float | np.ndarray,
    hydrogen_density: float | np.ndarray,
    abundance: float,
    ion_fraction: float | np.ndarray = 1.0,
) -> float | np.ndarray:
    """Convert CHIANTI line coefficient to local emissivity.

    ``chianti_tools.calc_emissivity`` returns approximately ``j_ul`` in
    erg cm^3 s^-1 per ion per electron.  The local optically thin emissivity is
    ``ne * nH * abundance * ion_fraction * j_ul``.
    """

    out = (np.asarray(electron_density, dtype=float) * np.asarray(hydrogen_density, dtype=float)
           * float(abundance) * np.asarray(ion_fraction, dtype=float) * np.asarray(emissivity_coeff, dtype=float))
    return float(out) if np.ndim(out) == 0 else out


def atomdb_volume_emissivity(
    energy_coeff: float | np.ndarray,
    electron_density: float | np.ndarray,
    hydrogen_density: float | np.ndarray,
) -> float | np.ndarray:
    """Convert AtomDB/APEC energy coefficient to local volume emissivity.

    PyAtomDB raw spectra are normally in photon cm^3 s^-1 bin^-1.  After
    multiplication by photon energy, the coefficient is erg cm^3 s^-1 bin^-1;
    local volume emissivity is ``ne * nH * coeff``.
    """

    out = np.asarray(electron_density, dtype=float) * np.asarray(hydrogen_density, dtype=float) * np.asarray(energy_coeff, dtype=float)
    return float(out) if np.ndim(out) == 0 else out


def _collision_pair_set(omij_data: Mapping[str, Sequence[float]] | None) -> set[tuple[int, int]]:
    """Return normalized lower/upper collision pairs from ``read_omij`` data."""

    if omij_data is None:
        return set()
    try:
        l1 = np.asarray(omij_data.get("level1", []), dtype=int)
        l2 = np.asarray(omij_data.get("level2", []), dtype=int)
    except Exception:
        return set()
    out: set[tuple[int, int]] = set()
    for a, b in zip(l1, l2):
        lo, up = sorted((int(a), int(b)))
        if lo > 0 and up > 0 and lo != up:
            out.add((lo, up))
    return out


def match_transition_by_wavelength(
    aij_data: Mapping[str, Sequence[float]],
    wavelength_A: float,
    tolerance_A: float = 0.05,
    *,
    omij_data: Mapping[str, Sequence[float]] | None = None,
    prefer_collisional: bool = True,
    max_matches: int | None = None,
) -> list[tuple[int, int, float]]:
    """Return CHIANTI transition level pairs matching a wavelength window.

    Returned tuples are ``(lower_level, upper_level, wavelength_A)`` using the
    1-based CHIANTI level numbers stored in ``.wgfa``/``read_aij`` outputs.

    If ``omij_data`` is supplied, transitions with matching electron-impact
    collision data are sorted first.  This is important for H-like/He-like
    X-ray complexes where several radiative fine-structure components may fall
    inside one wavelength window but not all components have a direct excitation
    record in the CHIANTI collision file.
    """

    level1 = np.asarray(aij_data.get("level1", []), dtype=int)
    level2 = np.asarray(aij_data.get("level2", []), dtype=int)
    wave = np.asarray(aij_data.get("wavelength", []), dtype=float)
    aval = np.asarray(aij_data.get("a_value", np.zeros_like(wave)), dtype=float)
    if level1.size == 0 or level2.size == 0 or wave.size == 0:
        return []
    m = np.isfinite(wave) & (np.abs(wave - float(wavelength_A)) <= float(tolerance_A))
    idx = np.where(m)[0]
    coll_pairs = _collision_pair_set(omij_data)
    rows: list[tuple[float, int, int, float, float, bool, bool]] = []
    for i in idx:
        lo = int(level1[i])
        up = int(level2[i])
        pair = tuple(sorted((lo, up)))
        direct = pair in coll_pairs
        upper_has = any((p[1] == up or p[0] == up) for p in coll_pairs)
        rows.append((abs(float(wave[i]) - float(wavelength_A)), lo, up, float(wave[i]), float(aval[i]), direct, upper_has))
    if prefer_collisional and coll_pairs:
        rows.sort(key=lambda x: (0 if x[5] else 1, 0 if x[6] else 1, x[0], -x[4]))
    else:
        rows.sort(key=lambda x: (x[0], -x[4]))
    if max_matches is not None:
        rows = rows[: int(max_matches)]
    return [(lo, up, wav) for _, lo, up, wav, _aval, _direct, _upper_has in rows]


def direct_excitation_line_coeff(
    temperature: float,
    lower: int,
    upper: int,
    wavelength_A: float,
    elj_data: Mapping[str, Any],
    omij_data: Mapping[str, Any],
    *,
    lower_population: float = 1.0,
) -> float:
    """Return the coronal-limit direct-excitation line coefficient.

    The returned value is ``p_lower * q_lu(T) * h nu`` in erg cm^3 s^-1 per ion
    per electron.  It is useful for very high-A X-ray resonance transitions for
    which an n-level population matrix may numerically underflow the tiny upper
    population even though the physical coronal-limit emissivity is finite.
    """

    from .solver import COLL_COEFF, HC_ERG_A, _omega_for_transition

    T = max(float(temperature), 1.0e-300)
    lo = int(lower)
    up = int(upper)
    wav = float(wavelength_A)
    if lo < 1 or up < 1 or wav <= 0:
        return 0.0
    ups = _omega_for_transition(dict(omij_data), lo, up, T)
    if not np.isfinite(ups) or ups <= 0.0:
        return 0.0
    g = np.asarray(elj_data.get("g", []), dtype=float)
    e = np.asarray(elj_data.get("ej", []), dtype=float)
    if lo > g.size or up > e.size or lo > e.size:
        return 0.0
    gl = max(float(g[lo - 1]), 1.0e-300)
    de_cm = max(float(e[up - 1] - e[lo - 1]), 0.0)
    de_over_k = 1.438776877 * de_cm
    boltz = np.exp(-de_over_k / T) if de_over_k > 0.0 else 1.0
    q_lu = COLL_COEFF * float(ups) / (gl * np.sqrt(T)) * boltz
    coeff = max(float(lower_population), 0.0) * q_lu * HC_ERG_A / wav
    return float(coeff) if np.isfinite(coeff) and coeff > 0.0 else 0.0


def chianti_coeff_for_pairs_with_coronal_fallback(
    ion: str,
    temperature: float,
    density: float,
    pairs: Sequence[tuple[int, int, float]],
    *,
    level_num: int = 80,
    root: str | None = None,
) -> tuple[float, float, float]:
    """Return CHIANTI coefficients for an explicit transition-pair list.

    ``pairs`` are ``(lower_level, upper_level, wavelength_A)`` using CHIANTI
    1-based level numbers.  The returned tuple is
    ``(selected_coefficient, n_level_population_solver_coefficient,
    coronal_direct_excitation_coefficient)`` in erg cm^3 s^-1 per ion per
    electron.  The selected coefficient is the larger of the population-solver
    and coronal direct-excitation values.
    """

    from . import io
    from .emissivity import calc_emissivity
    from .solver import calc_populations

    clean_pairs = [(int(lo), int(up), float(wav)) for lo, up, wav in pairs]
    if not clean_pairs:
        return 0.0, 0.0, 0.0

    elj = io.read_elj(ion, root=root, level_num=level_num)
    aij = io.read_aij(ion, root=root, level_num=level_num)
    omij = io.read_omij(ion, root=root, level_num=level_num)
    levels = levels_string_from_pairs(clean_pairs)
    pop_coeff = calc_emissivity(
        ion,
        temperature=temperature,
        density=density,
        atomic_levels=levels,
        level_num=level_num,
        root=root,
    )
    nlevels = min(int(level_num), max(max(lo, up) for lo, up, _ in clean_pairs))
    pops = calc_populations(temperature, density, elj, omij, aij, nlevels=nlevels)
    direct = 0.0
    for lo, up, wav in clean_pairs:
        p_lower = float(pops[lo - 1]) if 0 <= lo - 1 < len(pops) else 1.0
        direct += direct_excitation_line_coeff(temperature, lo, up, wav, elj, omij, lower_population=p_lower)
    coeff = max(float(pop_coeff), float(direct))
    return float(coeff), float(pop_coeff), float(direct)


def chianti_line_coeff_with_coronal_fallback(
    ion: str,
    temperature: float,
    density: float,
    wavelength_A: float,
    *,
    tolerance_A: float = 0.05,
    level_num: int = 80,
    root: str | None = None,
    sum_matches: bool = True,
) -> tuple[float, list[tuple[int, int, float]], float, float]:
    """Return a CHIANTI line coefficient with an X-ray coronal fallback.

    The function first identifies wavelength-matched CHIANTI transitions, then
    reports both the n-level population-solver coefficient and a coronal-limit
    direct-excitation coefficient for the same transition group.  The selected
    coefficient is the larger value.  This protects H-like resonance lines such
    as O VIII Ly-alpha from becoming exactly zero when the population solver
    loses extremely small upper-level populations in the presence of very large
    A-values.

    Returns ``(selected_coefficient, pairs, n_level_population_solver_coefficient,
    coronal_direct_excitation_coefficient)``.  All coefficients are in
    erg cm^3 s^-1 per ion per electron.
    """

    from . import io

    aij = io.read_aij(ion, root=root, level_num=level_num)
    omij = io.read_omij(ion, root=root, level_num=level_num)
    pairs = match_transition_by_wavelength(
        aij,
        wavelength_A,
        tolerance_A,
        omij_data=omij,
        prefer_collisional=True,
        max_matches=None if sum_matches else 1,
    )
    if not pairs:
        return 0.0, [], 0.0, 0.0
    coeff, pop_coeff, direct = chianti_coeff_for_pairs_with_coronal_fallback(
        ion,
        temperature,
        density,
        pairs,
        level_num=level_num,
        root=root,
    )
    return coeff, pairs, pop_coeff, direct

def levels_string_from_pairs(pairs: Sequence[tuple[int, int, float] | tuple[int, int]]) -> str:
    """Build an ``atomic_levels`` string such as ``"1,3,1,2/"`` from pairs."""

    flat: list[str] = []
    for pair in pairs:
        lower = int(pair[0])
        upper = int(pair[1])
        flat.extend([str(lower), str(upper)])
    return ",".join(flat) + "/" if flat else ""


def sum_lines_by_band(line_emissivities: Mapping[str, float], line_wavelengths_A: Mapping[str, float], bands: Sequence[str]) -> dict[str, float]:
    """Sum named line emissivities into line-only X-ray band totals."""

    out: dict[str, float] = {b: 0.0 for b in bands}
    for name, eps in line_emissivities.items():
        if name not in line_wavelengths_A:
            continue
        e = float(wavelength_to_energy_keV(line_wavelengths_A[name]))
        for b in bands:
            lo, hi = parse_band(b)
            if lo <= e <= hi:
                out[b] += float(eps)
    return out
