"""X-ray line and band utilities."""

from __future__ import annotations

from typing import Sequence

import numpy as np

ANGSTROM_KEV = 12.398419843320026


def wavelength_to_energy_keV(wavelength_A: float | np.ndarray) -> float | np.ndarray:
    """Convert wavelength in Angstrom to photon energy in keV."""

    return ANGSTROM_KEV / np.asarray(wavelength_A, dtype=float)


def energy_keV_to_wavelength_A(energy_keV: float | np.ndarray) -> float | np.ndarray:
    """Convert photon energy in keV to wavelength in Angstrom."""

    return ANGSTROM_KEV / np.asarray(energy_keV, dtype=float)


def parse_band(band: str) -> tuple[float, float]:
    """Parse an X-ray band string such as ``"0.5-2.0"``."""

    a, b = band.replace("_", "-").split("-", 1)
    lo, hi = float(a), float(b)
    return (lo, hi) if lo <= hi else (hi, lo)


def in_energy_band(wavelength_A: np.ndarray, band: str | tuple[float, float]) -> np.ndarray:
    """Return mask for wavelengths with photon energy inside a band."""

    lo, hi = parse_band(band) if isinstance(band, str) else (float(band[0]), float(band[1]))
    e = wavelength_to_energy_keV(wavelength_A)
    return (e >= lo) & (e <= hi)


def band_sum(wavelength_A: Sequence[float], emissivity: Sequence[float], band: str | tuple[float, float]) -> float:
    """Sum emissivities of lines inside an X-ray band."""

    w = np.asarray(wavelength_A, dtype=float)
    eps = np.asarray(emissivity, dtype=float)
    return float(np.nansum(eps[in_energy_band(w, band)]))
