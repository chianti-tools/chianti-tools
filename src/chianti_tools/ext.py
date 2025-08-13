"""Reddening and extinction utilities.

This module provides a lightweight Reddening Unit inspired by the pyEQUIB
interface.  The functions are intended for nebular-line workflows where users
need f(lambda), absolute-flux dereddening, and H-beta-relative dereddening.

The returned reddening law value is normalized as::

    f(lambda) = A(lambda) / A(Hbeta) - 1

so that f(Hbeta) = 0.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "redlaw",
    "redlaw_ccm",
    "redlaw_gal",
    "redlaw_gal2",
    "redlaw_jbk",
    "redlaw_fm",
    "redlaw_smc",
    "redlaw_lmc",
    "deredden_flux",
    "deredden_relflux",
    "apply_extinction_correction",
    "deredden_intensity",
    "c_hbeta_from_balmer",
    "c_hbeta_from_radio_hbeta",
    "c_hbeta_from_radio",
    "ebv_from_c_hbeta",
    "c_hbeta_from_ebv",
]


def _asarray(wavelength):
    arr = np.asarray(wavelength, dtype=float)
    scalar = arr.shape == ()
    return arr, scalar


def _return(out, scalar: bool):
    out = np.asarray(out, dtype=float)
    return float(out) if scalar else out


def _ccm_a_b(wavelength, rv: float = 3.1):
    """Cardelli, Clayton, & Mathis 1989 / O'Donnell-like optical implementation.

    Parameters
    ----------
    wavelength:
        Wavelength in Angstrom.
    rv:
        R_V = A(V)/E(B-V).

    Returns
    -------
    a, b:
        Coefficients where A(lambda)/A(V) = a + b/R_V.
    """

    wave, scalar = _asarray(wavelength)
    x = 1.0e4 / wave  # inverse micron
    a = np.zeros_like(x, dtype=float)
    b = np.zeros_like(x, dtype=float)

    # Infrared: 0.3 <= x < 1.1
    mask = (x >= 0.3) & (x < 1.1)
    a[mask] = 0.574 * x[mask] ** 1.61
    b[mask] = -0.527 * x[mask] ** 1.61

    # Optical/NIR O'Donnell 1994 coefficients: 1.1 <= x < 3.3
    mask = (x >= 1.1) & (x < 3.3)
    y = x[mask] - 1.82
    a[mask] = (
        1.0
        + 0.17699 * y
        - 0.50447 * y**2
        - 0.02427 * y**3
        + 0.72085 * y**4
        + 0.01979 * y**5
        - 0.77530 * y**6
        + 0.32999 * y**7
    )
    b[mask] = (
        1.41338 * y
        + 2.28305 * y**2
        + 1.07233 * y**3
        - 5.38434 * y**4
        - 0.62251 * y**5
        + 5.30260 * y**6
        - 2.09002 * y**7
    )

    # UV: 3.3 <= x <= 8.0
    mask = (x >= 3.3) & (x <= 8.0)
    xx = x[mask]
    fa = np.zeros_like(xx)
    fb = np.zeros_like(xx)
    far = xx >= 5.9
    y = xx[far] - 5.9
    fa[far] = -0.04473 * y**2 - 0.009779 * y**3
    fb[far] = 0.2130 * y**2 + 0.1207 * y**3
    a[mask] = 1.752 - 0.316 * xx - 0.104 / ((xx - 4.67) ** 2 + 0.341) + fa
    b[mask] = -3.090 + 1.825 * xx + 1.206 / ((xx - 4.62) ** 2 + 0.263) + fb

    # Far UV: 8 < x <= 10
    mask = (x > 8.0) & (x <= 10.0)
    xx = x[mask] - 8.0
    a[mask] = -1.073 - 0.628 * xx + 0.137 * xx**2 - 0.070 * xx**3
    b[mask] = 13.670 + 4.257 * xx - 0.420 * xx**2 + 0.374 * xx**3

    # Clamp outside nominal range to nearest supported wavelength to avoid NaNs.
    low = x < 0.3
    if np.any(low):
        aa, bb = _ccm_a_b(np.full(np.sum(low), 1.0e4 / 0.3), rv=rv)
        a[low], b[low] = aa, bb
    high = x > 10.0
    if np.any(high):
        aa, bb = _ccm_a_b(np.full(np.sum(high), 1.0e4 / 10.0), rv=rv)
        a[high], b[high] = aa, bb

    return _return(a, scalar), _return(b, scalar)


def _a_over_av(wavelength, rv: float = 3.1):
    a, b = _ccm_a_b(wavelength, rv=rv)
    return np.asarray(a) + np.asarray(b) / float(rv)


def redlaw_ccm(wavelength, rv: float | None = None):
    """Return CCM/O'Donnell f(lambda), normalized to f(Hbeta)=0."""

    r_v = 3.1 if rv is None else float(rv)
    wave, scalar = _asarray(wavelength)
    ahb = _a_over_av(4861.0, rv=r_v)
    out = _a_over_av(wave, rv=r_v) / ahb - 1.0
    return _return(out, scalar)


def redlaw_gal(wavelength, rv: float | None = None):
    """Galactic reddening-law alias.

    Uses the CCM/O'Donnell optical/UV law normalized to H-beta.  This is the
    default law for the lightweight implementation.
    """

    return redlaw_ccm(wavelength, rv=rv)


def redlaw_gal2(wavelength):
    """Savage-Mathis-style Galactic placeholder.

    The implementation uses the same H-beta-normalized CCM curve for numerical
    stability while preserving the pyEQUIB-like API name.
    """

    return redlaw_ccm(wavelength, rv=3.1)


def redlaw_jbk(wavelength):
    """Whitford/Seaton/Kaler-style API alias using the default Galactic curve."""

    return redlaw_ccm(wavelength, rv=3.1)


def redlaw_fm(wavelength, rv: float | None = None, fmlaw: str | None = None):
    """Fitzpatrick-Massa-style API alias.

    The optional ``fmlaw`` argument is accepted for API compatibility.  The
    lightweight implementation uses the CCM/O'Donnell normalized curve.
    """

    return redlaw_ccm(wavelength, rv=rv)


def redlaw_smc(wavelength):
    """SMC API alias using a steeper effective R_V."""

    return redlaw_ccm(wavelength, rv=2.74)


def redlaw_lmc(wavelength):
    """LMC API alias using a typical LMC-like R_V."""

    return redlaw_ccm(wavelength, rv=3.41)


def redlaw(wavelength, ext_law: str | None = None, rv: float | None = None, fmlaw: str | None = None):
    """Return reddening law f(lambda).

    Parameters
    ----------
    wavelength:
        Wavelength(s) in Angstrom.
    ext_law:
        One of ``GAL``, ``GAL2``, ``CCM``, ``JBK``, ``FM``, ``SMC``, or ``LMC``.
    rv:
        R_V value for laws that use it.
    fmlaw:
        Accepted for API compatibility with pyEQUIB.
    """

    law = "GAL" if ext_law is None else str(ext_law).upper()
    if law == "GAL":
        return redlaw_gal(wavelength, rv=rv)
    if law == "GAL2":
        return redlaw_gal2(wavelength)
    if law == "CCM":
        return redlaw_ccm(wavelength, rv=rv)
    if law == "JBK":
        return redlaw_jbk(wavelength)
    if law == "FM":
        return redlaw_fm(wavelength, rv=rv, fmlaw=fmlaw)
    if law == "SMC":
        return redlaw_smc(wavelength)
    if law == "LMC":
        return redlaw_lmc(wavelength)
    raise ValueError("Unknown extinction law {!r}; use GAL, GAL2, CCM, JBK, FM, SMC, or LMC.".format(ext_law))


def deredden_flux(wavelength, flux, m_ext, ext_law: str | None = None, rv: float | None = None, fmlaw: str | None = None):
    """Deredden absolute flux using ``flux * 10**(c(Hbeta) * (1 + f(lambda)))``."""

    f_lambda = redlaw(wavelength, ext_law=ext_law, rv=rv, fmlaw=fmlaw)
    return np.asarray(flux, dtype=float) * 10.0 ** (float(m_ext) * (1.0 + np.asarray(f_lambda, dtype=float)))


def deredden_relflux(wavelength, relflux, m_ext, ext_law: str | None = None, rv: float | None = None, fmlaw: str | None = None):
    """Deredden H-beta-relative flux using ``relflux * 10**(c(Hbeta) * f(lambda))``."""

    f_lambda = redlaw(wavelength, ext_law=ext_law, rv=rv, fmlaw=fmlaw)
    return np.asarray(relflux, dtype=float) * 10.0 ** (float(m_ext) * np.asarray(f_lambda, dtype=float))


def apply_extinction_correction(
    wavelength,
    flux,
    c_hbeta,
    *,
    relative: bool = True,
    ext_law: str | None = None,
    rv: float | None = None,
    fmlaw: str | None = None,
):
    """Apply the standard nebular extinction correction.

    For H-beta-relative line intensities this implements the common equation

    ``I(lambda) = F(lambda) * 10**(c(Hbeta) * f(lambda))``

    where ``F(lambda)`` is the observed line flux or intensity on the same
    H-beta-relative scale, ``I(lambda)`` is the dereddened value, and
    ``f(lambda)`` is normalized so that ``f(Hbeta) = 0``.  This is the
    equation used for line lists in, e.g., Danehkar (2021, ApJS, 257, 58).

    Set ``relative=False`` for absolute observed fluxes.  In that case the
    H-beta absolute correction is included and the applied factor is
    ``10**(c(Hbeta) * (1 + f(lambda)))``.
    """

    if relative:
        return deredden_relflux(wavelength, flux, c_hbeta, ext_law=ext_law, rv=rv, fmlaw=fmlaw)
    return deredden_flux(wavelength, flux, c_hbeta, ext_law=ext_law, rv=rv, fmlaw=fmlaw)


def deredden_intensity(
    wavelength,
    flux,
    c_hbeta,
    *,
    relative: bool = True,
    ext_law: str | None = None,
    rv: float | None = None,
    fmlaw: str | None = None,
):
    """Alias for :func:`apply_extinction_correction`.

    The default ``relative=True`` form is the H-beta-relative line
    dereddening correction ``I(lambda) = F(lambda) * 10**(c(Hbeta) * f(lambda))``.
    """

    return apply_extinction_correction(
        wavelength,
        flux,
        c_hbeta,
        relative=relative,
        ext_law=ext_law,
        rv=rv,
        fmlaw=fmlaw,
    )


def c_hbeta_from_balmer(
    observed_ratio,
    intrinsic_ratio,
    wavelength_num,
    wavelength_den=4861.0,
    ext_law: str | None = None,
    rv: float | None = None,
    fmlaw: str | None = None,
):
    """Estimate c(Hbeta) from an observed/intrinsic Balmer ratio.

    The formula assumes both wavelengths are relative-flux measurements:

    ``c = log10((intrinsic_ratio)/(observed_ratio)) / (f(num)-f(den))``.
    """

    f_num = redlaw(wavelength_num, ext_law=ext_law, rv=rv, fmlaw=fmlaw)
    f_den = redlaw(wavelength_den, ext_law=ext_law, rv=rv, fmlaw=fmlaw)
    return np.log10(float(intrinsic_ratio) / float(observed_ratio)) / (float(f_num) - float(f_den))



def c_hbeta_from_radio_hbeta(
    s_5ghz_jy,
    hbeta_flux,
    temperature,
    *,
    he_abund: float = 0.11,
    he2_fraction: float = 0.0,
):
    """Estimate c(Hbeta) from 5 GHz radio continuum and observed H-beta flux.

    This implements the Milne & Aller (1975) radio--H-beta extinction
    relation used in PN abundance work, e.g. Eq. (1) of Danehkar (2021,
    ApJS, 257, 58):

    ``c(Hbeta) = log10( (3.28e-9 * t**(-0.4) * S_5GHz / F(Hbeta)) /
    (ln(9900 * t**1.5) * (1 + (1 - xpp) * y + 3.7 * xpp * y)) )``

    where ``S_5GHz`` is the observed 5 GHz flux density in Jy, ``F(Hbeta)``
    is the observed H-beta flux in erg cm^-2 s^-1, ``t = Te / 1e4``,
    ``y = N(He)/N(H)``, and ``xpp = N(He++)/N(He)``.  Hydrogen is assumed
    to be fully ionized.  Astronomical ``log`` is interpreted as base 10.

    Parameters
    ----------
    s_5ghz_jy:
        Observed 5 GHz radio continuum flux density in Jy.
    hbeta_flux:
        Observed H-beta flux in erg cm^-2 s^-1.
    temperature:
        Electron temperature in K.
    he_abund:
        Helium abundance by number, ``N(He)/N(H)``.
    he2_fraction:
        Doubly ionized helium fraction, ``N(He++)/N(He)``.

    Returns
    -------
    c_hbeta:
        Radio-derived logarithmic extinction at H-beta.
    """

    s = np.asarray(s_5ghz_jy, dtype=float)
    f = np.asarray(hbeta_flux, dtype=float)
    t = np.asarray(temperature, dtype=float) / 1.0e4
    y = float(he_abund)
    xpp = float(he2_fraction)
    numerator = 3.28e-9 * np.power(t, -0.4) * s / f
    helium_term = 1.0 + (1.0 - xpp) * y + 3.7 * xpp * y
    denominator = np.log(9900.0 * np.power(t, 1.5)) * helium_term
    out = np.log10(numerator / denominator)
    scalar = np.shape(out) == ()
    return float(out) if scalar else out


def c_hbeta_from_radio(*args, **kwargs):
    """Alias for :func:`c_hbeta_from_radio_hbeta`."""

    return c_hbeta_from_radio_hbeta(*args, **kwargs)

def ebv_from_c_hbeta(c_hbeta, rv: float = 3.1):
    """Approximate E(B-V) from c(Hbeta) for the selected R_V."""

    ahb_over_ebv = float(_a_over_av(4861.0, rv=rv)) * float(rv)
    return float(c_hbeta) / (0.4 * ahb_over_ebv)


def c_hbeta_from_ebv(ebv, rv: float = 3.1):
    """Approximate c(Hbeta) from E(B-V)."""

    ahb_over_ebv = float(_a_over_av(4861.0, rv=rv)) * float(rv)
    return 0.4 * ahb_over_ebv * float(ebv)
