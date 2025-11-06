"""Reddening and extinction utilities.

This module provides a lightweight Reddening Unit inspired by the pyEQUIB
interface.  The functions are intended for nebular-line workflows where users
need f(lambda), absolute-flux dereddening, and H-beta-relative dereddening.

The main ``redlaw`` function returns the reddening-law value used by
nebular dereddening workflows.  For the Galactic/CCM-style laws this is the
usual H-beta-relative form, approximately::

    f(lambda) = A(lambda) / A(Hbeta) - 1

The public law names are ``GAL``, ``GAL2``, ``CCM``, ``JBK``, ``FM``,
``SMC``, and ``LMC``.  The Galactic/CCM/JBK/FM names follow the pyEQUIB
interface, while the public ``SMC`` and ``LMC`` names use smooth
CCM/O'Donnell-like SMC/LMC-style curves for practical plotting and nebular
workflows.  Use ``redlaw_x`` when the desired quantity is explicitly
``X(lambda)=A(lambda)/E(B-V)``.
"""

from __future__ import annotations

from dataclasses import dataclass
import re
from typing import Any, Mapping, Sequence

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
    "list_ext_laws",
    "redlaw_x",
    "deredden_flux",
    "deredden_relflux",
    "apply_extinction_correction",
    "deredden_intensity",
    "c_hbeta_from_balmer",
    "ExtinctionResult",
    "h_i_balmer_emissivity",
    "h_i_balmer_intrinsic_ratio",
    "c_hbeta_from_balmer_multi",
    "IterativeExtinctionResult",
    "deredden_line_table",
    "balmer_lines_from_table",
    "iterate_balmer_extinction_conditions",
    "balmer_line_list",
    "filter_balmer_lines",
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


def _resolve_law_name(ext_law: str | None = None, law: str | None = None):
    """Resolve the extinction-law name from ``ext_law``/``law`` aliases."""

    if ext_law is not None and law is not None and str(ext_law).upper() != str(law).upper():
        raise ValueError("ext_law and law were both provided but do not match.")
    chosen = ext_law if ext_law is not None else law
    return "GAL" if chosen is None else str(chosen).upper()


def redlaw_ccm(wavelength, rv: float | None = None):
    """Return pyEQUIB CCM f(lambda), Cardelli, Clayton & Mathis (1989)."""

    r_v = 3.1 if rv is None else float(rv)
    wave, scalar = _asarray(wavelength)
    a, b = _ccm_a_b(wave, rv=r_v)
    extl = np.asarray(a, dtype=float) * r_v + np.asarray(b, dtype=float)
    out = extl / ((1.015452 * r_v) + 0.461000) - 1.0
    return _return(out, scalar)


def redlaw_gal(wavelength, rv: float | None = None):
    """Return pyEQUIB/IRAF GAL f(lambda), Seaton+Howarth Galactic law.

    This follows the pyEQUIB ``GAL`` behavior: Seaton (1979) UV,
    Howarth (1983) optical/NIR, and the Cardelli et al. (1989) IR branch,
    normalized as ``f(lambda) = A(lambda)/A(Hbeta) - 1``.
    """

    return redlaw_iraf_gal(wavelength, rv=rv)


def redlaw_gal2(wavelength):
    """Return pyEQUIB/IRAF GAL2 f(lambda), Savage & Mathis (1979)."""

    return redlaw_iraf_gal2(wavelength)


def redlaw_jbk(wavelength):
    """Return pyEQUIB/IRAF JBK f(lambda), Whitford/Seaton/Kaler."""

    return redlaw_iraf_jbk(wavelength)


def _fm_x(wavelength, rv: float | None = None, fmlaw: str | None = None):
    """Return pyEQUIB Fitzpatrick--Massa X(lambda)=A(lambda)/E(B-V)."""

    r_v = 3.1 if rv is None else float(rv)
    law = "GAL" if fmlaw is None else str(fmlaw).upper()

    x0 = 4.596
    gamma1 = 0.99
    c3 = 3.23
    c4 = 0.41
    c2 = -0.824 + 4.717 / r_v
    c1 = 2.030 - 3.007 * c2
    if law == "LMC2":
        x0 = 4.626
        gamma1 = 1.05
        c4 = 0.42
        c3 = 1.92
        c2 = 1.31
        c1 = -2.16
    elif law == "AVGLMC":
        x0 = 4.596
        gamma1 = 0.91
        c4 = 0.64
        c3 = 2.73
        c2 = 1.11
        c1 = -1.28

    wave, scalar = _asarray(wavelength)
    x = 1.0e4 / wave
    flat_x = np.ravel(x)
    curve = np.zeros_like(flat_x, dtype=float)

    xcutuv = 1.0e4 / 2700.0
    xspluv = 1.0e4 / np.array([2700.0, 2600.0])
    iuv = np.where(flat_x >= xcutuv)[0]
    iopir = np.where(flat_x <= xcutuv)[0]

    if len(iuv) > 0:
        xuv = np.concatenate((xspluv, flat_x[iuv]))
    else:
        xuv = xspluv
    yuv = c1 + c2 * xuv
    yuv += c3 * xuv**2 / ((xuv**2 - x0**2) ** 2 + (xuv * gamma1) ** 2)
    yuv += c4 * (0.5392 * (np.maximum(xuv, 5.9) - 5.9) ** 2 + 0.05644 * (np.maximum(xuv, 5.9) - 5.9) ** 3)
    yuv += r_v
    yspluv = yuv[0:2]
    if len(iuv) > 0:
        curve[iuv] = yuv[2:]

    xsplopir = np.concatenate(([0.0], 1.0e4 / np.array([26500.0, 12200.0, 6000.0, 5470.0, 4670.0, 4110.0])))
    ysplir = np.array([0.0, 0.26469, 0.82925]) * r_v / 3.1
    ysplop = np.array([
        np.polyval([-4.22809e-01, 1.00270, 2.13572e-04][::-1], r_v),
        np.polyval([-5.13540e-02, 1.00216, -7.35778e-05][::-1], r_v),
        np.polyval([7.00127e-01, 1.00184, -3.32598e-05][::-1], r_v),
        np.polyval([1.19456, 1.01707, -5.46959e-03, 7.97809e-04, -4.45636e-05][::-1], r_v),
    ])
    xspline = np.concatenate((xsplopir, xspluv))
    yspline = np.concatenate((ysplir, ysplop, yspluv))

    if len(iopir) > 0:
        try:
            from scipy import interpolate  # type: ignore
            tck = interpolate.splrep(xspline, yspline, s=0)
            curve[iopir] = interpolate.splev(flat_x[iopir], tck)
        except Exception:
            curve[iopir] = np.interp(flat_x[iopir], xspline, yspline)

    out = curve.reshape(np.shape(x))
    return _return(out, scalar)


def redlaw_fm(wavelength, rv: float | None = None, fmlaw: str | None = None):
    """Return pyEQUIB Fitzpatrick--Massa f(lambda).

    ``fmlaw`` may be ``"GAL"`` (default), ``"LMC2"``, or ``"AVGLMC"``.
    The result follows pyEQUIB's normalization, ``X(lambda)/3.63 - 1``.
    """

    wave, scalar = _asarray(wavelength)
    out = np.asarray(_fm_x(wave, rv=rv, fmlaw=fmlaw), dtype=float) / 3.63 - 1.0
    return _return(out, scalar)


def redlaw_smc(wavelength):
    """Return the smooth SMC-style f(lambda) used by chianti-tools.

    This law intentionally uses a CCM/O'Donnell-like curve with an SMC-like
    effective ``R_V = 2.74``.  The tabulated pyEQUIB/IRAF SMC curve is not
    used because it introduces a visually jagged far-UV/UV shape in the
    simple comparison plots.
    """

    return redlaw_ccm(wavelength, rv=2.74)


def redlaw_lmc(wavelength):
    """Return the smooth LMC-style f(lambda) used by chianti-tools.

    This law intentionally uses a CCM/O'Donnell-like curve with a typical
    LMC-like effective ``R_V = 3.41``.  The tabulated pyEQUIB/IRAF LMC curve
    is not used by the public ``LMC`` law.
    """

    return redlaw_ccm(wavelength, rv=3.41)




def _linear_interp_clamped(x, xtab, ytab):
    """Linearly interpolate tabulated extinction curves with endpoint clamping."""

    xx = np.asarray(x, dtype=float)
    xp = np.asarray(xtab, dtype=float)
    fp = np.asarray(ytab, dtype=float)
    order = np.argsort(xp)
    return np.interp(xx, xp[order], fp[order], left=fp[order][0], right=fp[order][-1])


def list_ext_laws(include_aliases: bool = True):
    """Return the supported public reddening-law names.

    The public names are ``GAL``, ``GAL2``, ``CCM``, ``JBK``, ``FM``,
    ``SMC``, and ``LMC``.  ``include_aliases`` is accepted for backward API
    compatibility but no duplicate IRAF-style aliases are returned.
    """

    return ["GAL", "GAL2", "CCM", "JBK", "FM", "SMC", "LMC"]


def redlaw_iraf_gal(wavelength, rv: float | None = None):
    """Return IRAF/STSDAS GAL/GAL1 f(lambda), normalized to f(Hbeta)=0.

    This is the Galactic curve combining Seaton (1979), Howarth (1983), and
    CCM infrared behavior as used by the IRAF/STSDAS reddening routines.
    """

    r_v = 3.1 if rv is None else float(rv)
    wave, scalar = _asarray(wavelength)
    x = 1.0e4 / wave
    val = np.empty_like(x, dtype=float)

    mask = x <= 1.1
    val[mask] = r_v * (0.574 * x[mask] ** 1.61) - 0.527 * x[mask] ** 1.61

    mask = (x > 1.1) & (x < 1.83)
    xx = x[mask]
    val[mask] = (r_v - 3.1) + (1.86 * xx**2 - 0.48 * xx**3 - 0.1 * xx)

    mask = (x >= 1.83) & (x < 2.75)
    xx = x[mask]
    val[mask] = r_v + 2.56 * (xx - 1.83) - 0.993 * (xx - 1.83) ** 2

    mask = (x >= 2.75) & (x < 3.65)
    xx = x[mask]
    val[mask] = (r_v - 3.2) + 1.56 + 1.048 * xx + 1.01 / ((xx - 4.6) ** 2 + 0.280)

    mask = (x >= 3.65) & (x < 7.14)
    xx = x[mask]
    val[mask] = (r_v - 3.2) + 2.29 + 0.848 * xx + 1.01 / ((xx - 4.6) ** 2 + 0.280)

    mask = x >= 7.14
    xx = np.minimum(x[mask], 50.0)
    val[mask] = (r_v - 3.2) + 16.17 - 3.20 * xx + 0.2975 * xx**2

    out = val / 3.63 - 1.0
    return _return(out, scalar)


redlaw_iraf_gal1 = redlaw_iraf_gal


def redlaw_iraf_gal2(wavelength):
    """Return IRAF/STSDAS GAL2 f(lambda), Savage & Mathis (1979)."""

    wave, scalar = _asarray(wavelength)
    x = np.minimum(1.0e4 / wave, 10.0)
    xtable = np.array([
        0.00, 0.29, 0.45, 0.80, 1.11, 1.43, 1.82, 2.27, 2.50, 2.91,
        3.65, 4.00, 4.17, 4.35, 4.57, 4.76, 5.00, 5.26, 5.56, 5.88,
        6.25, 6.71, 7.18, 8.00, 8.50, 9.00, 9.50, 10.00,
    ])
    etable = np.array([
        0.00, 0.16, 0.38, 0.87, 1.50, 2.32, 3.10, 4.10, 4.40, 4.90,
        6.20, 7.29, 8.00, 8.87, 9.67, 9.33, 8.62, 8.00, 7.75, 7.87,
        8.12, 8.15, 8.49, 9.65, 10.55, 11.55, 12.90, 14.40,
    ])
    out = _linear_interp_clamped(x, xtable, etable) / 3.63 - 1.0
    return _return(out, scalar)


def redlaw_iraf_gal3(wavelength, rv: float | None = None):
    """Return IRAF/STSDAS GAL3 f(lambda), Cardelli, Clayton & Mathis (1989).

    This preserves the IRAF normalization and long-wavelength branch.  It is
    intentionally separate from ``redlaw_ccm``, which keeps the historical
    ``chianti-tools`` CCM/O'Donnell-style behavior.
    """

    r_v = 3.1 if rv is None else float(rv)
    wave, scalar = _asarray(wavelength)
    x = 1.0e4 / wave
    a = np.zeros_like(x, dtype=float)
    b = np.zeros_like(x, dtype=float)

    mask = x < 0.29
    a[mask] = 0.2759 * x[mask]
    b[mask] = -0.2531 * x[mask]

    mask = (x >= 0.29) & (x < 1.1)
    y = x[mask] ** 1.61
    a[mask] = 0.574 * y
    b[mask] = -0.527 * y

    mask = (x >= 1.1) & (x < 3.3)
    y = x[mask] - 1.82
    a[mask] = 1 + y * (0.17699 + y * (-0.50447 + y * (-0.02427 + y * (0.72085 + y * (0.01979 + y * (-0.77530 + y * 0.32999))))))
    b[mask] = y * (1.41338 + y * (2.28305 + y * (1.07233 + y * (-5.38434 + y * (-0.62251 + y * (5.30260 - y * 2.09002))))))

    mask = (x >= 3.3) & (x < 5.9)
    xx = x[mask]
    y = (xx - 4.67) ** 2
    a[mask] = 1.752 - 0.316 * xx - 0.104 / (y + 0.341)
    b[mask] = -3.090 + 1.825 * xx + 1.206 / (y + 0.263)

    mask = (x >= 5.9) & (x < 8.0)
    xx = x[mask]
    y = (xx - 4.67) ** 2
    a0 = 1.752 - 0.316 * xx - 0.104 / (y + 0.341)
    b0 = -3.090 + 1.825 * xx + 1.206 / (y + 0.263)
    yy = xx - 5.9
    a[mask] = a0 - 0.04473 * yy**2 - 0.009779 * yy**3
    b[mask] = b0 + 0.2130 * yy**2 + 0.1207 * yy**3

    mask = x >= 8.0
    xx = np.minimum(x[mask], 10.0) - 8.0
    a[mask] = -1.073 - 0.628 * xx + 0.137 * xx**2 - 0.070 * xx**3
    b[mask] = 13.670 + 4.257 * xx - 0.420 * xx**2 + 0.374 * xx**3

    extl = a * r_v + b
    out = extl / ((1.015452 * r_v) + 0.461000) - 1.0
    return _return(out, scalar)


redlaw_iraf_ccm = redlaw_iraf_gal3


def redlaw_iraf_jbk(wavelength):
    """Return IRAF/STSDAS JBK f(lambda), Whitford/Seaton/Kaler."""

    wave, scalar = _asarray(wavelength)
    x = np.minimum(1.0e4 / wave, 10.0)
    refw = np.array([
        1150., 1200., 1250., 1300., 1350., 1400., 1450., 1500., 1550.,
        1600., 1650., 1700., 1750., 1800., 1850., 1900., 1950., 2000.,
        2050., 2100., 2150., 2200., 2250., 2300., 2350., 2400., 2450.,
        2500., 2550., 2600., 2650., 2700., 2750., 2800., 2850., 2900.,
        2950., 3000., 3050., 3100., 3333., 3500., 3600., 3700., 3800.,
        3900., 4000., 4100., 4200., 4300., 4400., 4500., 4600., 4700.,
        4800., 4861.3, 5000., 5100., 5200., 5300., 5400., 5500., 5600.,
        5700., 5800., 5900., 6000., 6100., 6200., 6300., 6400., 6500.,
        6600., 6700., 6800., 6900., 7000., 7200., 7400., 7600., 7800.,
        8000., 8200., 8400., 8600., 8800., 9000., 9500., 10000., 11000.,
        12000., 14000., 16000., 20000., 1.e6,
    ])
    extab = np.array([
        1.96, 1.78, 1.61, 1.49, 1.37, 1.29, 1.24, 1.20, 1.20, 1.20, 1.17,
        1.13, 1.11, 1.10, 1.12, 1.17, 1.25, 1.35, 1.45, 1.53, 1.60, 1.62,
        1.52, 1.40, 1.28, 1.17, 1.06, 0.98, 0.9, 0.84, 0.77, 0.72, 0.68,
        0.64, 0.60, 0.57, 0.53, 0.51, 0.48, 0.46, 0.385, 0.358, 0.33,
        0.306, 0.278, 0.248, 0.220, 0.195, 0.168, 0.143, 0.118, 0.095,
        0.065, 0.040, 0.015, 0.000, -0.030, -0.055, -0.078, -0.10, -0.121,
        -0.142, -0.164, -0.182, -0.201, -0.220, -0.238, -0.254, -0.273,
        -0.291, -0.306, -0.321, -0.337, -0.351, -0.365, -0.377, -0.391,
        -0.416, -0.441, -0.465, -0.490, -0.510, -0.529, -0.548, -0.566,
        -0.582, -0.597, -0.633, -0.663, -0.718, -0.763, -0.840, -0.890,
        -0.960, -1.000,
    ])
    out = _linear_interp_clamped(x, 1.0e4 / refw, extab)
    return _return(out, scalar)


def _iraf_smc_x(wavelength):
    """Return IRAF/STSDAS SMC X(lambda)=A(lambda)/E(B-V)."""

    wave, scalar = _asarray(wavelength)
    x = np.minimum(1.0e4 / wave, 10.0)
    xtab = np.array([
        0.00, 0.29, 0.45, 0.80, 1.11, 1.43, 1.82, 2.35, 2.70, 3.22,
        3.34, 3.46, 3.60, 3.75, 3.92, 4.09, 4.28, 4.50, 4.73, 5.00,
        5.24, 5.38, 5.52, 5.70, 5.88, 6.07, 6.27, 6.48, 6.72, 6.98,
        7.23, 7.52, 7.84,
    ])
    extab = np.array([
        -3.10, -2.94, -2.72, -2.23, -1.60, -0.78, 0.00, 1.00, 1.67, 2.29,
        2.65, 3.00, 3.15, 3.49, 3.91, 4.24, 4.53, 5.30, 5.85, 6.38,
        6.76, 6.90, 7.17, 7.71, 8.01, 8.49, 9.06, 9.28, 9.84, 10.80,
        11.51, 12.52, 13.54,
    ])
    out = _linear_interp_clamped(x, xtab, extab) + 3.1
    return _return(out, scalar)


def redlaw_iraf_smc(wavelength):
    """Return pyEQUIB/IRAF SMC f(lambda), Prevot et al. (1984).

    pyEQUIB normalizes this law with the IRAF/STSDAS constant 3.242.
    """

    wave, scalar = _asarray(wavelength)
    out = np.asarray(_iraf_smc_x(wave), dtype=float) / 3.242 - 1.0
    return _return(out, scalar)


def _iraf_lmc_x(wavelength):
    """Return pyEQUIB/IRAF LMC X(lambda)=A(lambda)/E(B-V)."""

    wave, scalar = _asarray(wavelength)
    x = 1.0e4 / wave
    val = np.empty_like(x, dtype=float)

    # This follows pyEQUIB/redlaw_lmc: Howarth (1983) polynomial branches.
    mask = x <= 1.82
    xx = x[mask]
    val[mask] = ((1.86 - 0.48 * xx) * xx - 0.1) * xx

    mask = (x > 1.82) & (x <= 2.75)
    xx = x[mask]
    delt = xx - 1.82
    val[mask] = 3.1 + (2.04 + 0.094 * delt) * delt

    mask = x > 2.75
    xx = np.minimum(x[mask], 10.0)
    delt = xx - 4.557
    val[mask] = 3.1 - 0.236 + 0.462 * xx + 0.105 * xx**2 + 0.454 / (delt**2 + 0.293)

    return _return(val, scalar)


def redlaw_iraf_lmc(wavelength):
    """Return pyEQUIB/IRAF LMC f(lambda), Howarth (1983).

    pyEQUIB normalizes this law with the IRAF/STSDAS constant 3.57.
    """

    wave, scalar = _asarray(wavelength)
    out = np.asarray(_iraf_lmc_x(wave), dtype=float) / 3.57 - 1.0
    return _return(out, scalar)

def redlaw(wavelength, ext_law: str | None = None, law: str | None = None, rv: float | None = None, fmlaw: str | None = None):
    """Return the selected pyEQUIB-style reddening-law value.

    Parameters
    ----------
    wavelength:
        Wavelength(s) in Angstrom.
    ext_law:
        One of ``GAL``, ``GAL2``, ``CCM``, ``JBK``, ``FM``, ``SMC``, or
        ``LMC``.  The default is ``GAL``, matching pyEQUIB.
    law:
        Alias for ``ext_law``.  If both are provided they must match.
    rv:
        R_V value for laws that use it.
    fmlaw:
        Fitzpatrick--Massa variant for ``FM``: ``GAL`` (default), ``LMC2``, or
        ``AVGLMC``.
    """

    law = _resolve_law_name(ext_law=ext_law, law=law)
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
    raise ValueError(
        "Unknown extinction law {!r}; use one of {}.".format(
            ext_law if ext_law is not None else law, ", ".join(list_ext_laws())
        )
    )

def redlaw_x(wavelength, ext_law: str | None = None, law: str | None = None, rv: float | None = None, fmlaw: str | None = None):
    r"""Return :math:`X(\lambda)=A(\lambda)/E(B-V)`.

    This helper is convenient for plotting extinction curves in the common
    form

    .. math::

        X(\lambda) = A(\lambda)/E(B-V) = R_V \; A(\lambda)/A(V).

    The supported public law names follow pyEQUIB.
    """

    law_name = _resolve_law_name(ext_law=ext_law, law=law)
    r_v = 3.1 if rv is None else float(rv)
    wave, scalar = _asarray(wavelength)

    if law_name == "GAL":
        out = (np.asarray(redlaw_gal(wave, rv=r_v), dtype=float) + 1.0) * 3.63
    elif law_name == "GAL2":
        x = np.minimum(1.0e4 / wave, 10.0)
        xtable = np.array([
            0.00, 0.29, 0.45, 0.80, 1.11, 1.43, 1.82, 2.27, 2.50, 2.91,
            3.65, 4.00, 4.17, 4.35, 4.57, 4.76, 5.00, 5.26, 5.56, 5.88,
            6.25, 6.71, 7.18, 8.00, 8.50, 9.00, 9.50, 10.00,
        ])
        etable = np.array([
            0.00, 0.16, 0.38, 0.87, 1.50, 2.32, 3.10, 4.10, 4.40, 4.90,
            6.20, 7.29, 8.00, 8.87, 9.67, 9.33, 8.62, 8.00, 7.75, 7.87,
            8.12, 8.15, 8.49, 9.65, 10.55, 11.55, 12.90, 14.40,
        ])
        out = _linear_interp_clamped(x, xtable, etable)
    elif law_name == "CCM":
        a, b = _ccm_a_b(wave, rv=r_v)
        out = np.asarray(a, dtype=float) * r_v + np.asarray(b, dtype=float)
    elif law_name == "JBK":
        out = (np.asarray(redlaw_jbk(wave), dtype=float) + 1.0) * 3.675
    elif law_name == "FM":
        out = _fm_x(wave, rv=r_v, fmlaw=fmlaw)
    elif law_name == "SMC":
        a, b = _ccm_a_b(wave, rv=2.74)
        out = np.asarray(a, dtype=float) * 2.74 + np.asarray(b, dtype=float)
    elif law_name == "LMC":
        a, b = _ccm_a_b(wave, rv=3.41)
        out = np.asarray(a, dtype=float) * 3.41 + np.asarray(b, dtype=float)
    else:
        raise ValueError(
            "X(lambda) is not implemented for extinction law {!r}.".format(law_name)
        )

    return _return(out, scalar)

def deredden_flux(wavelength, flux, m_ext, ext_law: str | None = None, law: str | None = None, rv: float | None = None, fmlaw: str | None = None):
    """Deredden absolute flux using ``flux * 10**(c(Hbeta) * (1 + f(lambda)))``."""

    f_lambda = redlaw(wavelength, ext_law=ext_law, law=law, rv=rv, fmlaw=fmlaw)
    return np.asarray(flux, dtype=float) * 10.0 ** (float(m_ext) * (1.0 + np.asarray(f_lambda, dtype=float)))


def deredden_relflux(wavelength, relflux, m_ext, ext_law: str | None = None, law: str | None = None, rv: float | None = None, fmlaw: str | None = None):
    """Deredden H-beta-relative flux using ``relflux * 10**(c(Hbeta) * f(lambda))``."""

    f_lambda = redlaw(wavelength, ext_law=ext_law, law=law, rv=rv, fmlaw=fmlaw)
    return np.asarray(relflux, dtype=float) * 10.0 ** (float(m_ext) * np.asarray(f_lambda, dtype=float))


def apply_extinction_correction(
    wavelength,
    flux,
    c_hbeta,
    *,
    relative: bool = True,
    ext_law: str | None = None,
    law: str | None = None,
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
    ``10**(c(Hbeta) * (1 + f(lambda)))``.  The ``law`` keyword is accepted as
    an alias for ``ext_law``.
    """

    if relative:
        return deredden_relflux(wavelength, flux, c_hbeta, ext_law=ext_law, law=law, rv=rv, fmlaw=fmlaw)
    return deredden_flux(wavelength, flux, c_hbeta, ext_law=ext_law, law=law, rv=rv, fmlaw=fmlaw)


def deredden_intensity(
    wavelength,
    flux,
    c_hbeta,
    *,
    relative: bool = True,
    ext_law: str | None = None,
    law: str | None = None,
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
        law=law,
        rv=rv,
        fmlaw=fmlaw,
    )



@dataclass
class ExtinctionResult:
    """Monte Carlo/summary result for a Balmer extinction calculation."""

    value: float
    err_minus: float | None = None
    err_plus: float | None = None
    samples: np.ndarray | None = None
    unit: str | None = None
    lines: list[dict[str, Any]] | None = None
    weights: np.ndarray | None = None
    individual: np.ndarray | None = None
    intrinsic: np.ndarray | None = None
    observed: np.ndarray | None = None
    wavelengths: np.ndarray | None = None
    formula: str | None = None
    note: str | None = None


def _balmer_upper_from_label(label: str | int | float) -> int:
    """Return upper Balmer level n from labels such as ``B5``, ``H5`` or 4340."""

    if isinstance(label, (int, np.integer)):
        return int(label)
    if isinstance(label, float):
        # laboratory wavelength fallback for common Balmer lines used in the
        # multi-Balmer extinction examples.
        wave = float(label)
        known = {
            6562.79: 3,
            4861.33: 4,
            4340.47: 5,
            4101.74: 6,
            3970.07: 7,
            3889.05: 8,
            3835.39: 9,
            3797.90: 10,
            3770.63: 11,
            3750.15: 12,
            3734.37: 13,
            3711.97: 15,
            3697.15: 17,
        }
        return known[min(known, key=lambda w: abs(w - wave))]
    text = str(label).strip().upper().replace(" ", "")
    if text.startswith("BALMER"):
        text = text.replace("BALMER", "B")
    if text.startswith("B") and text[1:].isdigit():
        return int(text[1:])
    if text.startswith("H") and text[1:].isdigit():
        return int(text[1:])
    try:
        return _balmer_upper_from_label(float(text))
    except Exception as exc:
        raise ValueError(f"Could not infer Balmer upper level from {label!r}") from exc


def _h_i_sh95_raw_column_for_balmer(n_upper: int) -> int:
    """Return SH95 raw-column index for the Balmer transition n->2.

    Storey & Hummer (1995) H I files in the AtomNeb/pyEQUIB layout have
    density and temperature in raw columns 0 and 1, followed by a triangular
    list of effective recombination coefficients.  For the Balmer series this
    gives raw column ``303 - n(n-1)/2``; e.g. Hbeta (4->2) is raw column 297.
    """

    n = int(n_upper)
    if n < 3:
        raise ValueError("Balmer lines require n_upper >= 3")
    return 303 - n * (n - 1) // 2


def _interp_h_i_sh95_column(h_i_aeff_data: Any, temperature: float, density: float, column: int) -> float:
    """Interpolate one raw SH95 H I effective-coefficient column."""

    if h_i_aeff_data is None:
        from . import rc

        h_i_aeff_data = rc.read_h_i_aeff(atomneb_compatible=True)
    if isinstance(h_i_aeff_data, dict):
        arr = np.asarray(h_i_aeff_data.get("aeff", []), dtype=float)
        temps = np.asarray(h_i_aeff_data.get("temperature", []), dtype=float)
        dens = np.asarray(h_i_aeff_data.get("density", []), dtype=float)
        atomneb_compatible = bool(h_i_aeff_data.get("atomneb_compatible", False))
    else:
        arr = np.asarray(h_i_aeff_data, dtype=float)
        dens = arr[:, 0] if arr.ndim == 2 and arr.shape[1] >= 2 else np.array([])
        temps = arr[:, 1] if arr.ndim == 2 and arr.shape[1] >= 2 else np.array([])
        atomneb_compatible = arr.ndim == 2 and arr.shape[1] >= 302

    if arr.ndim != 2 or arr.size == 0:
        return np.nan
    # Non-AtomNeb-compatible SH95 arrays returned by read_h_i_aeff() omit the
    # first two raw columns, so convert raw column -> compact column.
    col = int(column if atomneb_compatible or arr.shape[1] >= 302 else column - 2)
    if col < 0 or col >= arr.shape[1]:
        return np.nan

    vals = arr[:, col]
    if temps.size != arr.shape[0] or dens.size != arr.shape[0]:
        if arr.shape[1] >= 302:
            dens = arr[:, 0]
            temps = arr[:, 1]
        else:
            return np.nan

    T0 = max(float(temperature), 1.0e-300)
    ne0 = max(float(density), 1.0e-300)
    dens_arr = np.asarray(dens, dtype=float)
    finite_dens = dens_arr[np.isfinite(dens_arr)]
    if finite_dens.size == 0:
        return np.nan
    # SH95 H I density coordinate is often stored directly in cm^-3, while
    # some compact test arrays may store log10(ne).  Use the same convention as
    # diagnostics.hbeta_emissivity_from_sh95.
    use_log_density_grid = np.nanmax(finite_dens) <= 20.0 and np.nanmin(finite_dens) >= -5.0
    density_target = np.log10(ne0) if use_log_density_grid else ne0
    density_coord = dens_arr if use_log_density_grid else np.maximum(dens_arr, 1.0e-300)
    if not use_log_density_grid:
        density_target = np.log10(density_target)
        density_coord = np.log10(density_coord)

    unique_coord = np.unique(density_coord[np.isfinite(density_coord)])
    if unique_coord.size == 0:
        return np.nan
    nearest_coord = unique_coord[np.argmin(np.abs(unique_coord - density_target))]
    mask = (
        np.isfinite(temps)
        & np.isfinite(density_coord)
        & np.isfinite(vals)
        & (temps > 0)
        & (density_coord == nearest_coord)
        & (vals > 0)
    )
    if mask.sum() >= 2:
        order = np.argsort(temps[mask])
        return float(np.interp(np.log10(T0), np.log10(temps[mask][order]), vals[mask][order]))
    if mask.any():
        return float(vals[mask][0])
    return np.nan



# Balmer list adapted from the pyEQUIB ext_list.dat hydrogen Balmer entries.
# It is used for selecting full/short/custom Balmer subsets in multi-line
# extinction workflows; Hbeta (B4) is included in the list for completeness,
# but is normally treated as the denominator and excluded from c(Hbeta) lines.
_BALMER_LINES = [
    (3669.46, "B25", 25), (3671.48, "B24", 24), (3673.74, "B23", 23),
    (3676.36, "B22", 22), (3679.36, "B21", 21), (3682.81, "B20", 20),
    (3686.83, "B19", 19), (3691.56, "B18", 18), (3697.15, "B17", 17),
    (3703.86, "B16", 16), (3711.97, "B15", 15), (3721.94, "B14", 14),
    (3734.37, "B13", 13), (3750.15, "B12", 12), (3770.63, "B11", 11),
    (3797.90, "B10", 10), (3835.39, "B9", 9), (3889.05, "B8", 8),
    (3970.07, "B7", 7), (4101.74, "B6", 6), (4340.47, "B5", 5),
    (4861.33, "B4", 4), (6562.77, "B3", 3),
]
_SHORT_BALMER_LABELS = {"B17", "B15", "B13", "B12", "B11", "B10", "B9", "B7", "B6", "B5"}
_STRONG_BALMER_LABELS = {"B7", "B6", "B5", "B3"}


def balmer_line_list(set_name: str = "full", *, include_hbeta: bool = False, include_halpha: bool = True) -> list[dict[str, Any]]:
    """Return standard Balmer-line metadata for extinction workflows.

    Parameters
    ----------
    set_name:
        ``"full"`` returns the complete B25--B3 list from the pyEQUIB-style
        extinction list; ``"short"`` returns the IC 4997/Table 3 subset used
        by Danehkar & Parthasarathy (2022); ``"strong"`` returns the strongest
        common Balmer lines.  Hbeta is excluded by default because it is the
        denominator in c(Hbeta) calculations.
    include_hbeta:
        Include B4/Hbeta in the returned metadata.
    include_halpha:
        Include B3/Halpha when it belongs to the requested set.  For saturated
        Halpha observations, keep this False in the calling selection routine.
    """

    key = str(set_name).strip().lower()
    if key in {"ic4997", "table3"}:
        labels = _SHORT_BALMER_LABELS
    elif key == "short":
        labels = _SHORT_BALMER_LABELS
    elif key == "strong":
        labels = _STRONG_BALMER_LABELS
    elif key == "full":
        labels = None
    else:
        raise ValueError("Unknown Balmer set {!r}; use full, short, strong, or ic4997.".format(set_name))
    out: list[dict[str, Any]] = []
    for wave, label, n_upper in _BALMER_LINES:
        if labels is not None and label not in labels:
            continue
        if label == "B4" and not include_hbeta:
            continue
        if label == "B3" and not include_halpha:
            continue
        out.append({"wavelength": wave, "label": label, "n_upper": n_upper})
    return out


def filter_balmer_lines(
    lines: Sequence[Mapping[str, Any]],
    *,
    line_set: str = "short",
    wavelengths: Sequence[float] | None = None,
    tolerance: float = 1.0,
    include_halpha: bool = False,
) -> list[dict[str, Any]]:
    """Filter observed Balmer line dictionaries by a standard set or wavelengths.

    ``wavelengths`` takes precedence over ``line_set`` and is useful when a user
    wants an exact custom list.  Matching is by nearest wavelength within
    ``tolerance`` Angstrom.  Hbeta is always excluded because it is the reference
    line for the returned relative intensities.
    """

    if wavelengths is not None:
        targets = [float(w) for w in wavelengths]
        labels = None
    else:
        meta = balmer_line_list(line_set, include_hbeta=False, include_halpha=include_halpha)
        targets = [float(m["wavelength"]) for m in meta]
        labels = {str(m["label"]) for m in meta}
    selected: list[dict[str, Any]] = []
    for row in lines:
        try:
            wave = float(row.get("wavelength", row.get("lambda", np.nan)))
            n_upper = _balmer_upper_from_label(row.get("n_upper", row.get("label", wave)))
        except Exception:
            continue
        if n_upper == 4:
            continue
        if n_upper == 3 and not include_halpha:
            continue
        label = str(row.get("label", f"B{n_upper}"))
        keep = False
        if wavelengths is not None:
            keep = any(abs(wave - tw) <= float(tolerance) for tw in targets)
        else:
            keep = label.replace("H", "B") in labels if labels is not None else True
        if keep:
            selected.append(dict(row))
    selected.sort(key=lambda r: float(r.get("wavelength", np.nan)))
    return selected

def h_i_balmer_emissivity(
    n_upper: int | str | float,
    temperature: float,
    density: float,
    *,
    h_i_aeff_data: Any = None,
    case: str = "b",
) -> float:
    """Return H I Case-B Balmer emissivity from Storey & Hummer (1995).

    ``n_upper`` may be the upper level number (e.g. ``5`` for Hgamma), a
    Balmer label such as ``"B5"``/``"H5"``, or a common Balmer wavelength.
    """

    if h_i_aeff_data is None:
        from . import rc

        h_i_aeff_data = rc.read_h_i_aeff(case=case, atomneb_compatible=True)
    n = _balmer_upper_from_label(n_upper)
    return _interp_h_i_sh95_column(h_i_aeff_data, temperature, density, _h_i_sh95_raw_column_for_balmer(n))


def h_i_balmer_intrinsic_ratio(
    n_upper: int | str | float,
    temperature: float,
    density: float,
    *,
    h_i_aeff_data: Any = None,
    case: str = "b",
    denominator: int | str | float = 4,
) -> float:
    """Return intrinsic H I Case-B Balmer intensity ratio relative to Hbeta."""

    if h_i_aeff_data is None:
        from . import rc

        h_i_aeff_data = rc.read_h_i_aeff(case=case, atomneb_compatible=True)
    j_num = h_i_balmer_emissivity(n_upper, temperature, density, h_i_aeff_data=h_i_aeff_data, case=case)
    j_den = h_i_balmer_emissivity(denominator, temperature, density, h_i_aeff_data=h_i_aeff_data, case=case)
    if not np.isfinite(j_num) or not np.isfinite(j_den) or j_den <= 0:
        return np.nan
    return float(j_num / j_den)


def _sample_normal_or_uniform(value, err, n, rng, distribution):
    value = float(value)
    err = float(err or 0.0)
    if err <= 0 or n <= 0:
        return np.full(int(n), value, dtype=float)
    if str(distribution).lower().startswith("uni"):
        return rng.uniform(value - err, value + err, int(n))
    return rng.normal(value, err, int(n))


def c_hbeta_from_balmer_multi(
    lines: Sequence[Mapping[str, Any]],
    temperature: float = 10000.0,
    density: float = 1000.0,
    *,
    h_i_aeff_data: Any = None,
    case: str = "b",
    ext_law: str | None = "GAL",
    law: str | None = None,
    rv: float | None = None,
    fmlaw: str | None = None,
    weight_method: str = "intrinsic",
    error_method: str | None = None,
    nsample: int = 1000,
    sample_distribution: str = "normal",
    ci: float = 68.0,
    random_seed: int | None = None,
    keep_samples: bool = False,
) -> ExtinctionResult:
    """Estimate c(Hbeta) from multiple Balmer lines relative to Hbeta.

    Each line entry should provide at least ``wavelength`` and either
    ``observed`` or ``flux`` (on an Hbeta=100 scale).  Optional ``err`` is a
    1-sigma uncertainty in the same units.  Intrinsic ratios are computed from
    H I Case-B Storey & Hummer (1995) effective recombination coefficients.
    The default ``GAL`` reddening law follows the Seaton (1979) / Howarth
    (1983) Galactic law used by pyEQUIB-style workflows.  The multi-line mean
    is weighted by the predicted intrinsic line strength unless explicit
    ``weight`` values are supplied.
    """

    if h_i_aeff_data is None:
        from . import rc

        h_i_aeff_data = rc.read_h_i_aeff(case=case, atomneb_compatible=True)
    rows: list[dict[str, Any]] = []
    for item in lines:
        wave = float(item.get("wavelength", item.get("lambda", item.get("lambdaLab", np.nan))))
        if not np.isfinite(wave):
            continue
        observed = item.get("observed", item.get("flux", item.get("F", item.get("F(lambda)", None))))
        if observed is None:
            continue
        observed = float(observed)
        if not np.isfinite(observed) or observed <= 0:
            continue
        n_upper = item.get("n_upper", item.get("n", item.get("mult", item.get("label", wave))))
        try:
            n_upper = _balmer_upper_from_label(n_upper)
        except Exception:
            n_upper = _balmer_upper_from_label(wave)
        if n_upper == 4:
            continue
        err = item.get("err", item.get("flux_err", item.get("e_flux", item.get("e_F(lambda)", 0.0))))
        if err is None:
            err = 0.0
        err = float(err)
        # Percent errors are common in CDS line tables; users can pass either
        # absolute errors or set err_is_percent=True per row.
        if bool(item.get("err_is_percent", False)):
            err = observed * err / 100.0
        intrinsic = h_i_balmer_intrinsic_ratio(n_upper, temperature, density, h_i_aeff_data=h_i_aeff_data, case=case)
        f_lambda = float(redlaw(wave, ext_law=ext_law, law=law, rv=rv, fmlaw=fmlaw))
        if not np.isfinite(intrinsic) or intrinsic <= 0 or not np.isfinite(f_lambda) or f_lambda == 0:
            continue
        c_val = c_hbeta_from_balmer(observed / 100.0, intrinsic, wave, 4861.33, ext_law=ext_law, law=law, rv=rv, fmlaw=fmlaw)
        weight = item.get("weight", None)
        if weight is None:
            weight = intrinsic if str(weight_method).lower() != "table" else 1.0
        rows.append({
            "wavelength": wave,
            "n_upper": int(n_upper),
            "label": item.get("label", f"B{int(n_upper)}"),
            "observed": observed,
            "err": err,
            "intrinsic": float(intrinsic),
            "weight": float(weight),
            "c_hbeta": float(c_val),
        })
    if not rows:
        return ExtinctionResult(np.nan, np.nan, np.nan, None, lines=[])
    c_arr = np.array([r["c_hbeta"] for r in rows], dtype=float)
    w_arr = np.array([r["weight"] for r in rows], dtype=float)
    if not np.any(np.isfinite(w_arr) & (w_arr > 0)):
        w_arr = np.ones_like(c_arr)
    value = float(np.average(c_arr, weights=w_arr))
    samples = None
    err_minus = err_plus = None
    if error_method is not None and str(error_method).lower() in {"mc", "mcmc", "montecarlo", "monte_carlo"}:
        rng = np.random.default_rng(random_seed)
        ns = int(nsample)
        sample_stack = []
        for r in rows:
            obs_s = _sample_normal_or_uniform(r["observed"], r["err"], ns, rng, sample_distribution)
            obs_s = np.where(obs_s > 0, obs_s, np.nan)
            c_s = np.log10(float(r["intrinsic"]) / (obs_s / 100.0)) / float(redlaw(r["wavelength"], ext_law=ext_law, law=law, rv=rv, fmlaw=fmlaw))
            sample_stack.append(c_s)
        mat = np.vstack(sample_stack)
        weights = w_arr[:, None]
        valid = np.isfinite(mat)
        num = np.nansum(np.where(valid, mat * weights, 0.0), axis=0)
        den = np.nansum(np.where(valid, weights, 0.0), axis=0)
        out_samples = num / den
        finite = out_samples[np.isfinite(out_samples)]
        if finite.size:
            lo = (100.0 - float(ci)) / 2.0
            hi = 100.0 - lo
            qlo, qmid, qhi = np.percentile(finite, [lo, 50.0, hi])
            value = float(qmid)
            err_minus = float(qmid - qlo)
            err_plus = float(qhi - qmid)
        samples = out_samples if keep_samples else None
    return ExtinctionResult(
        value=value,
        err_minus=err_minus,
        err_plus=err_plus,
        samples=samples,
        unit=None,
        lines=rows,
        weights=w_arr,
        individual=c_arr,
        intrinsic=np.array([r["intrinsic"] for r in rows], dtype=float),
        observed=np.array([r["observed"] for r in rows], dtype=float),
        wavelengths=np.array([r["wavelength"] for r in rows], dtype=float),
        formula="weighted multi-Balmer c(Hbeta)",
        note="Case-B H I Storey & Hummer (1995); Seaton/Howarth GAL law by default",
    )

def c_hbeta_from_balmer(
    observed_ratio,
    intrinsic_ratio,
    wavelength_num,
    wavelength_den=4861.0,
    ext_law: str | None = None,
    law: str | None = None,
    rv: float | None = None,
    fmlaw: str | None = None,
):
    """Estimate c(Hbeta) from an observed/intrinsic Balmer ratio.

    The formula assumes both wavelengths are relative-flux measurements:

    ``c = log10((intrinsic_ratio)/(observed_ratio)) / (f(num)-f(den))``.

    The ``law`` keyword is accepted as an alias for ``ext_law``.
    """

    f_num = redlaw(wavelength_num, ext_law=ext_law, law=law, rv=rv, fmlaw=fmlaw)
    f_den = redlaw(wavelength_den, ext_law=ext_law, law=law, rv=rv, fmlaw=fmlaw)
    return np.log10(float(intrinsic_ratio) / float(observed_ratio)) / (float(f_num) - float(f_den))




@dataclass
class IterativeExtinctionResult:
    """Result from an iterative Balmer-extinction/physical-condition solve.

    The workflow estimates ``c(Hbeta)`` from Balmer lines at the current
    physical conditions, dereddens an observed line table, recomputes one
    temperature and one density diagnostic from the dereddened table, and
    repeats until ``c(Hbeta)``, ``Te``, and ``ne`` stop changing.
    """

    value: float
    temperature: float
    density: float
    converged: bool
    iterations: int
    history: list[dict[str, Any]]
    extinction_result: ExtinctionResult | None = None
    dereddened_table: list[dict[str, Any]] | None = None
    note: str | None = None


def _row_wavelength(row: Mapping[str, Any]) -> float | None:
    for key in ("wavelength_lab", "wavelength", "lambda", "lambdaLab", "wave"):
        if key in row and row.get(key) is not None:
            try:
                val = float(row.get(key))
            except Exception:
                continue
            if np.isfinite(val):
                return val
    return None


def _row_numeric_value(row: Mapping[str, Any], value_col: str) -> float | None:
    val = row.get(value_col)
    if val is None:
        return None
    try:
        out = float(val)
    except Exception:
        return None
    if not np.isfinite(out):
        return None
    return out


def _matching_line_value(
    table: Sequence[Mapping[str, Any]],
    wavelength: float,
    *,
    value_col: str,
    tolerance: float,
    ion: str | None = None,
) -> tuple[Mapping[str, Any], float] | None:
    candidates: list[tuple[float, Mapping[str, Any], float]] = []
    ion_norm = None if ion is None else str(ion).lower().replace(" ", "_").replace("-", "_")
    for row in table:
        if ion_norm is not None:
            row_ion = row.get("ion")
            if row_ion is not None and str(row_ion).lower() != ion_norm:
                continue
        wave = _row_wavelength(row)
        if wave is None:
            continue
        delta = abs(wave - float(wavelength))
        if delta > float(tolerance):
            continue
        val = _row_numeric_value(row, value_col)
        if val is None or val <= 0:
            continue
        candidates.append((delta, row, val))
    if not candidates:
        return None
    candidates.sort(key=lambda item: item[0])
    _, row, val = candidates[0]
    return row, val


def _row_percent_error(row: Mapping[str, Any], low_col: str | None, high_col: str | None) -> float:
    vals = []
    for col in (low_col, high_col):
        if col is None:
            continue
        raw = row.get(col)
        if raw is None:
            continue
        try:
            vals.append(abs(float(raw)))
        except Exception:
            continue
    if vals:
        return float(np.mean(vals))

    # Common single-column percentage-error names used by CDS/VizieR-style
    # tables and by the IC 4997 examples.  These are percentages, not absolute
    # flux errors.
    for col in (
        "flux_obs_err_percent",
        "flux_err_percent",
        "err_percent",
        "e_flux_percent",
        "e_flux_obs_percent",
    ):
        raw = row.get(col)
        if raw is None:
            continue
        try:
            return abs(float(raw))
        except Exception:
            continue

    # Backward-compatible fallback for rows that explicitly mark ``err`` as a
    # percent error.
    if bool(row.get("err_is_percent", False)) and row.get("err") is not None:
        try:
            return abs(float(row.get("err")))
        except Exception:
            pass
    return 0.0


def balmer_lines_from_table(
    table: Sequence[Mapping[str, Any]],
    *,
    value_col: str = "flux_obs",
    err_low_col: str | None = "flux_err_low_percent",
    err_high_col: str | None = "flux_err_high_percent",
    balmer_set: str = "ic4997",
    tolerance: float = 2.0,
    include_halpha: bool = False,
    hbeta_wavelength: float = 4861.33,
) -> list[dict[str, Any]]:
    """Extract Balmer-line inputs for :func:`c_hbeta_from_balmer_multi`.

    Returned ``observed`` values are normalized to ``F(Hbeta)=100``.  ``err``
    is an absolute uncertainty on the same scale when percent-error columns are
    available.  The helper accepts the normalized dictionaries returned by
    ``chianti_tools.obs.read_line_table`` and similar user tables.
    """

    rows = list(table)
    hbeta = _matching_line_value(rows, hbeta_wavelength, value_col=value_col, tolerance=tolerance, ion="h_i")
    if hbeta is None:
        hbeta = _matching_line_value(rows, hbeta_wavelength, value_col=value_col, tolerance=tolerance, ion=None)
    if hbeta is None:
        raise KeyError(f"Could not find Hbeta near {hbeta_wavelength} A in column {value_col!r}.")
    _hbeta_row, hbeta_value = hbeta
    if hbeta_value <= 0:
        raise ValueError("Hbeta value must be positive for Balmer normalization.")

    selected = filter_balmer_lines(
        balmer_line_list("full"),
        line_set=balmer_set,
        include_halpha=include_halpha,
        tolerance=tolerance,
    )
    out: list[dict[str, Any]] = []
    for meta in selected:
        wave = float(meta["wavelength"])
        match = _matching_line_value(rows, wave, value_col=value_col, tolerance=tolerance, ion="h_i")
        if match is None:
            match = _matching_line_value(rows, wave, value_col=value_col, tolerance=tolerance, ion=None)
        if match is None:
            continue
        row, val = match
        observed = 100.0 * float(val) / float(hbeta_value)
        pct = _row_percent_error(row, err_low_col, err_high_col)
        err = observed * pct / 100.0 if pct > 0 else 0.0
        item = dict(meta)
        item.update({"observed": observed, "err": err, "source_row": dict(row)})
        out.append(item)
    return out


def deredden_line_table(
    table: Sequence[Mapping[str, Any]],
    c_hbeta: float,
    *,
    value_col: str = "flux_obs",
    output_col: str = "intensity_dered_iter",
    relative: bool = True,
    ext_law: str | None = "GAL",
    law: str | None = None,
    rv: float | None = None,
    fmlaw: str | None = None,
) -> list[dict[str, Any]]:
    """Return a copy of a line table with a dereddened intensity column."""

    out: list[dict[str, Any]] = []
    for row in table:
        new_row = dict(row)
        wave = _row_wavelength(row)
        val = _row_numeric_value(row, value_col)
        if wave is not None and val is not None:
            new_row[output_col] = float(apply_extinction_correction(
                wave,
                val,
                c_hbeta,
                relative=relative,
                ext_law=ext_law,
                law=law,
                rv=rv,
                fmlaw=fmlaw,
            ))
        else:
            new_row[output_col] = None
        out.append(new_row)
    return out


def _line_fluxes_from_ratio_table(
    table: Sequence[Mapping[str, Any]],
    *,
    ion: str,
    wave_ratio: str,
    value_col: str,
    tolerance: float,
) -> dict[str, float]:
    """Return a wavelength->flux dictionary for all terms in a ratio expression."""

    from . import obs

    text = str(wave_ratio).replace(" ", "")
    tokens = re.findall(r"\d+(?:\.\d+)?", text)
    if not tokens:
        raise ValueError(f"No wavelengths found in wave_ratio={wave_ratio!r}.")
    out: dict[str, float] = {}
    for token in tokens:
        out[token] = float(obs.get_line_intensity(
            table,
            ion=ion,
            wavelength=float(token),
            value_col=value_col,
            tolerance=tolerance,
        ))
    return out


def iterate_balmer_extinction_conditions(
    table: Sequence[Mapping[str, Any]],
    *,
    balmer_lines: Sequence[Mapping[str, Any]] | None = None,
    balmer_set: str = "ic4997",
    value_col: str = "flux_obs",
    dereddened_col: str = "intensity_dered_iter",
    temp_diagnostic_value_col: str = "dereddened",
    dens_diagnostic_value_col: str = "dereddened",
    temp_ion: str = "n_ii",
    temp_wave_ratio: str = "5755/(6548+6584)",
    dens_ion: str = "o_ii",
    dens_wave_ratio: str = "3729/3726",
    temp_level_num: int | None = 5,
    dens_level_num: int | None = 5,
    initial_temperature: float = 10000.0,
    initial_density: float = 1000.0,
    max_iter: int = 20,
    c_tol: float = 1.0e-4,
    temperature_rtol: float = 1.0e-3,
    density_rtol: float = 1.0e-3,
    use_cross_temden: bool = True,
    cross_max_iter: int = 20,
    cross_tol: float = 1.0e-3,
    damping: float = 1.0,
    tolerance: float = 2.0,
    include_halpha: bool = False,
    balmer_err_low_col: str | None = "flux_err_low_percent",
    balmer_err_high_col: str | None = "flux_err_high_percent",
    h_i_aeff_data: Any = None,
    case: str = "b",
    ext_law: str | None = "GAL",
    law: str | None = None,
    rv: float | None = None,
    fmlaw: str | None = None,
    error_method: str | None = None,
    nsample: int = 1000,
    sample_distribution: str = "normal",
    ci: float = 68.0,
    random_seed: int | None = None,
    keep_samples: bool = False,
    temp_recombination_correction: str | dict[str, Any] | None = None,
    temp_recombination_temperature: float | None = None,
    temp_recombination_abundance: float | None = None,
    temp_recombination_hbeta_flux: float = 100.0,
    temp_recombination_auroral_wave: float | Sequence[float] | None = None,
    temp_recombination_wave_tolerance: float = 5.0,
    recombination_correction: str | dict[str, Any] | None = None,
    recombination_temperature: float | None = None,
    recombination_abundance: float | None = None,
    diag_solver: str | None = None,
    pop_solver: str | None = None,
    root: str | None = None,
) -> IterativeExtinctionResult:
    """Iterate multi-Balmer ``c(Hbeta)`` with one Te and one ne diagnostic.

    The routine estimates ``c(Hbeta)`` from Balmer lines, dereddens the line
    table, forms the chosen temperature and density diagnostic ratios, solves
    the coupled ``Te``--``ne`` cross diagnostic with ``calc_cross_temden`` by
    default, and repeats until ``c(Hbeta)``, ``Te``, and ``ne`` converge.  It is
    generic enough for IC 4997-style analyses without hard-wiring [N II] or
    [O II].  Set ``use_cross_temden=False`` to recover the older sequential
    update in which temperature is solved first and density second.

    Balmer-line flux errors can be propagated into the final extinction result
    with ``error_method='mc'``.  Percent-error columns are passed through
    ``balmer_err_low_col`` and ``balmer_err_high_col``; if those columns are not
    present, common names such as ``flux_obs_err_percent`` are auto-detected.
    Physical-condition uncertainties are not Monte-Carlo sampled.

    The temperature diagnostic can optionally subtract an auroral-line
    recombination contribution before solving ``Te``.  Use
    ``temp_recombination_correction='liu2000'`` together with fixed
    ``temp_recombination_temperature`` and ``temp_recombination_abundance``.
    The shorter aliases ``recombination_correction``,
    ``recombination_temperature``, and ``recombination_abundance`` are accepted
    for the temperature diagnostic.

    Diagnostic ratios are normally computed from the iteratively dereddened
    line table.  For close wavelength diagnostics where reddening has a
    negligible effect, set ``temp_diagnostic_value_col='observed'`` or
    ``dens_diagnostic_value_col='observed'`` to use the original flux column.
    A literal column name can also be supplied for advanced workflows.
    """

    from . import obs
    from .diagnostics import (
        calc_temperature,
        calc_density,
        calc_cross_temden,
        _normalize_recombination_correction,
        _recombination_correction_flux_from_config,
        _apply_recombination_correction_to_fluxes,
        _line_flux_ratio_from_fluxes,
    )

    if not (0.0 < float(damping) <= 1.0):
        raise ValueError("damping must be in the interval (0, 1].")

    if temp_recombination_correction is None and recombination_correction is not None:
        temp_recombination_correction = recombination_correction
    if temp_recombination_temperature is None and recombination_temperature is not None:
        temp_recombination_temperature = recombination_temperature
    if temp_recombination_abundance is None and recombination_abundance is not None:
        temp_recombination_abundance = recombination_abundance
    if temp_recombination_correction is not None:
        if temp_recombination_temperature is None:
            raise ValueError("temp_recombination_temperature is required when temp_recombination_correction is supplied.")
        if temp_recombination_abundance is None:
            raise ValueError("temp_recombination_abundance is required when temp_recombination_correction is supplied.")

    current_t = float(initial_temperature)
    current_n = float(initial_density)
    current_c = np.nan
    history: list[dict[str, Any]] = []
    last_ext: ExtinctionResult | None = None
    current_table = [dict(row) for row in table]
    converged = False

    if h_i_aeff_data is None:
        from . import rc
        h_i_aeff_data = rc.read_h_i_aeff(case=case, atomneb_compatible=True)

    def _diagnostic_table_and_column(selector: str, dered_table: Sequence[Mapping[str, Any]]) -> tuple[Sequence[Mapping[str, Any]], str, str]:
        key = str(selector).strip().lower()
        if key in {"dereddened", "dered", "corrected", "intensity"}:
            return dered_table, dereddened_col, "dereddened"
        if key in {"observed", "reddened", "raw", "flux"}:
            return table, value_col, "observed"
        return table, str(selector), str(selector)

    def _temperature_ratio_for_solver(
        ratio: float,
        line_fluxes: dict[str, float] | None,
    ) -> tuple[float, dict[str, Any] | None]:
        """Return the temperature ratio to pass into calc_cross_temden.

        When an auroral recombination correction is requested, apply it to the
        diagnostic numerator line(s) before forming the ratio.  This keeps the
        cross-diagnostic solve self-consistent while still allowing the Balmer
        loop to use a fixed ORL temperature and abundance for the correction.
        """

        if temp_recombination_correction is None:
            return float(ratio), None
        if line_fluxes is None:
            return float(ratio), None

        recomb_config = _normalize_recombination_correction(
            temp_recombination_correction,
            temp_ion,
        )
        if recomb_config is None:
            return float(ratio), None
        recomb_config["temperature"] = float(temp_recombination_temperature)
        recomb_config["abundance"] = float(temp_recombination_abundance)
        recomb_config.setdefault("hbeta_flux", float(temp_recombination_hbeta_flux))
        if temp_recombination_auroral_wave is not None:
            recomb_config["auroral_wave"] = temp_recombination_auroral_wave
        correction_flux, auroral_wave, recomb_info = _recombination_correction_flux_from_config(recomb_config)
        corrected_fluxes = _apply_recombination_correction_to_fluxes(
            temp_wave_ratio,
            line_fluxes,
            correction_flux,
            auroral_wave=auroral_wave,
            wave_tolerance=temp_recombination_wave_tolerance,
        )
        corrected_ratio = _line_flux_ratio_from_fluxes(temp_wave_ratio, corrected_fluxes)
        recomb_info["raw_ratio"] = float(ratio)
        recomb_info["corrected_ratio"] = float(corrected_ratio)
        return float(corrected_ratio), recomb_info

    base_balmer = None if balmer_lines is None else [dict(row) for row in balmer_lines]
    if base_balmer is None:
        base_balmer = balmer_lines_from_table(
            table,
            value_col=value_col,
            balmer_set=balmer_set,
            tolerance=tolerance,
            include_halpha=include_halpha,
            err_low_col=balmer_err_low_col,
            err_high_col=balmer_err_high_col,
        )

    for iteration in range(1, int(max_iter) + 1):
        ext_result = c_hbeta_from_balmer_multi(
            base_balmer,
            temperature=current_t,
            density=current_n,
            h_i_aeff_data=h_i_aeff_data,
            case=case,
            ext_law=ext_law,
            law=law,
            rv=rv,
            fmlaw=fmlaw,
            error_method=None,
            nsample=nsample,
            sample_distribution=sample_distribution,
            ci=ci,
            random_seed=random_seed,
            keep_samples=False,
        )
        new_c = float(ext_result.value)
        dered = deredden_line_table(
            table,
            new_c,
            value_col=value_col,
            output_col=dereddened_col,
            relative=True,
            ext_law=ext_law,
            law=law,
            rv=rv,
            fmlaw=fmlaw,
        )
        temp_diag_table, temp_diag_col, temp_diag_source = _diagnostic_table_and_column(
            temp_diagnostic_value_col, dered
        )
        temp_ratio = obs.calc_line_ratio_from_table(
            temp_diag_table,
            ion=temp_ion,
            wave_ratio=temp_wave_ratio,
            value_col=temp_diag_col,
            tolerance=tolerance,
        )
        temp_line_fluxes = None
        if temp_recombination_correction is not None:
            temp_line_fluxes = _line_fluxes_from_ratio_table(
                temp_diag_table,
                ion=temp_ion,
                wave_ratio=temp_wave_ratio,
                value_col=temp_diag_col,
                tolerance=tolerance,
            )
        temp_solver_ratio, temp_recomb_info = _temperature_ratio_for_solver(
            float(temp_ratio),
            temp_line_fluxes,
        )
        dens_diag_table, dens_diag_col, dens_diag_source = _diagnostic_table_and_column(
            dens_diagnostic_value_col, dered
        )
        dens_ratio = obs.calc_line_ratio_from_table(
            dens_diag_table,
            ion=dens_ion,
            wave_ratio=dens_wave_ratio,
            value_col=dens_diag_col,
            tolerance=tolerance,
        )

        if use_cross_temden:
            cross_info = calc_cross_temden(
                temp_ion=temp_ion,
                temp_ratio=temp_solver_ratio,
                temp_wave_ratio=temp_wave_ratio,
                dens_ion=dens_ion,
                dens_ratio=float(dens_ratio),
                dens_wave_ratio=dens_wave_ratio,
                temperature_init=current_t,
                density_init=current_n,
                temp_level_num=temp_level_num,
                dens_level_num=dens_level_num,
                root=root,
                max_iter=cross_max_iter,
                tol=cross_tol,
                diag_solver=diag_solver,
                pop_solver=pop_solver,
                return_info=True,
            )
            new_t_raw = float(cross_info["temperature"])
            new_n_raw = float(cross_info["density"])
            cross_converged = bool(cross_info.get("converged", False))
            cross_iterations = int(cross_info.get("iterations", 0))
        else:
            new_t_raw = float(calc_temperature(
                temp_ion,
                line_flux_ratio=temp_solver_ratio,
                density=current_n,
                wave_ratio=temp_wave_ratio,
                level_num=temp_level_num,
                diag_solver=diag_solver,
                pop_solver=pop_solver,
                root=root,
            ))
            new_n_raw = float(calc_density(
                dens_ion,
                line_flux_ratio=dens_ratio,
                temperature=new_t_raw,
                wave_ratio=dens_wave_ratio,
                level_num=dens_level_num,
                diag_solver=diag_solver,
                pop_solver=pop_solver,
                root=root,
            ))
            cross_converged = False
            cross_iterations = 0

        new_t = current_t + float(damping) * (new_t_raw - current_t)
        new_n = current_n + float(damping) * (new_n_raw - current_n)
        dc = np.inf if not np.isfinite(current_c) else abs(new_c - current_c)
        dt = abs(new_t - current_t) / max(abs(current_t), 1.0)
        dn = abs(new_n - current_n) / max(abs(current_n), 1.0)
        history.append({
            "iteration": iteration,
            "c_hbeta": new_c,
            "temperature": float(new_t),
            "density": float(new_n),
            "temperature_raw": float(new_t_raw),
            "density_raw": float(new_n_raw),
            "temperature_ratio": float(temp_solver_ratio),
            "temperature_ratio_raw": float(temp_ratio),
            "density_ratio": float(dens_ratio),
            "temperature_diagnostic_source": temp_diag_source,
            "temperature_diagnostic_value_col": temp_diag_col,
            "density_diagnostic_source": dens_diag_source,
            "density_diagnostic_value_col": dens_diag_col,
            "temperature_recombination_correction": temp_recombination_correction,
            "temperature_recombination_temperature": None if temp_recombination_temperature is None else float(temp_recombination_temperature),
            "temperature_recombination_abundance": None if temp_recombination_abundance is None else float(temp_recombination_abundance),
            "temperature_recombination_info": temp_recomb_info,
            "cross_temden": bool(use_cross_temden),
            "cross_converged": bool(cross_converged),
            "cross_iterations": int(cross_iterations),
            "delta_c": float(dc),
            "delta_temperature_rel": float(dt),
            "delta_density_rel": float(dn),
        })
        current_c, current_t, current_n = new_c, new_t, new_n
        current_table = dered
        last_ext = ext_result
        if dc <= float(c_tol) and dt <= float(temperature_rtol) and dn <= float(density_rtol):
            converged = True
            break

    if error_method is not None:
        last_ext = c_hbeta_from_balmer_multi(
            base_balmer,
            temperature=current_t,
            density=current_n,
            h_i_aeff_data=h_i_aeff_data,
            case=case,
            ext_law=ext_law,
            law=law,
            rv=rv,
            fmlaw=fmlaw,
            error_method=error_method,
            nsample=nsample,
            sample_distribution=sample_distribution,
            ci=ci,
            random_seed=random_seed,
            keep_samples=keep_samples,
        )
        current_c = float(last_ext.value)
        current_table = deredden_line_table(
            table,
            current_c,
            value_col=value_col,
            output_col=dereddened_col,
            relative=True,
            ext_law=ext_law,
            law=law,
            rv=rv,
            fmlaw=fmlaw,
        )

    return IterativeExtinctionResult(
        value=float(current_c),
        temperature=float(current_t),
        density=float(current_n),
        converged=bool(converged),
        iterations=len(history),
        history=history,
        extinction_result=last_ext,
        dereddened_table=current_table,
        note="Balmer flux errors only; Te/ne uncertainties are not Monte Carlo propagated.",
    )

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
