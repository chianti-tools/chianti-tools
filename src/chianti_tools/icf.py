"""Classical ionization-correction-factor helpers for nebular abundances.

The functions in this module operate on already-derived ionic abundances
(relative to H+).  They do not solve atomic populations or derive ionic
abundances from line fluxes; use :mod:`chianti_tools.diagnostics` and
:mod:`chianti_tools.rc` for that step.

The default ``scheme='classic'`` implements the common Kingsburgh & Barlow
(1994, MNRAS, 271, 257) optical planetary-nebula prescriptions summarized in
Appendix A of that paper.  The chlorine helper uses the companion prescription
``Cl/H = Cl++ * S/S++`` from Liu et al. (2000, MNRAS, 312, 585), and
``calc_fe_abundance`` implements the Izotov, Thuan & Lipovetsky (1994)
``Fe/H = Fe++ * 1.25 * O/O+`` correction used in Danehkar (2021)
Appendix A.  The optional ``scheme='DMS14'`` implements the optical model-grid
ICFs of Delgado-Inglada, Morisset & Stasińska (2014, MNRAS, 440, 536).
The high-level :func:`calc_icfs` dispatcher returns ICFs for several elements
using ``scheme='classic'``, ``scheme='DMS14'``, or by delegating to
:func:`chianti_tools.pie.calc_icfs` with ``scheme='pie'``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping
import math

import numpy as np


@dataclass(frozen=True)
class ICFResult:
    """Container returned by classical ICF helpers.

    Attributes
    ----------
    element:
        Element or abundance ratio name, for example ``"O"`` or ``"N/O"``.
    value:
        Corrected elemental abundance or abundance ratio.
    icf:
        Multiplicative ionization correction factor that was applied.
    observed:
        Sum of the observed ionic abundances to which ``icf`` was applied.
    scheme:
        ICF scheme name, for example ``"classic"``/``"KB94"`` or ``"DMS14"``.
    formula:
        Human-readable formula summary.
    note:
        Additional context for the selected formula.
    warning:
        Warning string when the formula is extrapolated or weakly constrained.
    inputs:
        Normalized input ionic abundances used in the calculation.
    """

    element: str
    value: float
    icf: float
    observed: float
    scheme: str
    formula: str
    note: str = ""
    warning: str = ""
    inputs: Mapping[str, float] | None = None

    def __float__(self) -> float:  # pragma: no cover - convenience only
        return float(self.value)

    def as_dict(self) -> dict[str, Any]:
        return {
            "element": self.element,
            "value": self.value,
            "icf": self.icf,
            "observed": self.observed,
            "scheme": self.scheme,
            "formula": self.formula,
            "note": self.note,
            "warning": self.warning,
            "inputs": dict(self.inputs or {}),
        }


def _finite_float(value: Any, name: str) -> float:
    val = float(value)
    if not np.isfinite(val):
        raise ValueError(f"{name} must be finite.")
    if val < 0:
        raise ValueError(f"{name} must be non-negative.")
    return val


def _norm_key(key: str) -> str:
    text = str(key).strip().lower().replace(" ", "").replace("-", "_")
    text = text.replace("+", "p")
    text = text.replace("ion", "")
    aliases = {
        "h_i": "h0",
        "h_ii": "hp",
        "he_i": "hep",      # He I recombination line abundance = He+/H+
        "he_ii": "hepp",    # He II recombination line abundance = He++/H+
        "hei": "hep",
        "heii": "hepp",
        "he_p": "hep",
        "he_pp": "hepp",
        "heplus": "hep",
        "he_plus": "hep",
        "heplusplus": "hepp",
        "he_plusplus": "hepp",
        "hep": "hep",
        "hepp": "hepp",
        "o_i": "o0",
        "o_ii": "op",
        "o_iii": "opp",
        "o_iv": "oppp",
        "oi": "o0",
        "oii": "op",
        "oiii": "opp",
        "oiv": "oppp",
        "op": "op",
        "opp": "opp",
        "oppp": "oppp",
        "o_plus": "op",
        "o_plusplus": "opp",
        "o_plus": "op",
        "o3p": "oppp",
        "n_ii": "np",
        "n_iii": "npp",
        "n_iv": "n3p",
        "n_v": "n4p",
        "nii": "np",
        "niii": "npp",
        "niv": "n3p",
        "nv": "n4p",
        "np": "np",
        "npp": "npp",
        "n3p": "n3p",
        "n_3plus": "n3p",
        "n4p": "n4p",
        "n_plus": "np",
        "n_plusplus": "npp",
        "nplus": "np",
        "ne_iii": "nepp",
        "ne_iv": "neppp",
        "ne_v": "ne4p",
        "neiii": "nepp",
        "neiv": "neppp",
        "nev": "ne4p",
        "ne_4plus": "ne4p",
        "ne4plus": "ne4p",
        "nepp": "nepp",
        "ne_plusplus": "nepp",
        "ne_plus": "nep",
        "neplusplus": "nepp",
        "s_ii": "sp",
        "s_iii": "spp",
        "sii": "sp",
        "siii": "spp",
        "sp": "sp",
        "s_plus": "sp",
        "splus": "sp",
        "spp": "spp",
        "s_plusplus": "spp",
        "splusplus": "spp",
        "ar_iii": "arpp",
        "ar_iv": "arppp",
        "ar_v": "ar4p",
        "ariii": "arpp",
        "ariv": "arppp",
        "arv": "ar4p",
        "arpp": "arpp",
        "ar_plusplus": "arpp",
        "ar_plus2": "arpp",
        "ar2plus": "arpp",
        "arppp": "arppp",
        "ar3p": "arppp",
        "arp3": "arppp",
        "ar_3plus": "arppp",
        "ar4p": "ar4p",
        "arp4": "ar4p",
        "ar_4plus": "ar4p",
        "ar_3plus": "arppp",
        "ar3plus": "arppp",
        "cl_ii": "clp",
        "cl_iii": "clpp",
        "cl_iv": "clppp",
        "clii": "clp",
        "cliii": "clpp",
        "cliv": "clppp",
        "clp": "clp",
        "cl_plus": "clp",
        "clplus": "clp",
        "clpp": "clpp",
        "cl_plusplus": "clpp",
        "clplusplus": "clpp",
        "clppp": "clppp",
        "cl3p": "clppp",
        "cl_3plus": "clppp",
        "cl3plus": "clppp",
        "fe_iii": "fepp",
        "feiii": "fepp",
        "fepp": "fepp",
        "fe_plusplus": "fepp",
        "feplusplus": "fepp",
        "fe2p": "fepp",
        "fe2plus": "fepp",
        "fe^2p": "fepp",
        "fe_2plus": "fepp",
        "c_ii": "cp",
        "c_iii": "cpp",
        "c_iv": "cppp",
        "c_v": "c4p",
        "cii": "cp",
        "ciii": "cpp",
        "civ": "cppp",
        "cv": "c4p",
        "cp": "cp",
        "cpp": "cpp",
        "c_plusplus": "cpp",
        "cplusplus": "cpp",
        "cppp": "cppp",
        "c3p": "cppp",
        "c_3plus": "cppp",
        "c3plus": "cppp",
        "c4p": "c4p",
        "c_4plus": "c4p",
        "c4plus": "c4p",
    }
    return aliases.get(text, text)


def _normalize_ions(ions: Mapping[str, Any] | None = None, **kwargs: Any) -> dict[str, float]:
    out: dict[str, float] = {}
    if ions:
        for key, value in ions.items():
            if value is None:
                continue
            out[_norm_key(key)] = _finite_float(value, str(key))
    for key, value in kwargs.items():
        if value is None:
            continue
        out[_norm_key(key)] = _finite_float(value, str(key))
    return out


def _need(vals: Mapping[str, float], key: str, label: str) -> float:
    if key not in vals:
        raise KeyError(f"Missing required ionic abundance {label!r}.")
    return vals[key]


def _safe_div(num: float, den: float, what: str) -> float:
    if den <= 0:
        raise ZeroDivisionError(f"Cannot compute {what}; denominator is zero.")
    return num / den


def _scheme_name(scheme: str) -> str:
    s = str(scheme).strip().lower().replace("_", "").replace("-", "")
    if s in {"classic", "classical", "kb94", "kingsburghbarlow1994", "kingsburghbarlow", "itl94", "izotov1994", "izotovthuanlipovetsky1994"}:
        return "classic"
    if s in {"dms14", "delgadoinglada2014", "delgadoingladamorissetstasinska2014", "delgadoingladamorissetstasinska", "delgadoinglada"}:
        return "dms14"
    if s in {"pie", "photoionization", "photoionizationequilibrium"}:
        return "pie"
    raise ValueError("Supported ICF schemes are 'classic'/'KB94', 'DMS14', and 'pie'.")


def list_icf_schemes() -> list[str]:
    """Return available high-level ICF scheme names."""

    return ["classic", "DMS14", "pie"]


def _calc_icfs_scheme_name(scheme: str) -> str:
    """Normalize scheme names accepted by :func:`calc_icfs`."""

    s = str(scheme).strip().lower().replace("_", "").replace("-", "")
    if s in {"pie", "photoionization", "photoionizationequilibrium"}:
        return "pie"
    if s in {"classic", "classical", "kb94", "kingsburghbarlow1994", "kingsburghbarlow", "itl94", "izotov1994", "izotovthuanlipovetsky1994"}:
        return "classic"
    if s in {"dms14", "delgadoinglada2014", "delgadoingladamorissetstasinska2014", "delgadoingladamorissetstasinska", "delgadoinglada"}:
        return "dms14"
    raise ValueError("Supported calc_icfs schemes are 'classic', 'DMS14', and 'pie'.")


def _dms14_warning(parts: list[str]) -> str:
    return " ".join(part for part in parts if part)


def _dms14_omega(vals: Mapping[str, float]) -> float:
    op = _need(vals, "op", "O+")
    opp = _need(vals, "opp", "O++")
    return _safe_div(opp, op + opp, "omega = O++/(O+ + O++)")


def _dms14_upsilon(vals: Mapping[str, float]) -> tuple[float, bool, str]:
    """Return DMS14 upsilon = He++/(He+ + He++) and He II detection flag."""
    hep = vals.get("hep", 0.0)
    hepp = vals.get("hepp", 0.0)
    if hepp > 0.0:
        if hep <= 0.0:
            raise KeyError("He+ is required when He++ is supplied for DMS14 ICFs.")
        return _safe_div(hepp, hep + hepp, "upsilon = He++/(He+ + He++)"), True, ""
    if hep <= 0.0:
        return 0.0, False, "No He++ abundance was supplied; DMS14 no-He-II branch / upsilon=0 was assumed where needed."
    return 0.0, False, ""


def _dms14_upsilon_prime(upsilon: float, heii_detected: bool) -> float:
    """Return DMS14 upsilon-prime for the Ne++/O++ ICF."""
    if not heii_detected:
        return 0.01
    if upsilon < 0.015:
        return 0.015
    return upsilon


def _dms14_o_total(vals: Mapping[str, float]) -> tuple[float, float, float, str]:
    op = _need(vals, "op", "O+")
    opp = _need(vals, "opp", "O++")
    upsilon, _heii, uwarn = _dms14_upsilon(vals)
    warnings = [uwarn]
    if upsilon < 0.95:
        log_icf = (0.08 * upsilon + 0.006 * upsilon**2) / (0.34 - 0.27 * upsilon)
        icf = 10.0**log_icf
    else:
        log_icf = 0.0
        icf = 1.0
        warnings.append("DMS14 O ICF is outside its recommended validity range for upsilon >= 0.95; returned ICF=1 as a conservative fallback.")
    return (op + opp) * icf, icf, upsilon, _dms14_warning(warnings)


def _dms14_result(
    element: str,
    value: float,
    icf: float,
    observed: float,
    formula: str,
    vals: Mapping[str, float],
    *,
    note: str = "",
    warning: str = "",
) -> ICFResult:
    base_note = "Applied Delgado-Inglada, Morisset & Stasińska (2014) model-grid optical ICF scheme."
    note = (base_note + (" " + note if note else "")).strip()
    return ICFResult(element, value, icf, observed, "DMS14", formula, note=note, warning=warning, inputs=vals)


def _calc_dms14_element(element: str, vals: Mapping[str, float]) -> ICFResult:
    """Evaluate Delgado-Inglada et al. (2014) ICFs for normalized ions."""
    elem = str(element).strip().lower().replace(" ", "")
    vals = dict(vals)
    omega = _dms14_omega(vals) if elem not in {"he", "helium"} else None
    upsilon, heii_detected, uwarn = _dms14_upsilon(vals)

    if elem in {"he", "helium"}:
        hep = vals.get("hep", 0.0)
        hepp = vals.get("hepp", 0.0)
        if hep == 0.0 and hepp == 0.0:
            raise KeyError("Missing He+ and/or He++ ionic abundance.")
        observed = hep + hepp
        warning = "DMS14 recommend ICF(He+ + He++)=1; for low-ionization objects neutral He is included in the uncertainty, not in the central ICF."
        return _dms14_result("He", observed, 1.0, observed, "He/H = He+ + He++", vals, warning=warning)

    o_total, o_icf, upsilon, owarn = _dms14_o_total(vals)
    op = _need(vals, "op", "O+")
    opp = _need(vals, "opp", "O++")
    omega = _safe_div(opp, op + opp, "omega = O++/(O+ + O++)")
    warnings = [owarn]

    if elem in {"o", "oxygen"}:
        return _dms14_result(
            "O",
            o_total,
            o_icf,
            op + opp,
            "O/H = (O+ + O++) * 10^[(0.08*upsilon + 0.006*upsilon^2)/(0.34 - 0.27*upsilon)]",
            vals,
            warning=_dms14_warning(warnings),
        )

    if elem in {"n/o", "no"}:
        npv = _need(vals, "np", "N+")
        if omega >= 0.95:
            warnings.append("DMS14 N/O ICF is outside its recommended validity range for omega >= 0.95.")
        if heii_detected and upsilon > 0.0 and omega < 0.95:
            factor = 10.0 ** (-0.16 * omega * (1.0 + math.log10(upsilon)))
            formula = "N/O = (N+/O+) * 10^[-0.16*omega*(1 + log10(upsilon))]"
        else:
            factor = 10.0 ** (0.64 * omega)
            formula = "N/O = (N+/O+) * 10^(0.64*omega)  [no He II branch]"
        observed = _safe_div(npv, op, "N+/O+")
        return _dms14_result("N/O", observed * factor, factor, observed, formula, vals, warning=_dms14_warning(warnings))

    if elem in {"n", "nitrogen"}:
        npv = _need(vals, "np", "N+")
        n_over_o = _calc_dms14_element("N/O", vals)
        value = n_over_o.value * o_total
        icf = _safe_div(value, npv, "ICF(N)")
        return _dms14_result("N", value, icf, npv, "N/H = N+ * (O/O+) * ICF_DMS14(N+/O+)", vals, warning=n_over_o.warning)

    if elem in {"ne/o", "neo"}:
        nepp = _need(vals, "nepp", "Ne++")
        if omega <= 0.1:
            warnings.append("DMS14 Ne/O ICF is outside its recommended validity range for omega <= 0.1.")
        up = _dms14_upsilon_prime(upsilon, heii_detected)
        factor = omega + ((0.014 / up + 2.0 * up**2.7) ** 3) * (0.7 + 0.2 * omega - 0.8 * omega**2)
        observed = _safe_div(nepp, opp, "Ne++/O++")
        return _dms14_result("Ne/O", observed * factor, factor, observed, "Ne/O = (Ne++/O++) * {omega + [(0.014/upsilon_prime + 2*upsilon_prime^2.7)^3]*(0.7 + 0.2*omega - 0.8*omega^2)}", vals, warning=_dms14_warning(warnings))

    if elem in {"ne", "neon"}:
        nepp = _need(vals, "nepp", "Ne++")
        ne4p = vals.get("ne4p", 0.0)
        if ne4p > 0.0:
            if upsilon <= 0.02:
                warnings.append("DMS14 Ne++ + Ne4+ ICF is outside its recommended validity range for upsilon <= 0.02.")
            observed = nepp + ne4p
            icf = (1.31 + 12.68 * upsilon**2.57) ** 0.27
            return _dms14_result("Ne", observed * icf, icf, observed, "Ne/H = (Ne++ + Ne4+) * (1.31 + 12.68*upsilon^2.57)^0.27", vals, warning=_dms14_warning(warnings))
        ne_over_o = _calc_dms14_element("Ne/O", vals)
        value = ne_over_o.value * o_total
        icf = _safe_div(value, nepp, "ICF(Ne)")
        return _dms14_result("Ne", value, icf, nepp, "Ne/H = Ne++ * (O/O++) * ICF_DMS14(Ne++/O++)", vals, warning=ne_over_o.warning)

    if elem in {"s", "sulfur", "sulphur"}:
        sp = _need(vals, "sp", "S+")
        spp = vals.get("spp", 0.0)
        if spp <= 0.0:
            if upsilon <= 0.02:
                warnings.append("DMS14 S+/O+ ICF is outside its recommended validity range for upsilon <= 0.02.")
            factor = 10.0 ** (0.31 - 0.52 * upsilon)
            observed = sp
            value = observed * _safe_div(o_total, op, "O/O+") * factor
            icf = _safe_div(value, observed, "ICF(S)")
            formula = "S/H = S+ * (O/O+) * 10^(0.31 - 0.52*upsilon)"
        else:
            if omega >= 0.95:
                warnings.append("DMS14 (S+ + S++)/O+ ICF is outside its recommended validity range for omega >= 0.95.")
            log_factor = (-0.02 - 0.03 * omega - 2.31 * omega**2 + 2.19 * omega**3) / (0.69 + 2.09 * omega - 2.69 * omega**2)
            factor = 10.0 ** log_factor
            observed = sp + spp
            value = observed * _safe_div(o_total, op, "O/O+") * factor
            icf = _safe_div(value, observed, "ICF(S)")
            formula = "S/H = (S+ + S++) * (O/O+) * 10^[(-0.02 -0.03*omega -2.31*omega^2 +2.19*omega^3)/(0.69 +2.09*omega -2.69*omega^2)]"
        return _dms14_result("S", value, icf, observed, formula, vals, warning=_dms14_warning(warnings))

    if elem in {"cl", "chlorine"}:
        clp = vals.get("clp", 0.0)
        clpp = _need(vals, "clpp", "Cl++")
        clppp = vals.get("clppp", 0.0)
        if clp > 0.0 and clppp > 0.0:
            observed = clp + clpp + clppp
            icf = 0.98 + (0.56 - 0.57 * upsilon) ** 7.64
            formula = "Cl/H = (Cl+ + Cl++ + Cl3+) * [0.98 + (0.56 - 0.57*upsilon)^7.64]"
            value = observed * icf
        elif clp > 0.0 and omega <= 0.02:
            observed = clp + clpp
            value = observed * _safe_div(o_total, op, "O/O+")
            icf = _safe_div(value, observed, "ICF(Cl)")
            formula = "Cl/H = (Cl+ + Cl++) * (O/O+)  [low-ionization DMS14 branch]"
        else:
            if not (0.02 < omega < 0.95):
                warnings.append("DMS14 Cl++/O+ ICF is outside its recommended validity range 0.02 < omega < 0.95.")
            observed = clpp
            factor = (4.1620 - 4.1622 * omega**0.21) ** 0.75
            value = observed * _safe_div(o_total, op, "O/O+") * factor
            icf = _safe_div(value, observed, "ICF(Cl)")
            formula = "Cl/H = Cl++ * (O/O+) * (4.1620 - 4.1622*omega^0.21)^0.75"
        return _dms14_result("Cl", value, icf, observed, formula, vals, warning=_dms14_warning(warnings))

    if elem in {"ar", "argon"}:
        arpp = _need(vals, "arpp", "Ar++")
        if not (0.05 < omega < 0.95):
            warnings.append("DMS14 Ar++/(O+ + O++) ICF is outside its recommended validity range 0.05 < omega < 0.95.")
        if omega <= 0.5:
            log_factor = 0.05 / (0.06 + omega) - 0.07
        else:
            log_factor = (0.03 * omega) / (0.4 - 0.3 * omega) - 0.05
        factor = 10.0 ** log_factor
        observed = arpp
        value = arpp * _safe_div(o_total, op + opp, "O/(O+ + O++)") * factor
        icf = _safe_div(value, observed, "ICF(Ar)")
        return _dms14_result("Ar", value, icf, observed, "Ar/H = Ar++ * [O/(O+ + O++)] * ICF_DMS14(Ar++/(O+ + O++))", vals, warning=_dms14_warning(warnings))

    if elem in {"c/o", "co"}:
        cpp = _need(vals, "cpp", "C++")
        if not (0.05 < omega < 0.97):
            warnings.append("DMS14 C++/O++ ICF is outside its recommended validity range 0.05 < omega < 0.97.")
        factor = 0.05 + 2.21 * omega - 2.77 * omega**2 + 1.74 * omega**3
        observed = _safe_div(cpp, opp, "C++/O++")
        return _dms14_result("C/O", observed * factor, factor, observed, "C/O = (C++/O++) * (0.05 + 2.21*omega - 2.77*omega^2 + 1.74*omega^3)", vals, warning=_dms14_warning(warnings))

    if elem in {"c", "carbon", "c_orl", "corl", "c/horl", "carbon_orl"}:
        cpp = _need(vals, "cpp", "C++")
        c_over_o = _calc_dms14_element("C/O", vals)
        value = c_over_o.value * o_total
        icf = _safe_div(value, cpp, "ICF(C)")
        return _dms14_result("C", value, icf, cpp, "C/H = C++ * (O/O++) * (0.05 + 2.21*omega - 2.77*omega^2 + 1.74*omega^3)", vals, warning=c_over_o.warning)

    raise ValueError(f"Unsupported element or ratio {element!r} for DMS14 ICFs.")


def calc_dms14_abundance(
    element: str,
    ions: Mapping[str, Any],
    *,
    he_ions: Mapping[str, Any] | None = None,
) -> ICFResult:
    """Calculate a Delgado-Inglada et al. (2014) model-grid abundance.

    Parameters are the same as :func:`calc_element_abundance`, but the selected
    scheme is fixed to ``DMS14``.  The helper implements the optical ICFs for
    He, O, N, Ne, S, Cl, Ar, and C, and the abundance-ratio helpers ``N/O``,
    ``Ne/O``, and ``C/O``.
    """

    vals = _normalize_ions(ions)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    return _calc_dms14_element(element, vals)

def calc_ec(*args: Any, **kwargs: Any):
    """Forward to :func:`chianti_tools.diagnostics.calc_ec`.

    The function is defined here as a lightweight convenience wrapper so future
    ICF workflows can access the excitation-class diagnostic without duplicating
    the implementation in :mod:`chianti_tools.diagnostics`.
    """

    from .diagnostics import calc_ec as _calc_ec

    return _calc_ec(*args, **kwargs)


def calc_teff(*args: Any, **kwargs: Any):
    """Forward to :func:`chianti_tools.diagnostics.calc_teff`."""

    from .diagnostics import calc_teff as _calc_teff

    return _calc_teff(*args, **kwargs)



def calc_teff_ec(*args: Any, **kwargs: Any):
    """Forward to :func:`chianti_tools.diagnostics.calc_teff_ec`."""

    from .diagnostics import calc_teff_ec as _calc_teff_ec

    return _calc_teff_ec(*args, **kwargs)


def calc_adf(orl_abundance: float, cel_abundance: float) -> float:
    """Return the abundance discrepancy factor, ``ORL / CEL``."""

    return _safe_div(_finite_float(orl_abundance, "orl_abundance"), _finite_float(cel_abundance, "cel_abundance"), "ADF")


def calc_log_adf(orl_abundance: float, cel_abundance: float) -> float:
    """Return ``log10(ORL / CEL)``."""

    return math.log10(calc_adf(orl_abundance, cel_abundance))


def calc_adf_log10(orl_abundance: float, cel_abundance: float) -> float:
    """Alias for :func:`calc_log_adf`."""

    return calc_log_adf(orl_abundance, cel_abundance)


def calc_o_abundance(
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    o_3plus: float | None = None,
    n_plus: float | None = None,
    n_plusplus: float | None = None,
    n_3plus: float | None = None,
    n_4plus: float | None = None,
    he_plus: float | None = None,
    he_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical oxygen abundance from Kingsburgh & Barlow Appendix A.

    The common optical case uses Eq. (A9)-(A10),
    ``O/H = (O+ + O++) * (1 + He++/He+)**(2/3)``, when He++ is present.
    Additional optional branches implement the Appendix A nitrogen-based high
    ionization corrections when O3+ and/or N4+ are supplied.
    """

    scheme_norm = _scheme_name(scheme)
    vals = _normalize_ions(
        ions,
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        o_3plus=o_3plus,
        n_plus=n_plus,
        n_plusplus=n_plusplus,
        n_3plus=n_3plus,
        n_4plus=n_4plus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
    )
    if scheme_norm == "dms14":
        return _calc_dms14_element("O", vals)
    op = _need(vals, "op", "O+")
    opp = _need(vals, "opp", "O++")
    oppp = vals.get("oppp", 0.0)
    observed = op + opp + oppp

    # KB94 Eqs. (A3)-(A6): if O+, O++, O3+ are observed and N4+ is present,
    # use f(O4+) = 0.95 f(N4+) and correct the observed O+ + O++ + O3+.
    if oppp > 0.0 and vals.get("n4p", 0.0) > 0.0:
        nsum = vals.get("np", 0.0) + vals.get("npp", 0.0) + vals.get("n3p", 0.0) + vals.get("n4p", 0.0)
        f_n4 = _safe_div(vals["n4p"], nsum, "f(N4+)")
        icf = _safe_div(1.0, 1.0 - 0.95 * f_n4, "ICF(O)")
        note = "Applied KB94 Appendix A Eqs. (A3)-(A6): f(O4+) = 0.95 f(N4+)."
        formula = "O/H = (O+ + O++ + O3+) / (1 - 0.95 f(N4+))"
        return ICFResult("O", observed * icf, icf, observed, "classic", formula, note, inputs=vals)

    # If O3+ is observed and no N4+ correction is available, KB94 treat the
    # observed O+ + O++ + O3+ sum as the total oxygen abundance.
    if oppp > 0.0:
        note = "Used observed O+ + O++ + O3+ sum; no N4+ correction was supplied (KB94 Appendix A oxygen discussion)."
        return ICFResult("O", observed, 1.0, observed, "classic", "O/H = O+ + O++ + O3+", note, inputs=vals)

    # KB94 Eqs. (A7)-(A8): when N4+ is seen but O3+ is not, correct the optical
    # oxygen sum using the nitrogen ionization balance.
    if vals.get("n4p", 0.0) > 0.0:
        nsum = vals.get("np", 0.0) + vals.get("npp", 0.0) + vals.get("n3p", 0.0) + vals.get("n4p", 0.0)
        nlow = vals.get("np", 0.0) + vals.get("npp", 0.0)
        icf = _safe_div(nsum, nlow, "ICF(O) from N ionization balance")
        observed = op + opp
        note = "Applied KB94 Appendix A Eqs. (A7)-(A8): corrected unobserved O3+ and O4+ using the nitrogen ionization balance."
        return ICFResult("O", observed * icf, icf, observed, "classic", "O/H = (O+ + O++) * (N+ + N++ + N3+ + N4+) / (N+ + N++)", note, inputs=vals)

    observed = op + opp
    icf = 1.0
    note = "No He++ correction was applied."
    if vals.get("hepp", 0.0) > 0:
        hep = _need(vals, "hep", "He+")
        icf = (1.0 + vals["hepp"] / hep) ** (2.0 / 3.0)
        note = "Applied classical O3+ correction from He++/He+ (Kingsburgh & Barlow 1994 MNRAS 271, 257, Eq. A9)."
    return ICFResult("O", observed * icf, icf, observed, "classic", "O/H = (O+ + O++) * (1 + He++/He+)^(2/3)", note, inputs=vals)

def calc_he_abundance(
    he_plus: float | None = None,
    he_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical helium abundance, ``He/H = He+ + He++``."""

    scheme_norm = _scheme_name(scheme)
    vals = _normalize_ions(ions, he_plus=he_plus, he_plusplus=he_plusplus)
    if scheme_norm == "dms14":
        return _calc_dms14_element("He", vals)
    hep = vals.get("hep", 0.0)
    hepp = vals.get("hepp", 0.0)
    if hep == 0.0 and hepp == 0.0:
        raise KeyError("Missing He+ and/or He++ ionic abundance.")
    observed = hep + hepp
    return ICFResult("He", observed, 1.0, observed, "classic", "He/H = He+ + He++", inputs=vals)


def calc_n_over_o(n_plus: float | None = None, o_plus: float | None = None, *, ions: Mapping[str, Any] | None = None) -> ICFResult:
    """Classical nitrogen ratio, ``N/O = N+ / O+``."""

    vals = _normalize_ions(ions, n_plus=n_plus, o_plus=o_plus)
    npv = _need(vals, "np", "N+")
    op = _need(vals, "op", "O+")
    val = _safe_div(npv, op, "N/O")
    return ICFResult("N/O", val, 1.0, val, "classic", "N/O = N+ / O+", inputs=vals)


def calc_ne_over_o(ne_plusplus: float | None = None, o_plusplus: float | None = None, *, ions: Mapping[str, Any] | None = None) -> ICFResult:
    """Classical neon ratio, ``Ne/O = Ne++ / O++``."""

    vals = _normalize_ions(ions, ne_plusplus=ne_plusplus, o_plusplus=o_plusplus)
    nepp = _need(vals, "nepp", "Ne++")
    opp = _need(vals, "opp", "O++")
    val = _safe_div(nepp, opp, "Ne/O")
    return ICFResult("Ne/O", val, 1.0, val, "classic", "Ne/O = Ne++ / O++", inputs=vals)


def calc_c_over_o(c_plusplus: float | None = None, o_plusplus: float | None = None, *, ions: Mapping[str, Any] | None = None) -> ICFResult:
    """Classical carbon ratio, ``C/O = C++ / O++``."""

    vals = _normalize_ions(ions, c_plusplus=c_plusplus, o_plusplus=o_plusplus)
    cpp = _need(vals, "cpp", "C++")
    opp = _need(vals, "opp", "O++")
    val = _safe_div(cpp, opp, "C/O")
    return ICFResult("C/O", val, 1.0, val, "classic", "C/O = C++ / O++", inputs=vals)


def calc_n_abundance(
    n_plus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical nitrogen abundance, ``N/H = N+ * O/O+``."""

    scheme_norm = _scheme_name(scheme)
    vals = _normalize_ions(ions, n_plus=n_plus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    if scheme_norm == "dms14":
        return _calc_dms14_element("N", vals)
    npv = _need(vals, "np", "N+")
    op = _need(vals, "op", "O+")
    o = calc_o_abundance(ions=vals, scheme=scheme).value
    icf = _safe_div(o, op, "ICF(N)")
    return ICFResult("N", npv * icf, icf, npv, "classic", "N/H = N+ * (O/O+)", note="Applied classical nitrogen ICF from Kingsburgh & Barlow (1994, Appendix A).", inputs=vals)


def calc_ne_abundance(
    ne_plusplus: float | None = None,
    ne_4plus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical neon abundance from Kingsburgh & Barlow Appendix A.

    If Ne++ and Ne4+ are observed, KB94 Eq. (A27) uses
    ``Ne/H = 1.5 * (Ne++ + Ne4+)``.  If only Ne++ is available, Eqs.
    (A28)-(A29) use ``Ne/H = Ne++ * (O/O++)``.
    """

    scheme_norm = _scheme_name(scheme)
    vals = _normalize_ions(ions, ne_plusplus=ne_plusplus, ne_4plus=ne_4plus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    if scheme_norm == "dms14":
        return _calc_dms14_element("Ne", vals)
    nepp = _need(vals, "nepp", "Ne++")
    ne4p = vals.get("ne4p", 0.0)
    if ne4p > 0.0:
        observed = nepp + ne4p
        icf = 1.5
        note = "Applied KB94 Appendix A Eq. (A27): Ne/H = 1.5 * (Ne++ + Ne4+)."
        return ICFResult("Ne", observed * icf, icf, observed, "classic", "Ne/H = 1.5 * (Ne++ + Ne4+)", note=note, inputs=vals)
    opp = _need(vals, "opp", "O++")
    o = calc_o_abundance(ions=vals, scheme=scheme).value
    icf = _safe_div(o, opp, "ICF(Ne)")
    return ICFResult("Ne", nepp * icf, icf, nepp, "classic", "Ne/H = Ne++ * (O/O++)", note="Applied KB94 Appendix A Eqs. (A28)-(A29).", inputs=vals)



def _infer_s_plusplus_from_s_plus(vals: Mapping[str, float]) -> tuple[float, str]:
    """Infer S++ from S+ when only S+ is observed.

    Kingsburgh & Barlow (1994, Appendix A, Eq. A10) give
    S++ = S+ * [4.677 + (O++/O+)**0.433] for the case where only S+ is
    measured.  This helper returns the inferred S++ and a note string.
    """

    sp = _need(vals, "sp", "S+")
    op = _need(vals, "op", "O+")
    opp = _need(vals, "opp", "O++")
    ratio = _safe_div(opp, op, "O++/O+")
    spp = sp * (4.677 + ratio ** 0.433)
    note = "Inferred S++ from S+ using Kingsburgh & Barlow (1994) Appendix A Eq. A10: S++ = S+ * [4.677 + (O++/O+)^0.433]."
    return spp, note

def calc_s_abundance(
    s_plus: float | None = None,
    s_plusplus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical sulphur abundance.

    Kingsburgh & Barlow (1994, Appendix A) use
    ``S/H = (S+ + S++) * [1 - (1 - O+/O)^3]^(-1/3)``.  If only S+ is
    supplied, S++ is first estimated using their Appendix A Eq. A10.
    """

    scheme_norm = _scheme_name(scheme)
    vals = _normalize_ions(ions, s_plus=s_plus, s_plusplus=s_plusplus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    if scheme_norm == "dms14":
        return _calc_dms14_element("S", vals)
    sp = _need(vals, "sp", "S+")
    note = "Applied classical sulphur ICF from Kingsburgh & Barlow (1994, Appendix A)."
    if vals.get("spp", 0.0) > 0.0:
        spp = vals["spp"]
    else:
        spp, infer_note = _infer_s_plusplus_from_s_plus(vals)
        vals = dict(vals)
        vals["spp"] = spp
        note = infer_note + " " + note
    op = _need(vals, "op", "O+")
    o = calc_o_abundance(ions=vals, scheme=scheme).value
    frac = _safe_div(op, o, "O+/O")
    denom = 1.0 - (1.0 - frac) ** 3
    if denom <= 0:
        raise ZeroDivisionError("Cannot compute ICF(S); O+/O gives zero denominator.")
    icf = denom ** (-1.0 / 3.0)
    obs = sp + spp
    return ICFResult("S", obs * icf, icf, obs, "classic", "S/H = (S+ + S++) * [1 - (1 - O+/O)^3]^(-1/3)", note, inputs=vals)

def calc_ar_abundance(
    ar_plusplus: float | None = None,
    ar_3plus: float | None = None,
    ar_4plus: float | None = None,
    n_plus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    ne_plusplus: float | None = None,
    ne_4plus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical argon abundance from Kingsburgh & Barlow Appendix A.

    Supported cases are: Eqs. (A30)-(A31) for Ar++ + Ar3+ + Ar4+;
    Eqs. (A32)-(A33) for only Ar++; and Eqs. (A34)-(A35) for the rare
    case where only Ar3+ is observed and Ne/Ne++ can be used.
    """

    scheme_norm = _scheme_name(scheme)
    vals = _normalize_ions(
        ions,
        ar_plusplus=ar_plusplus,
        ar_3plus=ar_3plus,
        ar_4plus=ar_4plus,
        n_plus=n_plus,
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        ne_plusplus=ne_plusplus,
        ne_4plus=ne_4plus,
    )
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    if scheme_norm == "dms14":
        return _calc_dms14_element("Ar", vals)
    arpp = vals.get("arpp", 0.0)
    arppp = vals.get("arppp", 0.0)
    ar4p = vals.get("ar4p", 0.0)

    if arpp <= 0.0 and ar4p <= 0.0 and arppp > 0.0:
        ne_total = calc_ne_abundance(ions=vals, scheme=scheme).value
        nepp = _need(vals, "nepp", "Ne++")
        icf = _safe_div(ne_total, nepp, "ICF(Ar) = Ne/Ne++")
        note = "Only Ar3+ was supplied; applied KB94 Appendix A Eqs. (A34)-(A35), ICF(Ar) = Ne/Ne++."
        return ICFResult("Ar", arppp * icf, icf, arppp, "classic", "Ar/H = Ar3+ * (Ne/Ne++)", note, inputs=vals)

    if arpp <= 0.0:
        raise KeyError("Missing required ionic abundance 'Ar++' unless the rare only-Ar3+ case is used with Ne++ available.")

    if arppp <= 0.0 and ar4p <= 0.0:
        icf = 1.87
        note = "Only Ar++ was supplied; used KB94 Appendix A Eqs. (A32)-(A33), ICF(Ar++) = 1.87."
        formula = "Ar/H = 1.87 * Ar++"
        observed = arpp
    else:
        observed = arpp + arppp + ar4p
        if "np" in vals:
            n_total = calc_n_abundance(ions=vals, scheme=scheme).value
            frac = _safe_div(vals["np"], n_total, "N+/N")
            note = "Applied KB94 Appendix A Eqs. (A30)-(A31) using N+/N."
        else:
            op = _need(vals, "op", "O+")
            o = calc_o_abundance(ions=vals, scheme=scheme).value
            frac = _safe_div(op, o, "N+/N (via O+/O)")
            note = "Applied KB94 Appendix A Eqs. (A30)-(A31). N+ was not supplied, so N+/N was evaluated through the equivalent classical O+/O relation."
        icf = _safe_div(1.0, 1.0 - frac, "ICF(Ar)")
        formula = "Ar/H = (Ar++ + Ar3+ + Ar4+) / (1 - N+/N)"
    return ICFResult("Ar", observed * icf, icf, observed, "classic", formula, note, inputs=vals)

def calc_cl_abundance(
    cl_plusplus: float | None = None,
    s_plus: float | None = None,
    s_plusplus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical/companion chlorine abundance, ``Cl/H = Cl++ * S/S++``.

    The chlorine prescription follows Liu et al. (2000, MNRAS, 312, 585).  If
    S++ is not supplied but S+ and O+/O++ are available, S++ is estimated with
    the Kingsburgh & Barlow (1994) Eq. A10 relation used for the S-only case.
    """

    scheme_norm = _scheme_name(scheme)
    vals = _normalize_ions(ions, cl_plusplus=cl_plusplus, s_plus=s_plus, s_plusplus=s_plusplus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    if scheme_norm == "dms14":
        return _calc_dms14_element("Cl", vals)
    clpp = _need(vals, "clpp", "Cl++")
    note = "Applied Cl/H = Cl++ * (S/S++) from Liu et al. (2000, MNRAS, 312, 585)."
    if vals.get("spp", 0.0) > 0.0:
        spp = vals["spp"]
    else:
        spp, infer_note = _infer_s_plusplus_from_s_plus(vals)
        vals = dict(vals)
        vals["spp"] = spp
        note = infer_note + " " + note
    s_total = calc_s_abundance(ions=vals, scheme=scheme).value
    icf = _safe_div(s_total, spp, "ICF(Cl)")
    return ICFResult("Cl", clpp * icf, icf, clpp, "classic", "Cl/H = Cl++ * (S/S++)", note=note, inputs=vals)

def calc_fe_abundance(
    fe_plusplus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical/ITL94 iron abundance from Fe++.

    This implements the Fe ICF used in Danehkar (2021) Appendix A Eq. (A14),
    following Izotov, Thuan & Lipovetsky (1994),

    ``Fe/H = (Fe++/H+) * [1.25 * (O/O+)]``.

    The oxygen abundance in ``O/O+`` is evaluated with the classical optical
    oxygen ICF from the supplied O+ and O++ abundances, including the usual
    He++ correction when helium ions are provided.  Delgado-Inglada et al.
    (2014) do not provide a DMS14 Fe ICF, so ``scheme='DMS14'`` raises
    ``ValueError`` for Fe.
    """

    scheme_norm = _scheme_name(scheme)
    if scheme_norm == "dms14":
        raise ValueError("DMS14 does not define a Fe ICF; use scheme='classic' or scheme='ITL94'.")
    vals = _normalize_ions(ions, fe_plusplus=fe_plusplus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    fepp = _need(vals, "fepp", "Fe++")
    op = _need(vals, "op", "O+")
    o_total = calc_o_abundance(ions=vals, scheme="classic").value
    icf = 1.25 * _safe_div(o_total, op, "O/O+ for ICF(Fe)")
    formula = "Fe/H = Fe++ * [1.25 * (O/O+)]"
    note = "Applied Izotov, Thuan & Lipovetsky (1994) Fe ICF as quoted in Danehkar (2021) Appendix A Eq. (A14)."
    return ICFResult("Fe", fepp * icf, icf, fepp, "ITL94", formula, note=note, inputs=vals)


def calc_c_abundance(
    c_plus: float | None = None,
    c_plusplus: float | None = None,
    c_3plus: float | None = None,
    c_4plus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    he_plus: float | None = None,
    he_plusplus: float | None = None,
    n_plus: float | None = None,
    n_plusplus: float | None = None,
    n_3plus: float | None = None,
    n_4plus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical carbon abundance from Kingsburgh & Barlow Appendix A.

    The helper selects among the common Appendix A cases using the supplied
    ions: observed C+ + C++ + C3+ when all lower stages are present; O/O++
    corrections when C+ is missing; He++ or N4+ corrections for high-excitation
    cases; and the optical-only fallback Eq. (A25) when only optical carbon
    stages are available.
    """

    scheme_norm = _scheme_name(scheme)
    vals = _normalize_ions(
        ions,
        c_plus=c_plus,
        c_plusplus=c_plusplus,
        c_3plus=c_3plus,
        c_4plus=c_4plus,
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
        n_plus=n_plus,
        n_plusplus=n_plusplus,
        n_3plus=n_3plus,
        n_4plus=n_4plus,
    )
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    if scheme_norm == "dms14":
        return _calc_dms14_element("C", vals)
    cpp = _need(vals, "cpp", "C++")
    cp = vals.get("cp", 0.0)
    cppp = vals.get("cppp", 0.0)
    c4p = vals.get("c4p", 0.0)

    if c4p > 0.0:
        observed = cp + cpp + cppp + c4p
        note = "C4+ was supplied; used the sum of observed carbon stages."
        return ICFResult("C", observed, 1.0, observed, "classic", "C/H = C+ + C++ + C3+ + C4+", note, inputs=vals)

    observed = cp + cpp + cppp if (cp > 0.0 or cppp > 0.0) else cpp

    # N4+-based high-excitation corrections, KB94 Eqs. (A16)-(A19) or (A22)-(A24).
    if vals.get("n4p", 0.0) > 0.0:
        nsum = vals.get("np", 0.0) + vals.get("npp", 0.0) + vals.get("n3p", 0.0) + vals.get("n4p", 0.0)
        f_n4 = _safe_div(vals["n4p"], nsum, "f(N4+)")
        if cp > 0.0:
            icf_low = _safe_div(1.0, 1.0 - 2.7 * f_n4, "ICF(C) low-excitation N4 correction") if 1.0 - 2.7 * f_n4 > 0 else math.inf
            if icf_low < 5.0:
                note = "Applied KB94 Appendix A Eq. (A16): ICF(C)=1/[1-2.7 f(N4+)]."
                return ICFResult("C", observed * icf_low, icf_low, observed, "classic", "C/H = (C+ + C++ + C3+) / (1 - 2.7 f(N4+))", note, inputs=vals)
            icf = _safe_div(nsum, vals.get("np", 0.0) + vals.get("npp", 0.0) + vals.get("n3p", 0.0), "ICF(C) high-excitation N balance")
            note = "Applied KB94 Appendix A Eqs. (A17)-(A19): f(N4+)=f(C4+) high-excitation correction."
            return ICFResult("C", observed * icf, icf, observed, "classic", "C/H = (C+ + C++ + C3+) * (N+ + N++ + N3+ + N4+) / (N+ + N++ + N3+)", note, inputs=vals)
        else:
            f_np = _safe_div(vals.get("np", 0.0), nsum, "f(N+)")
            denom = 1.0 - f_np - 2.7 * f_n4
            icf_low = _safe_div(1.0, denom, "ICF(C) low-excitation optical N correction") if denom > 0 else math.inf
            if icf_low < 5.0:
                note = "Applied KB94 Appendix A Eq. (A22): C+ unseen, N-based correction including N4+."
                return ICFResult("C", observed * icf_low, icf_low, observed, "classic", "C/H = (C++ + C3+) / (1 - f(N+) - 2.7 f(N4+))", note, inputs=vals)
            icf = _safe_div(nsum, vals.get("npp", 0.0) + vals.get("n3p", 0.0), "ICF(C) high-excitation optical N balance")
            note = "Applied KB94 Appendix A Eq. (A23)-(A24): high-excitation C+ unseen correction."
            return ICFResult("C", observed * icf, icf, observed, "classic", "C/H = (C++ + C3+) * (N+ + N++ + N3+ + N4+) / (N++ + N3+)", note, inputs=vals)

    # He++ correction when C4+ may be present but N4+ is not, KB94 Eqs. (A20)-(A21).
    if vals.get("hepp", 0.0) > 0.0 and cp > 0.0:
        hep = _need(vals, "hep", "He+")
        icf = ((hep + vals["hepp"]) / hep) ** (1.0 / 3.0)
        note = "Applied KB94 Appendix A Eq. (A20): He++ correction for unobserved C4+."
        return ICFResult("C", observed * icf, icf, observed, "classic", "C/H = (C+ + C++ + C3+) * [(He+ + He++)/He+]^(1/3)", note, inputs=vals)

    opp = _need(vals, "opp", "O++")
    op = vals.get("op", 0.0)
    o = calc_o_abundance(ions=vals, scheme=scheme).value if op > 0.0 else None

    if cp <= 0.0 and cppp > 0.0 and vals.get("hepp", 0.0) > 0.0 and vals.get("hep", 0.0) > 0.0 and o is not None:
        hep = vals["hep"]
        icf = _safe_div(o, opp, "O/O++") * ((hep + vals["hepp"]) / hep) ** (1.0 / 3.0)
        note = "Applied KB94 Appendix A Eqs. (A25)-(A26): optical-only C+ unseen correction."
        return ICFResult("C", observed * icf, icf, observed, "classic", "C/H = (C++ + C3+) * (O/O++) * [(He+ + He++)/He+]^(1/3)", note, inputs=vals)

    if cp <= 0.0 and cppp > 0.0:
        icf = _safe_div(op + opp, opp, "ICF(C)") if op > 0.0 else 1.0
        note = "Applied KB94 Appendix A Eqs. (A11)-(A12): C+ unseen, C++ and C3+ observed."
        return ICFResult("C", observed * icf, icf, observed, "classic", "C/H = (C++ + C3+) * (O+ + O++)/O++", note, inputs=vals)

    if cp <= 0.0:
        if o is None:
            raise KeyError("O+ is required for the classical C++ only ICF unless a more complete carbon ion set is supplied.")
        icf = _safe_div(o, opp, "ICF(C)")
        note = "Applied KB94 Appendix A Eqs. (A13)-(A14): only C++ observed."
        return ICFResult("C", cpp * icf, icf, cpp, "classic", "C/H = C++ * (O/O++)", note=note, inputs=vals)

    # C+, C++ and optionally C3+ are observed and no high-ionization correction is requested.
    note = "Used observed C+ + C++ + C3+ sum; no C4+ correction was supplied (KB94 Appendix A carbon discussion)."
    return ICFResult("C", observed, 1.0, observed, "classic", "C/H = C+ + C++ + C3+", note, inputs=vals)



def _merge_cel_ions(vals: dict[str, float], cel_ions: Mapping[str, Any] | None) -> dict[str, float]:
    """Merge CEL ionic abundances into a normalized ion dictionary."""

    out = dict(vals)
    if cel_ions:
        out.update(_normalize_ions(cel_ions))
    return out


def calc_c_orl_abundance(
    c_plusplus: float | None = None,
    c_3plus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    cel_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical/Wang--Liu ORL carbon abundance.

    Implements the ORL carbon ICFs summarized by Wang & Liu (2007) and used in
    Danehkar (2021) Appendix A.  If only C++ is measured,

    ``C/H(ORL) = (C++/H+) * (O/O++)_CEL``.

    If C++ and C3+ are measured,

    ``C/H(ORL) = (C++/H+ + C3+/H+) * ((O+ + O++)/O++)_CEL``.

    Parameters
    ----------
    cel_ions:
        Optional separate CEL ionic abundances used for the oxygen ionization
        correction.  If omitted, the oxygen ions in ``ions`` are used.
    """

    scheme_norm = _scheme_name(scheme)
    vals = _normalize_ions(ions, c_plusplus=c_plusplus, c_3plus=c_3plus, o_plus=o_plus, o_plusplus=o_plusplus)
    vals = _merge_cel_ions(vals, cel_ions)
    if scheme_norm == "dms14":
        return _calc_dms14_element("C", vals)
    cpp = _need(vals, "cpp", "C++")
    cppp = vals.get("cppp", 0.0)
    op = vals.get("op", 0.0)
    opp = _need(vals, "opp", "O++ (CEL)")
    if cppp > 0.0:
        observed = cpp + cppp
        icf = _safe_div(op + opp, opp, "ICF(C ORL)")
        formula = "C/H(ORL) = (C++ + C3+) * ((O+ + O++)/O++)_CEL"
        note = "Applied Wang & Liu (2007) / Danehkar (2021) Appendix A Eq. (A2) for ORL C++ + C3+."
    else:
        observed = cpp
        o_total = vals.get("o_total_cel", 0.0)
        if o_total <= 0.0:
            # Use the classical CEL oxygen total if helium is supplied, otherwise
            # the observed O+ + O++ sum.  This keeps the helper usable for the
            # Wang & Liu (2007) table form where only O+ and O++ are tabulated.
            try:
                o_total = calc_o_abundance(ions=vals, scheme=scheme).value
            except Exception:
                o_total = op + opp
        icf = _safe_div(o_total, opp, "ICF(C ORL)")
        formula = "C/H(ORL) = C++ * (O/O++)_CEL"
        note = "Applied Wang & Liu (2007) / Danehkar (2021) Appendix A Eq. (A1) for ORL C++ only."
    return ICFResult("C", observed * icf, icf, observed, "classic", formula, note=note, inputs=vals)


def calc_n_orl_abundance(
    n_plusplus: float | None = None,
    n_3plus: float | None = None,
    n_plus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    cel_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical/Wang--Liu ORL nitrogen abundance.

    If only N++ is measured, the helper uses

    ``N/H(ORL) = (N++/H+) * (O/O++)_CEL``.

    If N++ and N3+ are measured, it uses the Wang & Liu (2007) / Danehkar
    (2021) correction for unobserved N+,

    ``N/H(ORL) = (N++ + N3+) * [1 - (O+/O)_CEL]^-1``.

    When a CEL N+ abundance is supplied, the equivalent Table 13 form
    ``(1 + N+/N++_CEL) * (N++ + N3+)`` is used for the ICF.
    """

    _scheme_name(scheme)
    vals = _normalize_ions(ions, n_plusplus=n_plusplus, n_3plus=n_3plus, n_plus=n_plus, o_plus=o_plus, o_plusplus=o_plusplus)
    vals = _merge_cel_ions(vals, cel_ions)
    npp = _need(vals, "npp", "N++")
    n3p = vals.get("n3p", 0.0)
    op = vals.get("op", 0.0)
    opp = _need(vals, "opp", "O++ (CEL)")

    if n3p > 0.0:
        observed = npp + n3p
        if vals.get("np", 0.0) > 0.0:
            icf = 1.0 + _safe_div(vals["np"], npp, "N+/N++")
            formula = "N/H(ORL) = (N++ + N3+) * (1 + (N+/N++)_CEL)"
            note = "Applied Wang & Liu (2007) Table 13 f2 = (N+/N++)_CEL form for ORL N++ + N3+."
        else:
            o_total = vals.get("o_total_cel", 0.0)
            if o_total <= 0.0:
                try:
                    o_total = calc_o_abundance(ions=vals, scheme=scheme).value
                except Exception:
                    o_total = op + opp
            frac = _safe_div(op, o_total, "O+/O")
            icf = _safe_div(1.0, 1.0 - frac, "ICF(N ORL)")
            formula = "N/H(ORL) = (N++ + N3+) * [1 - (O+/O)_CEL]^-1"
            note = "Applied Wang & Liu (2007) / Danehkar (2021) Appendix A Eq. (A4) for ORL N++ + N3+."
    else:
        observed = npp
        o_total = vals.get("o_total_cel", 0.0)
        if o_total <= 0.0:
            try:
                o_total = calc_o_abundance(ions=vals, scheme=scheme).value
            except Exception:
                o_total = op + opp
        icf = _safe_div(o_total, opp, "ICF(N ORL)")
        formula = "N/H(ORL) = N++ * (O/O++)_CEL"
        note = "Applied Wang & Liu (2007) / Danehkar (2021) Appendix A Eq. (A3) for ORL N++ only."
    return ICFResult("N", observed * icf, icf, observed, "classic", formula, note=note, inputs=vals)


def calc_o_orl_abundance(
    o_plusplus: float | None = None,
    o_plus_cel: float | None = None,
    o_plusplus_cel: float | None = None,
    he_plus: float | None = None,
    he_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    cel_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical/Wesson--Wang--Liu ORL oxygen abundance.

    Implements the ORL oxygen formula used by Wesson et al. (2005),
    Wang & Liu (2007), and Danehkar (2021) Appendix A:

    ``O/H(ORL) = (O++/H+)_ORL * (He/He+)^(2/3) * [1 + (O+/O++)_CEL]``.
    """

    _scheme_name(scheme)
    vals = _normalize_ions(
        ions,
        o_plusplus=o_plusplus,
        o_plus_cel=o_plus_cel,
        o_plusplus_cel=o_plusplus_cel,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
    )
    # Explicit *_cel keyword names are not normalized by _norm_key; add them.
    if o_plus_cel is not None:
        vals["op_cel"] = _finite_float(o_plus_cel, "o_plus_cel")
    if o_plusplus_cel is not None:
        vals["opp_cel"] = _finite_float(o_plusplus_cel, "o_plusplus_cel")
    if cel_ions:
        cvals = _normalize_ions(cel_ions)
        if "op" in cvals:
            vals["op_cel"] = cvals["op"]
        if "opp" in cvals:
            vals["opp_cel"] = cvals["opp"]
        vals.update({k: v for k, v in cvals.items() if k not in {"op", "opp"}})

    opp_orl = _need(vals, "opp", "O++ (ORL)")
    op_cel = vals.get("op_cel", vals.get("op", 0.0))
    opp_cel = vals.get("opp_cel", vals.get("opp", 0.0))
    if opp_cel <= 0.0:
        raise KeyError("Missing required CEL O++ abundance for O+/O++ correction.")
    hep = vals.get("hep", 0.0)
    hepp = vals.get("hepp", 0.0)
    he_factor = 1.0
    if hepp > 0.0:
        if hep <= 0.0:
            raise KeyError("He+ is required when He++ is supplied for the ORL O ICF.")
        he_factor = ((hep + hepp) / hep) ** (2.0 / 3.0)
    ion_factor = 1.0 + _safe_div(op_cel, opp_cel, "O+/O++ (CEL)")
    icf = he_factor * ion_factor
    formula = "O/H(ORL) = O++(ORL) * (He/He+)^(2/3) * [1 + (O+/O++)_CEL]"
    note = "Applied Wesson et al. (2005) / Wang & Liu (2007) / Danehkar (2021) Appendix A Eq. (A5)."
    return ICFResult("O", opp_orl * icf, icf, opp_orl, "classic", formula, note=note, inputs=vals)


def list_classical_icf_formulas() -> list[dict[str, str]]:
    """Return metadata for the documented classical CEL/RL ICF formulas."""

    return [
        {"element": "He", "lines": "RLs", "ions": "He+, He++", "formula": "He/H = He+ + He++", "source": "KB94 / Danehkar 2021 App. A"},
        {"element": "C", "lines": "ORLs/CELs", "ions": "C++", "formula": "C/H = C++ * (O/O++)_CEL", "source": "WL07; Danehkar 2021 A1; Wang & Liu 2007 Table 13"},
        {"element": "C", "lines": "ORLs/CELs", "ions": "C++, C3+", "formula": "C/H = (C++ + C3+) * ((O+ + O++)/O++)_CEL", "source": "WL07; Danehkar 2021 A2; Wang & Liu 2007 Table 13"},
        {"element": "N", "lines": "CELs", "ions": "N+", "formula": "N/H = N+ * (O/O+)_CEL", "source": "KB94; Danehkar 2021 A7; Wang & Liu 2007 Table 13"},
        {"element": "N", "lines": "ORLs", "ions": "N++", "formula": "N/H = N++ * (O/O++)_CEL", "source": "WL07; Danehkar 2021 A3; Wang & Liu 2007 Table 13"},
        {"element": "N", "lines": "ORLs", "ions": "N++, N3+", "formula": "N/H = (N++ + N3+) * [1 - (O+/O)_CEL]^-1", "source": "WL07; Danehkar 2021 A4; Wang & Liu 2007 Table 13"},
        {"element": "O", "lines": "CELs", "ions": "O+, O++", "formula": "O/H = (O+ + O++) * (He/He+)^(2/3)", "source": "KB94; Danehkar 2021 A6; Wang & Liu 2007 Table 13"},
        {"element": "O", "lines": "ORLs", "ions": "O++", "formula": "O/H = O++(ORL) * (He/He+)^(2/3) * [1 + (O+/O++)_CEL]", "source": "Wesson 2005; WL07; Danehkar 2021 A5"},
        {"element": "Ne", "lines": "CELs/ORLs", "ions": "Ne++", "formula": "Ne/H = Ne++ * (O/O++)", "source": "KB94 / Danehkar 2021 A8 / Wang & Liu 2007 Table 13"},
        {"element": "S", "lines": "CELs", "ions": "S+, S++", "formula": "S/H = (S+ + S++) * [1 - (1 - O+/O)^3]^(-1/3)", "source": "KB94 / Danehkar 2021 A9"},
        {"element": "S", "lines": "CELs", "ions": "S+ only", "formula": "Infer S++ = S+ * [4.677 + (O++/O+)^0.433], then apply S ICF", "source": "KB94 / Danehkar 2021 A10"},
        {"element": "Ar", "lines": "CELs", "ions": "Ar++, Ar3+, Ar4+", "formula": "Ar/H = (Ar++ + Ar3+ + Ar4+) * [1 - (N+/N)_CEL]^-1", "source": "KB94 / Danehkar 2021 A11 / Wang & Liu 2007 Table 13"},
        {"element": "Ar", "lines": "CELs", "ions": "Ar++", "formula": "Ar/H = 1.87 * Ar++", "source": "KB94"},
        {"element": "Cl", "lines": "CELs", "ions": "Cl++", "formula": "Cl/H = Cl++ * (S/S++)_CEL", "source": "Liu et al. 2000; Wang & Liu 2007 Table 13"},
    ]


def calc_element_abundance(
    element: str,
    ions: Mapping[str, Any],
    *,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
    icf_result: Any | None = None,
) -> ICFResult:
    """Calculate a total elemental abundance from ionic abundances.

    Parameters
    ----------
    element:
        Element symbol or ratio name.  Supported symbols are ``He``, ``O``,
        ``N``, ``Ne``, ``S``, ``Ar``, ``Cl``, ``C``, and explicit ``C_ORL``/``N_ORL``/``O_ORL`` helpers.  Supported ratios are
        ``N/O``, ``Ne/O``, and ``C/O``.
    ions:
        Mapping of ionic abundances relative to H+.  Keys may use spectroscopic
        ion names such as ``"o_ii"``/``"o_iii"`` or explicit forms such as
        ``"O+"``/``"O++"``.
    he_ions:
        Optional separate mapping for helium ions.
    scheme:
        Use ``"classic"``/``"KB94"`` for the classical prescriptions,
        ``"DMS14"`` for Delgado-Inglada et al. (2014), or ``"pie"``
        to apply a precomputed global PIE ICF result.
    icf_result:
        Required when ``scheme="pie"``.  Pass the object returned by
        ``icf.calc_icfs(..., scheme="pie")``; this function never reruns the
        PIE solver internally.
    """

    scheme_norm = _scheme_name(scheme)
    name = str(element).strip().lower().replace(" ", "")
    vals = _normalize_ions(ions)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    if scheme_norm == "pie":
        return _pie_result_abundance(element, vals, icf_result)
    if scheme_norm == "dms14" and name in {"fe", "iron"}:
        return calc_fe_abundance(ions=vals, scheme=scheme)
    if scheme_norm == "dms14":
        return _calc_dms14_element(element, vals)
    if name in {"he", "helium"}:
        return calc_he_abundance(ions=vals, scheme=scheme)
    if name in {"o", "oxygen"}:
        return calc_o_abundance(ions=vals, scheme=scheme)
    if name in {"n", "nitrogen"}:
        return calc_n_abundance(ions=vals, scheme=scheme)
    if name in {"ne", "neon"}:
        return calc_ne_abundance(ions=vals, scheme=scheme)
    if name in {"s", "sulfur", "sulphur"}:
        return calc_s_abundance(ions=vals, scheme=scheme)
    if name in {"ar", "argon"}:
        return calc_ar_abundance(ions=vals, scheme=scheme)
    if name in {"cl", "chlorine"}:
        return calc_cl_abundance(ions=vals, scheme=scheme)
    if name in {"fe", "iron"}:
        return calc_fe_abundance(ions=vals, scheme=scheme)
    if name in {"c", "carbon"}:
        return calc_c_abundance(ions=vals, scheme=scheme)
    if name in {"c_orl", "corl", "c/horl", "carbon_orl"}:
        return calc_c_orl_abundance(ions=vals, scheme=scheme)
    if name in {"n_orl", "norl", "n/horl", "nitrogen_orl"}:
        return calc_n_orl_abundance(ions=vals, scheme=scheme)
    if name in {"o_orl", "oorl", "o/horl", "oxygen_orl"}:
        return calc_o_orl_abundance(ions=vals, scheme=scheme)
    if name in {"n/o", "no"}:
        return calc_n_over_o(ions=vals)
    if name in {"ne/o", "neo"}:
        return calc_ne_over_o(ions=vals)
    if name in {"c/o", "co"}:
        return calc_c_over_o(ions=vals)
    raise ValueError(f"Unsupported element or ratio {element!r} for the selected ICF helper.")


def calc_total_abundances(
    ions: Mapping[str, Any],
    *,
    he_ions: Mapping[str, Any] | None = None,
    elements: list[str] | tuple[str, ...] = ("He", "O", "N", "Ne", "S", "Ar", "Cl", "C", "Fe"),
    scheme: str = "classic",
    icf_result: Any | None = None,
    skip_missing: bool = True,
) -> dict[str, ICFResult]:
    """Calculate several elemental abundances at once.

    For ``scheme="pie"``, pass ``icf_result`` from a single global
    ``icf.calc_icfs(..., scheme="pie")`` call.
    """

    out: dict[str, ICFResult] = {}
    for elem in elements:
        try:
            out[elem] = calc_element_abundance(elem, ions, he_ions=he_ions, scheme=scheme, icf_result=icf_result)
        except (KeyError, ZeroDivisionError, ValueError):
            if not skip_missing:
                raise
    return out


@dataclass
class ICFMCResult:
    """Monte Carlo result for ADF, ICF, and total elemental abundances.

    The samples are propagated with NumPy from already-derived ionic-abundance
    Monte Carlo samples, such as the ``samples`` arrays stored in
    :class:`chianti_tools.diagnostics.DiagnosticResult` objects returned by the
    CEL and recombination-line abundance examples.  No C++/Fortran backend is
    used here because ADFs, ICFs, and total elemental abundances are algebraic
    combinations of ionic abundances.
    """

    element: str
    value: float
    err_minus: float
    err_plus: float
    samples: np.ndarray | None = None
    icf: float | None = None
    observed: float | None = None
    icf_samples: np.ndarray | None = None
    observed_samples: np.ndarray | None = None
    scheme: str = "classic"
    formula: str = ""
    note: str = ""
    warning: str = ""
    inputs: Mapping[str, Any] | None = None

    def __float__(self) -> float:  # pragma: no cover - convenience only
        return float(self.value)

    def as_dict(self) -> dict[str, Any]:
        return {
            "element": self.element,
            "value": self.value,
            "err_minus": self.err_minus,
            "err_plus": self.err_plus,
            "samples": self.samples,
            "icf": self.icf,
            "observed": self.observed,
            "icf_samples": self.icf_samples,
            "observed_samples": self.observed_samples,
            "scheme": self.scheme,
            "formula": self.formula,
            "note": self.note,
            "warning": self.warning,
            "inputs": dict(self.inputs or {}),
        }


def _mc_percentiles(samples: np.ndarray, ci: float = 68.0) -> tuple[float, float, float]:
    arr = np.asarray(samples, dtype=float)
    finite = arr[np.isfinite(arr)]
    if finite.size == 0:
        return float("nan"), float("nan"), float("nan")
    lo = 0.5 * (100.0 - float(ci))
    hi = 100.0 - lo
    qlo, q50, qhi = np.percentile(finite, [lo, 50.0, hi])
    return float(q50), float(q50 - qlo), float(qhi - q50)


def _icfvalue_number(value: Any) -> float:
    """Return a scalar from an ICF-like value object."""

    if hasattr(value, "value") and getattr(value, "value") is not None:
        return float(getattr(value, "value"))
    if hasattr(value, "median") and getattr(value, "median") is not None:
        return float(getattr(value, "median"))
    return float(value)


def _canonical_abundance_element(element: str) -> str:
    """Return canonical element key used by PIE ICF result dictionaries."""
    name = str(element).strip().lower().replace(" ", "")
    aliases = {
        "he": "He", "helium": "He",
        "o": "O", "oxygen": "O",
        "n": "N", "nitrogen": "N",
        "ne": "Ne", "neon": "Ne",
        "s": "S", "sulfur": "S", "sulphur": "S",
        "cl": "Cl", "chlorine": "Cl",
        "ar": "Ar", "argon": "Ar",
        "c": "C", "carbon": "C", "c_orl": "C", "corl": "C", "c/horl": "C", "carbon_orl": "C",
        "fe": "Fe", "iron": "Fe",
    }
    if name in aliases:
        return aliases[name]
    raise ValueError(f"Unsupported element {element!r} for PIE ICF application.")


def _pie_observed_ion_sum(element: str, vals: Mapping[str, float]) -> tuple[float, str]:
    """Observed ionic sum convention paired with the default PIE ICFs."""
    elem = _canonical_abundance_element(element)
    if elem == "He":
        observed = vals.get("hep", 0.0) + vals.get("hepp", 0.0)
        if observed <= 0.0:
            raise KeyError("Missing He+ and/or He++ ionic abundance.")
        return observed, "He+ + He++"
    if elem == "O":
        return _need(vals, "op", "O+") + _need(vals, "opp", "O++"), "O+ + O++"
    if elem == "N":
        return _need(vals, "np", "N+"), "N+"
    if elem == "Ne":
        return _need(vals, "nepp", "Ne++"), "Ne++"
    if elem == "S":
        sp = _need(vals, "sp", "S+")
        spp = vals.get("spp", 0.0)
        if spp <= 0.0:
            raise KeyError("Missing S++ ionic abundance for the default PIE S observed-ion convention S+ + S++.")
        return sp + spp, "S+ + S++"
    if elem == "Cl":
        clpp = _need(vals, "clpp", "Cl++")
        return clpp + vals.get("clppp", 0.0), "Cl++ + Cl3+"
    if elem == "Ar":
        arpp = _need(vals, "arpp", "Ar++")
        return arpp + vals.get("arppp", 0.0), "Ar++ + Ar3+"
    if elem == "C":
        return _need(vals, "cpp", "C++"), "C++"
    if elem == "Fe":
        return _need(vals, "fepp", "Fe++"), "Fe++"
    raise ValueError(f"Unsupported element {element!r} for PIE ICF application.")


def _pie_icf_scalar(icf_result: Any, element: str) -> float:
    """Extract a scalar ICF for one element from a PIE/public ICF result."""
    if icf_result is None:
        raise ValueError("icf_result is required when scheme='pie'; run icf.calc_icfs(..., scheme='pie') once and reuse the result.")
    elem = _canonical_abundance_element(element)
    icf_map = getattr(icf_result, "icf", None)
    if icf_map is None and isinstance(icf_result, Mapping):
        icf_map = icf_result.get("icf")
    if not isinstance(icf_map, Mapping) or elem not in icf_map:
        raise KeyError(f"PIE icf_result does not contain an ICF for {elem!r}.")
    return _icfvalue_number(icf_map[elem])


def _pie_icf_sample_array(icf_result: Any, element: str, n: int | None = None) -> np.ndarray | None:
    """Return precomputed PIE ICF samples for one element, if available."""
    if icf_result is None:
        raise ValueError("icf_result is required when scheme='pie'.")
    elem = _canonical_abundance_element(element)
    samples = getattr(icf_result, "samples", None)
    if samples is None and isinstance(icf_result, Mapping):
        samples = icf_result.get("samples")
    if not samples:
        return None
    vals: list[float] = []
    key1 = f"icf_{elem}"
    key2 = f"ICF_{elem}"
    for row in samples:
        if not isinstance(row, Mapping):
            continue
        if key1 in row:
            vals.append(float(row[key1]))
        elif key2 in row:
            vals.append(float(row[key2]))
    if not vals:
        return None
    arr = np.asarray(vals, dtype=float)
    if n is not None and arr.size != int(n):
        raise ValueError(f"PIE ICF samples for {elem} have length {arr.size}, but ionic-abundance samples have length {n}.")
    return arr


def _pie_result_abundance(
    element: str,
    vals: Mapping[str, float],
    icf_result: Any,
) -> ICFResult:
    """Apply a precomputed PIE ICF result to an ionic abundance mapping."""
    elem = _canonical_abundance_element(element)
    observed, observed_label = _pie_observed_ion_sum(elem, vals)
    if elem == "He":
        icf = 1.0
        formula = "He/H = He+ + He++"
        note = "Helium is returned as the observed ionic sum; no PIE ICF is applied."
    else:
        icf = _pie_icf_scalar(icf_result, elem)
        formula = f"{elem}/H = ({observed_label}) * ICF_PIE({elem})"
        note = "Applied a precomputed global PIE ICF. Run icf.calc_icfs(..., scheme='pie') once and reuse icf_result for multiple elements."
    return ICFResult(elem, observed * icf, icf, observed, "pie", formula, note=note, inputs=vals)


def _base_ohhe_ions(
    *,
    o_plus: float,
    o_plusplus: float,
    he_plus: float | None = None,
    he_plusplus: float | None = None,
    s_plus: float | None = None,
    s_plusplus: float | None = None,
    extra_ions: Mapping[str, Any] | None = None,
) -> dict[str, float]:
    vals = _normalize_ions(
        extra_ions,
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
        s_plus=s_plus,
        s_plusplus=s_plusplus,
    )
    _need(vals, "op", "O+")
    _need(vals, "opp", "O++")
    return vals


def _template_ions_for_icf(element: str, vals: Mapping[str, float], scheme: str) -> dict[str, float]:
    """Add unit observed ions needed to evaluate an ICF factor.

    The high-level ``calc_icfs`` function reports correction factors rather
    than elemental abundances.  When the requested ICF formula is defined as
    ``X/H = observed(X_i) * ICF(X)``, a unit placeholder for the observed ion(s)
    is sufficient because the placeholder cancels out of ``value/observed``.
    User-supplied ionic abundances in ``vals`` always take precedence.
    """

    out = dict(vals)
    elem = str(element).strip().lower().replace(" ", "")
    scheme_norm = _calc_icfs_scheme_name(scheme)

    if elem in {"he", "helium"}:
        out.setdefault("hep", 1.0)
        out.setdefault("hepp", 0.0)
    elif elem in {"n", "nitrogen", "n/o", "no"}:
        out.setdefault("np", 1.0)
    elif elem in {"ne", "neon", "ne/o", "neo"}:
        out.setdefault("nepp", 1.0)
    elif elem in {"s", "sulfur", "sulphur"}:
        out.setdefault("sp", 1.0)
        out.setdefault("spp", 1.0)
    elif elem in {"ar", "argon"}:
        out.setdefault("arpp", 1.0)
        if scheme_norm == "classic":
            # Select the common KB94 Ar++ + Ar3+ + Ar4+ branch so that the ICF
            # is the O+/O (or equivalent N+/N) correction factor.
            out.setdefault("arppp", 1.0)
            out.setdefault("ar4p", 1.0)
    elif elem in {"cl", "chlorine"}:
        out.setdefault("clpp", 1.0)
        # For the classical/L00 chlorine ICF, do not create artificial sulfur
        # placeholders.  ICF(Cl)=S/S++ is only meaningful when the caller has
        # supplied S+ and S++ (or enough S/O information to infer S++).
    elif elem in {"c", "carbon", "c/o", "co"}:
        out.setdefault("cpp", 1.0)
    elif elem in {"fe", "iron"}:
        out.setdefault("fepp", 1.0)
    return out


def _default_icf_elements_for_scheme(scheme: str) -> tuple[str, ...]:
    scheme_norm = _calc_icfs_scheme_name(scheme)
    if scheme_norm == "pie":
        return ("O", "N", "Ne", "S", "Cl", "Ar")
    if scheme_norm == "dms14":
        return ("He", "O", "N", "Ne", "S", "Cl", "Ar", "C")
    return ("He", "O", "N", "Ne", "S", "Cl", "Ar", "C", "Fe")


def _make_public_icf_result(
    icf_values: dict[str, Any],
    *,
    validity: dict[str, Any] | None = None,
    diagnostics: dict[str, Any] | None = None,
    samples: list[Mapping[str, Any]] | None = None,
    timing: dict[str, Any] | None = None,
):
    from .pie import IcfValue, PieIcfPublicResult, TwoZoneSolution, ValidityInfo

    converted: dict[str, IcfValue] = {}
    for elem, value in icf_values.items():
        if isinstance(value, IcfValue):
            converted[elem] = value
        elif isinstance(value, Mapping) and "median" in value:
            converted[elem] = IcfValue(
                median=float(value.get("median")),
                lower=float(value.get("lower")),
                upper=float(value.get("upper")),
                ci=float(value.get("ci")),
                n=int(value.get("n")),
            )
        else:
            converted[elem] = IcfValue(value=float(value))

    valinfo: dict[str, ValidityInfo] = {}
    for elem, raw in (validity or {}).items():
        if isinstance(raw, ValidityInfo):
            valinfo[elem] = raw
        elif isinstance(raw, Mapping):
            valinfo[elem] = ValidityInfo(
                eligible=bool(raw.get("eligible", True)),
                reason=raw.get("reason"),
                mode=str(raw.get("mode", "algebraic")),
            )
    for elem in converted:
        if elem not in valinfo:
            valinfo[elem] = ValidityInfo(eligible=True, reason=None, mode="algebraic")

    return PieIcfPublicResult(
        icf=converted,
        two_zone=TwoZoneSolution(mode="algebraic_icf"),
        validity=valinfo,
        diagnostics=diagnostics or {},
        samples=samples,
        timing=timing,
    )


def _sample_positive_value(rng: np.random.Generator, value: float, err: Any, nsample: int, distribution: str) -> np.ndarray:
    value = _finite_float(value, "sample value")
    if err is None:
        return np.full(int(nsample), value, dtype=float)
    arr = np.asarray(err, dtype=float)
    if arr.ndim == 0:
        em = ep = float(arr)
    elif arr.size == 2:
        em, ep = abs(float(arr.flat[0])), abs(float(arr.flat[1]))
    else:
        raise ValueError("Errors must be scalars or (err_minus, err_plus) pairs.")
    if em == 0.0 and ep == 0.0:
        return np.full(int(nsample), value, dtype=float)
    if distribution == "uniform":
        lo = max(0.0, value - em)
        hi = max(lo, value + ep)
        return rng.uniform(lo, hi, int(nsample))
    if distribution == "normal":
        sigma = 0.5 * (em + ep)
        draws = rng.normal(value, sigma, int(nsample))
        return np.where(draws > 0.0, draws, np.nan)
    raise ValueError("sample_distribution must be 'normal' or 'uniform'.")


def _algebraic_calc_icfs_deterministic(
    *,
    scheme: str,
    elements: Sequence[str],
    o_plus: float,
    o_plusplus: float,
    he_plus: float | None,
    he_plusplus: float | None,
    s_plus: float | None = None,
    s_plusplus: float | None = None,
    extra_ions: Mapping[str, Any] | None = None,
    skip_missing: bool = True,
):
    vals = _base_ohhe_ions(
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
        s_plus=s_plus,
        s_plusplus=s_plusplus,
        extra_ions=extra_ions,
    )
    icf_values: dict[str, float] = {}
    validity: dict[str, dict[str, Any]] = {}
    diagnostics: dict[str, Any] = {
        "scheme": _calc_icfs_scheme_name(scheme),
        "omega": vals["opp"] / (vals["op"] + vals["opp"]),
        "results": {},
    }
    if vals.get("hep", 0.0) + vals.get("hepp", 0.0) > 0.0:
        diagnostics["upsilon"] = vals.get("hepp", 0.0) / (vals.get("hep", 0.0) + vals.get("hepp", 0.0))

    for elem in elements:
        key = str(elem).strip()
        try:
            sample_vals = _template_ions_for_icf(key, vals, scheme)
            res = calc_element_abundance(key, sample_vals, scheme=scheme)
        except Exception as exc:
            if not skip_missing:
                raise
            canonical = key[0].upper() + key[1:] if key else key
            validity[canonical] = {"eligible": False, "reason": str(exc), "mode": "algebraic"}
            continue
        icf_values[res.element] = float(res.icf)
        validity[res.element] = {"eligible": True, "reason": res.warning or None, "mode": "algebraic"}
        diagnostics["results"][res.element] = res.as_dict()

    return _make_public_icf_result(icf_values, validity=validity, diagnostics=diagnostics)


def _algebraic_calc_icfs_mc_loop(
    *,
    scheme: str,
    elements: Sequence[str],
    o_plus: float,
    o_plusplus: float,
    he_plus: float | None,
    he_plusplus: float | None,
    s_plus: float | None = None,
    s_plusplus: float | None = None,
    o_plus_err: Any = None,
    o_plusplus_err: Any = None,
    he_plus_err: Any = None,
    he_plusplus_err: Any = None,
    s_plus_err: Any = None,
    s_plusplus_err: Any = None,
    extra_ions: Mapping[str, Any] | None = None,
    nsample: int = 5000,
    ci: float = 68.0,
    seed: int = 12345,
    sample_distribution: str = "normal",
    return_samples: bool = False,
    skip_missing: bool = True,
):
    rng = np.random.default_rng(int(seed))
    n = int(nsample)
    arrays: dict[str, np.ndarray] = {
        "o_plus": _sample_positive_value(rng, float(o_plus), o_plus_err, n, sample_distribution),
        "o_plusplus": _sample_positive_value(rng, float(o_plusplus), o_plusplus_err, n, sample_distribution),
    }
    if he_plus is not None:
        arrays["he_plus"] = _sample_positive_value(rng, float(he_plus), he_plus_err, n, sample_distribution)
    if he_plusplus is not None:
        arrays["he_plusplus"] = _sample_positive_value(rng, float(he_plusplus), he_plusplus_err, n, sample_distribution)
    if s_plus is not None:
        arrays["s_plus"] = _sample_positive_value(rng, float(s_plus), s_plus_err, n, sample_distribution)
    if s_plusplus is not None:
        arrays["s_plusplus"] = _sample_positive_value(rng, float(s_plusplus), s_plusplus_err, n, sample_distribution)

    # Extra ionic abundances may be scalar or precomputed sample arrays.
    normalized_extra = _normalize_mc_ions(extra_ions)
    for key, value in normalized_extra.items():
        central, samples = _value_and_samples(value, key)
        if samples is not None:
            if samples.size != n:
                raise ValueError(f"Input {key!r} has {samples.size} samples but expected {n}.")
            arrays[key] = samples.astype(float, copy=False)
        else:
            arrays[key] = np.full(n, central, dtype=float)

    elem_samples: dict[str, np.ndarray] = {str(elem): np.full(n, np.nan, dtype=float) for elem in elements}
    sample_rows: list[Mapping[str, Any]] = []
    failures = 0
    for i in range(n):
        fixed_keys = {"o_plus", "o_plusplus", "he_plus", "he_plusplus", "s_plus", "s_plusplus"}
        extra = {key: float(arr[i]) for key, arr in arrays.items() if key not in fixed_keys}
        try:
            res = _algebraic_calc_icfs_deterministic(
                scheme=scheme,
                elements=elements,
                o_plus=float(arrays["o_plus"][i]),
                o_plusplus=float(arrays["o_plusplus"][i]),
                he_plus=float(arrays["he_plus"][i]) if "he_plus" in arrays else None,
                he_plusplus=float(arrays["he_plusplus"][i]) if "he_plusplus" in arrays else None,
                s_plus=float(arrays["s_plus"][i]) if "s_plus" in arrays else None,
                s_plusplus=float(arrays["s_plusplus"][i]) if "s_plusplus" in arrays else None,
                extra_ions=extra,
                skip_missing=skip_missing,
            )
        except Exception:
            failures += 1
            continue
        row = {"sample": i}
        for elem, val in res.icf.items():
            icf_val = _icfvalue_number(val)
            if elem not in elem_samples:
                elem_samples[elem] = np.full(n, np.nan, dtype=float)
            elem_samples[elem][i] = icf_val
            row[f"icf_{elem}"] = icf_val
        if return_samples:
            sample_rows.append(row)

    from .pie import IcfValue
    out: dict[str, IcfValue] = {}
    validity: dict[str, dict[str, Any]] = {}
    for elem, arr in elem_samples.items():
        if np.all(~np.isfinite(arr)):
            validity[elem] = {"eligible": False, "reason": "No valid MC samples.", "mode": "algebraic_mc"}
            continue
        med, em, ep = _mc_percentiles(arr, ci=ci)
        out[elem] = IcfValue(median=med, lower=med - em, upper=med + ep, ci=float(ci), n=int(np.isfinite(arr).sum()))
        validity[elem] = {"eligible": True, "reason": None, "mode": "algebraic_mc"}

    diagnostics = {
        "scheme": _calc_icfs_scheme_name(scheme),
        "error_method": "mc",
        "sample_distribution": sample_distribution,
        "nsample": n,
        "n_failed": failures,
    }
    return _make_public_icf_result(out, validity=validity, diagnostics=diagnostics, samples=sample_rows if return_samples else None)



def _algebraic_icf_arrays_fast(
    *,
    scheme: str,
    elements: Sequence[str],
    vals: Mapping[str, np.ndarray],
    skip_missing: bool = True,
) -> tuple[dict[str, np.ndarray], dict[str, dict[str, Any]], dict[str, Any]]:
    """Vectorized ICF factors for the common high-level calc_icfs MC path."""

    scheme_norm = _calc_icfs_scheme_name(scheme)
    n = len(next(iter(vals.values()))) if vals else 0
    out: dict[str, np.ndarray] = {}
    validity: dict[str, dict[str, Any]] = {}

    def arr(key: str) -> np.ndarray:
        return np.asarray(vals[key], dtype=float)

    def have(key: str) -> bool:
        return key in vals

    def nan(reason: str) -> np.ndarray:
        return np.full(n, np.nan, dtype=float)

    op = arr("op")
    opp = arr("opp")
    hep = arr("hep") if have("hep") else np.zeros(n, dtype=float)
    hepp = arr("hepp") if have("hepp") else np.zeros(n, dtype=float)

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        osum = op + opp
        omega = opp / osum
        he_sum = hep + hepp
        upsilon = np.where(he_sum > 0.0, hepp / he_sum, 0.0)
        heii_detected = hepp > 0.0

        if scheme_norm == "classic":
            o_icf = np.where((hepp > 0.0) & (hep > 0.0), ((hep + hepp) / hep) ** (2.0 / 3.0), 1.0)
            o_total = osum * o_icf
            op_over_o = op / o_total
            s_denom = 1.0 - (1.0 - op_over_o) ** 3
            s_icf = np.where(s_denom > 0.0, s_denom ** (-1.0 / 3.0), np.nan)

            for raw_elem in elements:
                elem = str(raw_elem).strip()
                key = elem[0].upper() + elem[1:] if elem else elem
                low = elem.lower().replace(" ", "")
                val: np.ndarray | None = None
                reason = None
                if low in {"he", "helium"}:
                    key = "He"; val = np.ones(n, dtype=float)
                elif low in {"o", "oxygen"}:
                    key = "O"; val = o_icf
                elif low in {"n", "nitrogen"}:
                    key = "N"; val = o_total / op
                elif low in {"ne", "neon"}:
                    key = "Ne"; val = o_total / opp
                elif low in {"s", "sulfur", "sulphur"}:
                    key = "S"; val = s_icf
                elif low in {"cl", "chlorine"}:
                    key = "Cl"
                    if have("sp") and have("spp"):
                        sp = arr("sp"); spp = arr("spp")
                        val = ((sp + spp) * s_icf) / spp
                    else:
                        reason = "Classic/L00 Cl ICF requires s_plus and s_plusplus."
                elif low in {"ar", "argon"}:
                    key = "Ar"; val = 1.0 / (1.0 - op_over_o)
                elif low in {"c", "carbon"}:
                    key = "C"; val = o_total / opp
                elif low in {"fe", "iron"}:
                    key = "Fe"; val = 1.25 * o_total / op
                else:
                    reason = f"Unsupported algebraic ICF element {elem!r}."
                if val is None:
                    if not skip_missing:
                        raise KeyError(reason or f"Could not evaluate ICF for {elem!r}.")
                    validity[key] = {"eligible": False, "reason": reason, "mode": "algebraic_mc_vectorized"}
                    continue
                out[key] = np.asarray(val, dtype=float)
                validity[key] = {"eligible": True, "reason": None, "mode": "algebraic_mc_vectorized"}
        elif scheme_norm == "dms14":
            log_o_icf = (0.08 * upsilon + 0.006 * upsilon**2) / (0.34 - 0.27 * upsilon)
            o_icf = np.where(upsilon < 0.95, 10.0 ** log_o_icf, 1.0)
            o_total = osum * o_icf
            upsilon_prime = np.where(~heii_detected, 0.01, np.where(upsilon < 0.015, 0.015, upsilon))
            n_factor_he = 10.0 ** (-0.16 * omega * (1.0 + np.log10(upsilon)))
            n_factor_nohe = 10.0 ** (0.64 * omega)
            n_factor = np.where(heii_detected & (upsilon > 0.0) & (omega < 0.95), n_factor_he, n_factor_nohe)
            ne_factor = omega + ((0.014 / upsilon_prime + 2.0 * upsilon_prime**2.7) ** 3) * (0.7 + 0.2 * omega - 0.8 * omega**2)
            s_log_factor = (-0.02 - 0.03 * omega - 2.31 * omega**2 + 2.19 * omega**3) / (0.69 + 2.09 * omega - 2.69 * omega**2)
            s_factor = 10.0 ** s_log_factor
            cl_factor = (4.1620 - 4.1622 * omega**0.21) ** 0.75
            ar_log_factor = np.where(omega <= 0.5, 0.05 / (0.06 + omega) - 0.07, (0.03 * omega) / (0.4 - 0.3 * omega) - 0.05)
            ar_factor = 10.0 ** ar_log_factor
            c_factor = 0.05 + 2.21 * omega - 2.77 * omega**2 + 1.74 * omega**3

            for raw_elem in elements:
                elem = str(raw_elem).strip()
                key = elem[0].upper() + elem[1:] if elem else elem
                low = elem.lower().replace(" ", "")
                val = None
                reason = None
                if low in {"he", "helium"}:
                    key = "He"; val = np.ones(n, dtype=float)
                elif low in {"o", "oxygen"}:
                    key = "O"; val = o_icf
                elif low in {"n", "nitrogen"}:
                    key = "N"; val = (o_total / op) * n_factor
                elif low in {"ne", "neon"}:
                    key = "Ne"; val = (o_total / opp) * ne_factor
                elif low in {"s", "sulfur", "sulphur"}:
                    key = "S"; val = (o_total / op) * s_factor
                elif low in {"cl", "chlorine"}:
                    key = "Cl"; val = (o_total / op) * cl_factor
                elif low in {"ar", "argon"}:
                    key = "Ar"; val = (o_total / osum) * ar_factor
                elif low in {"c", "carbon"}:
                    key = "C"; val = (o_total / opp) * c_factor
                elif low in {"fe", "iron"}:
                    key = "Fe"; reason = "DMS14 does not define a Fe ICF."
                else:
                    reason = f"Unsupported algebraic ICF element {elem!r}."
                if val is None:
                    if not skip_missing:
                        raise KeyError(reason or f"Could not evaluate ICF for {elem!r}.")
                    validity[key] = {"eligible": False, "reason": reason, "mode": "algebraic_mc_vectorized"}
                    continue
                out[key] = np.asarray(val, dtype=float)
                validity[key] = {"eligible": True, "reason": None, "mode": "algebraic_mc_vectorized"}
        else:
            raise ValueError("Vectorized algebraic MC supports only classic and DMS14.")

    diagnostics = {
        "scheme": scheme_norm,
        "omega_median": float(np.nanmedian(omega)) if n else float("nan"),
        "upsilon_median": float(np.nanmedian(upsilon)) if n else float("nan"),
    }
    return out, validity, diagnostics


def _algebraic_calc_icfs_mc(
    *,
    scheme: str,
    elements: Sequence[str],
    o_plus: float,
    o_plusplus: float,
    he_plus: float | None,
    he_plusplus: float | None,
    s_plus: float | None = None,
    s_plusplus: float | None = None,
    o_plus_err: Any = None,
    o_plusplus_err: Any = None,
    he_plus_err: Any = None,
    he_plusplus_err: Any = None,
    s_plus_err: Any = None,
    s_plusplus_err: Any = None,
    extra_ions: Mapping[str, Any] | None = None,
    nsample: int = 5000,
    ci: float = 68.0,
    seed: int = 12345,
    sample_distribution: str = "normal",
    return_samples: bool = False,
    skip_missing: bool = True,
):
    """Fast vectorized MC path for algebraic classic/DMS14 ICF factors."""

    import time

    t0 = time.perf_counter()
    rng = np.random.default_rng(int(seed))
    n = int(nsample)
    vals: dict[str, np.ndarray] = {
        "op": _sample_positive_value(rng, float(o_plus), o_plus_err, n, sample_distribution),
        "opp": _sample_positive_value(rng, float(o_plusplus), o_plusplus_err, n, sample_distribution),
    }
    if he_plus is not None:
        vals["hep"] = _sample_positive_value(rng, float(he_plus), he_plus_err, n, sample_distribution)
    if he_plusplus is not None:
        vals["hepp"] = _sample_positive_value(rng, float(he_plusplus), he_plusplus_err, n, sample_distribution)
    if s_plus is not None:
        vals["sp"] = _sample_positive_value(rng, float(s_plus), s_plus_err, n, sample_distribution)
    if s_plusplus is not None:
        vals["spp"] = _sample_positive_value(rng, float(s_plusplus), s_plusplus_err, n, sample_distribution)

    normalized_extra = _normalize_mc_ions(extra_ions)
    for key, value in normalized_extra.items():
        central, samples = _value_and_samples(value, key)
        if samples is not None:
            if samples.size != n:
                raise ValueError(f"Input {key!r} has {samples.size} samples but expected {n}.")
            vals[key] = samples.astype(float, copy=False)
        else:
            vals[key] = np.full(n, central, dtype=float)

    try:
        elem_samples, validity, diag_extra = _algebraic_icf_arrays_fast(
            scheme=scheme,
            elements=elements,
            vals=vals,
            skip_missing=skip_missing,
        )
    except Exception:
        # Preserve correctness for unusual input combinations by falling back to
        # the historical per-sample implementation.
        return _algebraic_calc_icfs_mc_loop(
            scheme=scheme,
            elements=elements,
            o_plus=o_plus,
            o_plusplus=o_plusplus,
            he_plus=he_plus,
            he_plusplus=he_plusplus,
            s_plus=s_plus,
            s_plusplus=s_plusplus,
            o_plus_err=o_plus_err,
            o_plusplus_err=o_plusplus_err,
            he_plus_err=he_plus_err,
            he_plusplus_err=he_plusplus_err,
            s_plus_err=s_plus_err,
            s_plusplus_err=s_plusplus_err,
            extra_ions=extra_ions,
            nsample=nsample,
            ci=ci,
            seed=seed,
            sample_distribution=sample_distribution,
            return_samples=return_samples,
            skip_missing=skip_missing,
        )

    from .pie import IcfValue

    out: dict[str, IcfValue] = {}
    n_failed_by_element: dict[str, int] = {}
    for elem, arr in elem_samples.items():
        finite = np.isfinite(arr)
        n_failed_by_element[elem] = int(n - finite.sum())
        if not finite.any():
            validity[elem] = {"eligible": False, "reason": "No valid MC samples.", "mode": "algebraic_mc_vectorized"}
            continue
        med, em, ep = _mc_percentiles(arr, ci=ci)
        out[elem] = IcfValue(median=med, lower=med - em, upper=med + ep, ci=float(ci), n=int(finite.sum()))
        validity.setdefault(elem, {"eligible": True, "reason": None, "mode": "algebraic_mc_vectorized"})

    sample_rows: list[Mapping[str, Any]] | None = None
    if return_samples:
        sample_rows = []
        for i in range(n):
            row = {"sample": i}
            for elem, arr in elem_samples.items():
                row[f"icf_{elem}"] = float(arr[i])
            sample_rows.append(row)

    diagnostics = {
        "scheme": _calc_icfs_scheme_name(scheme),
        "error_method": "mc",
        "sample_distribution": sample_distribution,
        "nsample": n,
        "n_failed": int(sum(n_failed_by_element.values())),
        "n_failed_by_element": n_failed_by_element,
        "mc_backend": "vectorized_algebraic",
    }
    diagnostics.update(diag_extra)
    return _make_public_icf_result(
        out,
        validity=validity,
        diagnostics=diagnostics,
        samples=sample_rows,
        timing={"algebraic_mc_seconds": time.perf_counter() - t0},
    )

def calc_icfs(
    *,
    teff: float | None = None,
    te: float | None = None,
    ne: float | None = None,
    auto_teff_mode: str = "emission_proxy",
    o_plus: float,
    o_plusplus: float,
    he_plus: float | None = None,
    he_plusplus: float | None = None,
    s_plus: float | None = None,
    s_plusplus: float | None = None,
    scheme: str = "classic",
    solver: str = "cpp",
    elements: Sequence[str] | None = None,
    error_method: str | None = None,
    nsample: int = 5000,
    calib_nsample: int = 200,
    ci: float = 68.0,
    seed: int = 12345,
    sample_distribution: str = "normal",
    mc_mode: str = "solution_resample",
    return_samples: bool = False,
    return_diagnostics: bool = True,
    skip_missing: bool = True,
    o_plus_err: Any = None,
    o_plusplus_err: Any = None,
    he_plus_err: Any = None,
    he_plusplus_err: Any = None,
    s_plus_err: Any = None,
    s_plusplus_err: Any = None,
    teff_err: Any = None,
    te_err: Any = None,
    ne_err: Any = None,
    atomic_data_root: Any = None,
    **extra_ions_or_pie_kwargs: Any,
):
    """Return ICFs using ``scheme='classic'``, ``'DMS14'``, or ``'pie'``.

    This high-level dispatcher gives the same user-facing entry point for the
    algebraic classical/Delgado-Inglada et al. (2014) ICFs and the two-zone PIE
    solver in :mod:`chianti_tools.pie`.

    For ``scheme='classic'`` and ``scheme='DMS14'``, the calculation is purely
    algebraic and fast.  The required ionization diagnostics are ``O+`` and
    ``O++``; helium ions are used where the selected formula needs
    ``He++/(He+ + He++)`` or ``He++/He+``.  The classical/L00 chlorine ICF
    needs sulfur information because ``ICF(Cl)=S/S++``; pass ``s_plus`` and
    ``s_plusplus`` to include ``Cl`` in ``scheme='classic'``.  Unit
    placeholders are used for the observed ion of each element when only the
    correction factor is requested.

    For ``scheme='pie'``, the function delegates directly to
    :func:`chianti_tools.pie.calc_icfs`.  ``ne`` is required and ``te`` defaults
    to ``10000 K`` when omitted.  If ``teff`` is omitted, the PIE layer estimates
    it once with ``pie.calc_teff_hybrid(...)`` before solving the ICFs.  Use
    ``auto_teff_mode="emission_proxy"`` for the abundance-to-line-ratio proxy
    or ``auto_teff_mode="twozone_ionic"`` for the O++/O+ and He++/He+ ionic
    two-zone Teff fallback.  The default PIE backend is
    ``solver='cpp'`` with the package's normal compiled-backend fallback
    behavior; ``solver='python'`` uses the pure-Python reference path.

    Monte Carlo propagation is available with ``error_method='mc'`` for all
    three schemes.  The PIE mode uses the optimized PIE ``solution_resample``
    machinery, while the algebraic schemes sample the O/He inputs and evaluate
    the ICF formula sample-by-sample.
    """

    scheme_norm = _calc_icfs_scheme_name(scheme)
    if elements is None:
        elements = _default_icf_elements_for_scheme(scheme_norm)

    if scheme_norm == "pie":
        if ne is None:
            raise ValueError("ne is required for icf.calc_icfs(scheme='pie') because the PIE solver needs the density scale.")
        if te is None:
            te = 10000.0
        from . import pie as _pie
        pie_kwargs = dict(extra_ions_or_pie_kwargs)
        return _pie.calc_icfs(
            teff=None if teff is None else float(teff),
            te=float(te),
            ne=float(ne),
            auto_teff_mode=auto_teff_mode,
            o_plus=float(o_plus),
            o_plusplus=float(o_plusplus),
            he_plus=he_plus,
            he_plusplus=he_plusplus,
            teff_err=teff_err,
            te_err=te_err,
            ne_err=ne_err,
            o_plus_err=o_plus_err,
            o_plusplus_err=o_plusplus_err,
            he_plus_err=he_plus_err,
            he_plusplus_err=he_plusplus_err,
            atomic_data_root=atomic_data_root,
            elements=elements,
            error_method=error_method,
            nsample=nsample,
            calib_nsample=calib_nsample,
            ci=ci,
            seed=seed,
            sample_distribution=sample_distribution,
            mc_mode=mc_mode,
            solver=solver,
            return_samples=return_samples,
            return_diagnostics=return_diagnostics,
            **pie_kwargs,
        )

    if error_method is None:
        res = _algebraic_calc_icfs_deterministic(
            scheme=scheme_norm,
            elements=elements,
            o_plus=o_plus,
            o_plusplus=o_plusplus,
            he_plus=he_plus,
            he_plusplus=he_plusplus,
            s_plus=s_plus,
            s_plusplus=s_plusplus,
            extra_ions=extra_ions_or_pie_kwargs,
            skip_missing=skip_missing,
        )
        if not return_diagnostics:
            res.diagnostics.clear()
        return res

    if str(error_method).lower() != "mc":
        raise ValueError("error_method must be None or 'mc'.")
    res = _algebraic_calc_icfs_mc(
        scheme=scheme_norm,
        elements=elements,
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
        s_plus=s_plus,
        s_plusplus=s_plusplus,
        o_plus_err=o_plus_err,
        o_plusplus_err=o_plusplus_err,
        he_plus_err=he_plus_err,
        he_plusplus_err=he_plusplus_err,
        s_plus_err=s_plus_err,
        s_plusplus_err=s_plusplus_err,
        extra_ions=extra_ions_or_pie_kwargs,
        nsample=nsample,
        ci=ci,
        seed=seed,
        sample_distribution=sample_distribution,
        return_samples=return_samples,
        skip_missing=skip_missing,
    )
    if not return_diagnostics:
        res.diagnostics.clear()
    return res


def _value_and_samples(value: Any, name: str) -> tuple[float, np.ndarray | None]:
    """Return scalar central value and optional MC samples from an input."""

    # Import locally to avoid making icf.py depend on diagnostics at import time.
    from .diagnostics import DiagnosticResult

    if isinstance(value, DiagnosticResult):
        central = _finite_float(value.value, name)
        samples = getattr(value, "samples", None)
        if samples is not None:
            arr = np.asarray(samples, dtype=float)
            if arr.size > 0:
                return central, arr
        return central, None
    arr = np.asarray(value) if isinstance(value, (list, tuple, np.ndarray)) else None
    if arr is not None and arr.ndim == 1 and arr.size > 1:
        finite = arr.astype(float)
        if np.any(~np.isfinite(finite)):
            raise ValueError(f"{name} samples contain non-finite values.")
        if np.any(finite < 0):
            raise ValueError(f"{name} samples contain negative abundances.")
        return float(np.median(finite)), finite
    return _finite_float(value, name), None


def _normalize_mc_ions(ions: Mapping[str, Any] | None = None, **kwargs: Any) -> dict[str, Any]:
    out: dict[str, Any] = {}
    if ions:
        for key, value in ions.items():
            if value is None:
                continue
            out[_norm_key(key)] = value
    for key, value in kwargs.items():
        if value is None:
            continue
        out[_norm_key(key)] = value
    return out


def _infer_mc_nsample(values: Mapping[str, Any], nsample: int | None = None) -> int:
    lengths: list[int] = []
    for key, value in values.items():
        _, samples = _value_and_samples(value, key)
        if samples is not None:
            lengths.append(int(samples.size))
    if lengths:
        first = lengths[0]
        bad = [n for n in lengths if n != first]
        if bad:
            raise ValueError(f"MC sample arrays must all have the same length; got lengths {sorted(set(lengths))}.")
        if nsample is not None and int(nsample) != first:
            raise ValueError(f"Requested nsample={nsample}, but input MC samples have length {first}.")
        return first
    if nsample is None:
        raise ValueError("At least one input abundance must provide MC samples, or nsample must be supplied.")
    return int(nsample)


def _expand_mc_values(values: Mapping[str, Any], nsample: int) -> tuple[dict[str, float], dict[str, np.ndarray]]:
    central: dict[str, float] = {}
    arrays: dict[str, np.ndarray] = {}
    for key, value in values.items():
        cval, samples = _value_and_samples(value, key)
        central[key] = cval
        if samples is None:
            arrays[key] = np.full(nsample, cval, dtype=float)
        else:
            if samples.size != nsample:
                raise ValueError(f"Input {key!r} has {samples.size} samples but expected {nsample}.")
            arrays[key] = samples.astype(float, copy=False)
    return central, arrays


def calc_adf_mc(
    orl_abundance: Any,
    cel_abundance: Any,
    *,
    ci: float = 68.0,
    keep_samples: bool = False,
    nsample: int | None = None,
) -> ICFMCResult:
    """Monte Carlo abundance-discrepancy factor, ``ADF = ORL / CEL``.

    Inputs may be scalars, sample arrays, or ``DiagnosticResult`` objects with
    sample arrays.  The calculation is pure NumPy sample propagation; it does
    not use compiled CEL population backends.
    """

    vals = {"orl": orl_abundance, "cel": cel_abundance}
    n = _infer_mc_nsample(vals, nsample=nsample)
    central, arrs = _expand_mc_values(vals, n)
    with np.errstate(divide="ignore", invalid="ignore"):
        samples = arrs["orl"] / arrs["cel"]
    samples = np.where(arrs["cel"] > 0.0, samples, np.nan)
    value, err_minus, err_plus = _mc_percentiles(samples, ci=ci)
    central_adf = _safe_div(central["orl"], central["cel"], "ADF")
    return ICFMCResult(
        "ADF",
        value,
        err_minus,
        err_plus,
        samples=samples.copy() if keep_samples else None,
        scheme="sample",
        formula="ADF = abundance(RL) / abundance(CEL)",
        note=f"Central scalar ADF={central_adf:.6g}; MC value is the sample median.",
        inputs=central,
    )


def calc_log_adf_mc(
    orl_abundance: Any,
    cel_abundance: Any,
    *,
    ci: float = 68.0,
    keep_samples: bool = False,
    nsample: int | None = None,
) -> ICFMCResult:
    """Monte Carlo ``log10(ADF)`` from RL and CEL abundance samples."""

    adf = calc_adf_mc(orl_abundance, cel_abundance, ci=ci, keep_samples=True, nsample=nsample)
    with np.errstate(divide="ignore", invalid="ignore"):
        samples = np.log10(adf.samples)
    value, err_minus, err_plus = _mc_percentiles(samples, ci=ci)
    return ICFMCResult(
        "log10(ADF)",
        value,
        err_minus,
        err_plus,
        samples=samples.copy() if keep_samples else None,
        scheme="sample",
        formula="log10(ADF) = log10[abundance(RL) / abundance(CEL)]",
        inputs=adf.inputs,
    )


def calc_adf_log10_mc(*args: Any, **kwargs: Any) -> ICFMCResult:
    """Alias for :func:`calc_log_adf_mc`."""

    return calc_log_adf_mc(*args, **kwargs)


def calc_element_abundance_mc(
    element: str,
    ions: Mapping[str, Any],
    *,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
    icf_result: Any | None = None,
    ci: float = 68.0,
    keep_samples: bool = False,
    nsample: int | None = None,
) -> ICFMCResult:
    """Monte Carlo classical ICF/total abundance from ionic-abundance samples.

    The input mapping may contain scalars, arrays, or ``DiagnosticResult``
    objects.  Scalars are broadcast across the sample dimension.  This function
    evaluates the existing scalar classical ICF formulas sample-by-sample and
    summarizes the resulting elemental-abundance distribution.
    """

    vals = _normalize_mc_ions(ions)
    if he_ions:
        vals.update(_normalize_mc_ions(he_ions))
    scheme_norm = _scheme_name(scheme)
    if scheme_norm == "pie" and nsample is None:
        icf_probe = _pie_icf_sample_array(icf_result, element)
        if icf_probe is not None:
            nsample = int(icf_probe.size)
    n = _infer_mc_nsample(vals, nsample=nsample)
    central, arrs = _expand_mc_values(vals, n)

    if scheme_norm == "pie":
        elem = _canonical_abundance_element(element)
        observed_samples = np.full(n, np.nan, dtype=float)
        failures = 0
        for i in range(n):
            sample_ions = {key: float(arr[i]) for key, arr in arrs.items()}
            try:
                observed_samples[i] = _pie_observed_ion_sum(elem, sample_ions)[0]
            except (KeyError, ZeroDivisionError, ValueError, OverflowError):
                failures += 1
        icf_arr = _pie_icf_sample_array(icf_result, elem, n=n)
        warning = ""
        if icf_arr is None:
            icf_scalar = _pie_icf_scalar(icf_result, elem) if elem != "He" else 1.0
            icf_arr = np.full(n, icf_scalar, dtype=float)
            warning = "PIE icf_result did not include sample rows; used the scalar/median ICF for all abundance samples."
        with np.errstate(invalid="ignore"):
            total_samples = observed_samples * icf_arr
        value, err_minus, err_plus = _mc_percentiles(total_samples, ci=ci)
        icf_value, _, _ = _mc_percentiles(icf_arr, ci=ci)
        observed_value, _, _ = _mc_percentiles(observed_samples, ci=ci)
        if failures:
            warning = (warning + " " if warning else "") + f"{failures} of {n} MC samples were invalid and ignored in percentiles."
        central_res = _pie_result_abundance(elem, central, icf_result)
        return ICFMCResult(
            elem,
            value,
            err_minus,
            err_plus,
            samples=total_samples.copy() if keep_samples else None,
            icf=icf_value,
            observed=observed_value,
            icf_samples=icf_arr.copy() if keep_samples else None,
            observed_samples=observed_samples.copy() if keep_samples else None,
            scheme="pie",
            formula=central_res.formula,
            note="Applied precomputed PIE ICF samples; the PIE solver was not rerun inside calc_element_abundance_mc.",
            warning=warning,
            inputs=central,
        )

    samples = np.full(n, np.nan, dtype=float)
    icf_samples = np.full(n, np.nan, dtype=float)
    observed_samples = np.full(n, np.nan, dtype=float)
    first_result: ICFResult | None = None
    failures = 0
    for i in range(n):
        sample_ions = {key: float(arr[i]) for key, arr in arrs.items()}
        try:
            res = calc_element_abundance(element, sample_ions, scheme=scheme)
        except (KeyError, ZeroDivisionError, ValueError, OverflowError):
            failures += 1
            continue
        if first_result is None:
            first_result = res
        samples[i] = res.value
        icf_samples[i] = res.icf
        observed_samples[i] = res.observed

    if first_result is None:
        raise ValueError(f"No valid MC samples for element {element!r}; check required ionic abundances and denominators.")

    value, err_minus, err_plus = _mc_percentiles(samples, ci=ci)
    icf_value, _, _ = _mc_percentiles(icf_samples, ci=ci)
    observed_value, _, _ = _mc_percentiles(observed_samples, ci=ci)
    warning = first_result.warning or ""
    if failures:
        warning = (warning + " " if warning else "") + f"{failures} of {n} MC samples were invalid and ignored in percentiles."
    return ICFMCResult(
        first_result.element,
        value,
        err_minus,
        err_plus,
        samples=samples.copy() if keep_samples else None,
        icf=icf_value,
        observed=observed_value,
        icf_samples=icf_samples.copy() if keep_samples else None,
        observed_samples=observed_samples.copy() if keep_samples else None,
        scheme=first_result.scheme,
        formula=first_result.formula,
        note=first_result.note,
        warning=warning,
        inputs=central,
    )


def calc_total_abundances_mc(
    ions: Mapping[str, Any],
    *,
    he_ions: Mapping[str, Any] | None = None,
    elements: list[str] | tuple[str, ...] = ("He", "O", "N", "Ne", "S", "Ar", "Cl", "C", "Fe"),
    scheme: str = "classic",
    icf_result: Any | None = None,
    ci: float = 68.0,
    keep_samples: bool = False,
    nsample: int | None = None,
    skip_missing: bool = True,
) -> dict[str, ICFMCResult]:
    """Calculate several MC elemental abundances from ionic-abundance samples.

    For ``scheme="pie"``, pass ``icf_result`` from a single
    ``icf.calc_icfs(..., scheme="pie", error_method="mc", return_samples=True)``
    call.  The PIE solver is not rerun inside this function.
    """

    out: dict[str, ICFMCResult] = {}
    for elem in elements:
        try:
            out[elem] = calc_element_abundance_mc(
                elem,
                ions,
                he_ions=he_ions,
                scheme=scheme,
                icf_result=icf_result,
                ci=ci,
                keep_samples=keep_samples,
                nsample=nsample,
            )
        except (KeyError, ZeroDivisionError, ValueError):
            if not skip_missing:
                raise
    return out


__all__ = [
    "ICFResult",
    "ICFMCResult",
    "list_icf_schemes",
    "calc_adf",
    "calc_adf_mc",
    "calc_log_adf",
    "calc_log_adf_mc",
    "calc_adf_log10",
    "calc_adf_log10_mc",
    "calc_icfs",
    "calc_element_abundance",
    "calc_element_abundance_mc",
    "calc_total_abundances",
    "calc_total_abundances_mc",
    "calc_he_abundance",
    "calc_o_abundance",
    "calc_n_abundance",
    "calc_ne_abundance",
    "calc_s_abundance",
    "calc_ar_abundance",
    "calc_cl_abundance",
    "calc_c_abundance",
    "calc_fe_abundance",
    "calc_n_over_o",
    "calc_ne_over_o",
    "calc_c_over_o",
]
