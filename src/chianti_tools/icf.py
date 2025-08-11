"""Classical ionization-correction-factor helpers for nebular abundances.

The functions in this module operate on already-derived ionic abundances
(relative to H+).  They do not solve atomic populations or derive ionic
abundances from line fluxes; use :mod:`chianti_tools.diagnostics` and
:mod:`chianti_tools.rc` for that step.

The default ``scheme='classic'`` implements the common Kingsburgh & Barlow
(1994, MNRAS, 271, 257) optical planetary-nebula prescriptions summarized in
Appendix A of that paper.  The chlorine helper uses the companion prescription
``Cl/H = Cl++ * S/S++`` from Liu et al. (2000, MNRAS, 312, 585).  Modern
model-grid ICFs such as Delgado-Inglada et al. (2014) are intentionally not
implemented here.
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
        ICF scheme name.  Currently ``"classic"`` / ``"KB94"`` style.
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
        "heplusplus": "hepp",
        "hep": "hep",
        "hepp": "hepp",
        "o_i": "o0",
        "o_ii": "op",
        "o_iii": "opp",
        "o_iv": "oppp",
        "op": "op",
        "opp": "opp",
        "oppp": "oppp",
        "o_plus": "op",
        "o_plusplus": "opp",
        "o3p": "oppp",
        "n_ii": "np",
        "n_iii": "npp",
        "np": "np",
        "npp": "npp",
        "n_plus": "np",
        "nplus": "np",
        "ne_iii": "nepp",
        "ne_iv": "neppp",
        "ne_v": "ne4p",
        "nepp": "nepp",
        "ne_plusplus": "nepp",
        "neplusplus": "nepp",
        "s_ii": "sp",
        "s_iii": "spp",
        "sp": "sp",
        "s_plus": "sp",
        "splus": "sp",
        "spp": "spp",
        "s_plusplus": "spp",
        "splusplus": "spp",
        "ar_iii": "arpp",
        "ar_iv": "arppp",
        "ar_v": "ar4p",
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
        "cl_iii": "clpp",
        "cl_iv": "clppp",
        "clpp": "clpp",
        "cl_plusplus": "clpp",
        "clplusplus": "clpp",
        "c_iii": "cpp",
        "c_iv": "cppp",
        "cpp": "cpp",
        "c_plusplus": "cpp",
        "cplusplus": "cpp",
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
    if s in {"classic", "classical", "kb94", "kingsburghbarlow1994", "kingsburghbarlow"}:
        return "classic"
    raise ValueError("Only the classical / Kingsburgh-Barlow-style ICF scheme is implemented.")


def list_icf_schemes() -> list[str]:
    """Return available ICF scheme names."""

    return ["classic"]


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
    he_plus: float | None = None,
    he_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical oxygen abundance.

    Uses ``O/H = (O+ + O++) * (1 + He++/He+)**(2/3)`` when He++ and He+
    are supplied; otherwise the oxygen ICF is set to unity.
    """

    _scheme_name(scheme)
    vals = _normalize_ions(ions, o_plus=o_plus, o_plusplus=o_plusplus, he_plus=he_plus, he_plusplus=he_plusplus)
    op = _need(vals, "op", "O+")
    opp = _need(vals, "opp", "O++")
    observed = op + opp
    icf = 1.0
    note = "No He++ correction was applied."
    if vals.get("hepp", 0.0) > 0:
        hep = _need(vals, "hep", "He+")
        icf = (1.0 + vals["hepp"] / hep) ** (2.0 / 3.0)
        note = "Applied classical O3+ correction from He++/He+ (Kingsburgh & Barlow 1994, MNRAS, 271, 257)."
    return ICFResult("O", observed * icf, icf, observed, "classic", "O/H = (O+ + O++) * (1 + He++/He+)^(2/3)", note, inputs=vals)


def calc_he_abundance(
    he_plus: float | None = None,
    he_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical helium abundance, ``He/H = He+ + He++``."""

    _scheme_name(scheme)
    vals = _normalize_ions(ions, he_plus=he_plus, he_plusplus=he_plusplus)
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

    _scheme_name(scheme)
    vals = _normalize_ions(ions, n_plus=n_plus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    npv = _need(vals, "np", "N+")
    op = _need(vals, "op", "O+")
    o = calc_o_abundance(ions=vals, scheme=scheme).value
    icf = _safe_div(o, op, "ICF(N)")
    return ICFResult("N", npv * icf, icf, npv, "classic", "N/H = N+ * (O/O+)", note="Applied classical nitrogen ICF from Kingsburgh & Barlow (1994, Appendix A).", inputs=vals)


def calc_ne_abundance(
    ne_plusplus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical neon abundance, ``Ne/H = Ne++ * O/O++``."""

    _scheme_name(scheme)
    vals = _normalize_ions(ions, ne_plusplus=ne_plusplus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    nepp = _need(vals, "nepp", "Ne++")
    opp = _need(vals, "opp", "O++")
    o = calc_o_abundance(ions=vals, scheme=scheme).value
    icf = _safe_div(o, opp, "ICF(Ne)")
    return ICFResult("Ne", nepp * icf, icf, nepp, "classic", "Ne/H = Ne++ * (O/O++)", note="Applied classical neon ICF from Kingsburgh & Barlow (1994, Appendix A).", inputs=vals)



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

    _scheme_name(scheme)
    vals = _normalize_ions(ions, s_plus=s_plus, s_plusplus=s_plusplus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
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
    *,
    ions: Mapping[str, Any] | None = None,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical argon abundance.

    Kingsburgh & Barlow (1994, Appendix A) give
    ``Ar/H = (Ar++ + Ar3+ + Ar4+) / (1 - N+/N)`` when the higher argon stages
    are observed.  If only Ar++ is observed, use their constant
    ``Ar/H = 1.87 * Ar++``.
    """

    _scheme_name(scheme)
    vals = _normalize_ions(ions, ar_plusplus=ar_plusplus, ar_3plus=ar_3plus, ar_4plus=ar_4plus, n_plus=n_plus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    arpp = _need(vals, "arpp", "Ar++")
    arppp = vals.get("arppp", 0.0)
    ar4p = vals.get("ar4p", 0.0)
    observed = arpp + arppp + ar4p
    if arppp <= 0 and ar4p <= 0:
        icf = 1.87
        note = "Only Ar++ was supplied; used Kingsburgh & Barlow (1994) Appendix A constant ICF(Ar++) = 1.87."
        formula = "Ar/H = 1.87 * Ar++"
    else:
        if "np" in vals:
            n_total = calc_n_abundance(ions=vals, scheme=scheme).value
            frac = _safe_div(vals["np"], n_total, "N+/N")
            note = "Applied classical Ar correction from Kingsburgh & Barlow (1994) Appendix A using N+/N."
        else:
            # In the KB94 classical scheme N+/N follows O+/O because N/H = N+*(O/O+).
            op = _need(vals, "op", "O+")
            o = calc_o_abundance(ions=vals, scheme=scheme).value
            frac = _safe_div(op, o, "N+/N (via O+/O)")
            note = "Applied classical Ar correction from Kingsburgh & Barlow (1994) Appendix A. N+ was not supplied, so N+/N was evaluated through the equivalent classical O+/O relation."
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

    _scheme_name(scheme)
    vals = _normalize_ions(ions, cl_plusplus=cl_plusplus, s_plus=s_plus, s_plusplus=s_plusplus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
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

def calc_c_abundance(
    c_plusplus: float | None = None,
    o_plus: float | None = None,
    o_plusplus: float | None = None,
    *,
    ions: Mapping[str, Any] | None = None,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Classical carbon abundance from ``C/O = C++/O++``."""

    _scheme_name(scheme)
    vals = _normalize_ions(ions, c_plusplus=c_plusplus, o_plus=o_plus, o_plusplus=o_plusplus)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
    cpp = _need(vals, "cpp", "C++")
    opp = _need(vals, "opp", "O++")
    o = calc_o_abundance(ions=vals, scheme=scheme).value
    icf = _safe_div(o, opp, "ICF(C)")
    return ICFResult("C", cpp * icf, icf, cpp, "classic", "C/H = C++ * (O/O++)", note="Applied classical carbon ICF from Kingsburgh & Barlow (1994, Appendix A).", inputs=vals)


def calc_element_abundance(
    element: str,
    ions: Mapping[str, Any],
    *,
    he_ions: Mapping[str, Any] | None = None,
    scheme: str = "classic",
) -> ICFResult:
    """Calculate a classical total elemental abundance from ionic abundances.

    Parameters
    ----------
    element:
        Element symbol or ratio name.  Supported symbols are ``He``, ``O``,
        ``N``, ``Ne``, ``S``, ``Ar``, ``Cl``, and ``C``.  Supported ratios are
        ``N/O``, ``Ne/O``, and ``C/O``.
    ions:
        Mapping of ionic abundances relative to H+.  Keys may use spectroscopic
        ion names such as ``"o_ii"``/``"o_iii"`` or explicit forms such as
        ``"O+"``/``"O++"``.
    he_ions:
        Optional separate mapping for helium ions.
    scheme:
        Currently only ``"classic"`` / ``"KB94"`` is implemented.
    """

    _scheme_name(scheme)
    name = str(element).strip().lower().replace(" ", "")
    vals = _normalize_ions(ions)
    if he_ions:
        vals.update(_normalize_ions(he_ions))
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
    if name in {"c", "carbon"}:
        return calc_c_abundance(ions=vals, scheme=scheme)
    if name in {"n/o", "no"}:
        return calc_n_over_o(ions=vals)
    if name in {"ne/o", "neo"}:
        return calc_ne_over_o(ions=vals)
    if name in {"c/o", "co"}:
        return calc_c_over_o(ions=vals)
    raise ValueError(f"Unsupported element or ratio {element!r} for the classical ICF helper.")


def calc_total_abundances(
    ions: Mapping[str, Any],
    *,
    he_ions: Mapping[str, Any] | None = None,
    elements: list[str] | tuple[str, ...] = ("He", "O", "N", "Ne", "S", "Ar", "Cl", "C"),
    scheme: str = "classic",
    skip_missing: bool = True,
) -> dict[str, ICFResult]:
    """Calculate several classical elemental abundances at once."""

    out: dict[str, ICFResult] = {}
    for elem in elements:
        try:
            out[elem] = calc_element_abundance(elem, ions, he_ions=he_ions, scheme=scheme)
        except (KeyError, ZeroDivisionError, ValueError):
            if not skip_missing:
                raise
    return out


__all__ = [
    "ICFResult",
    "list_icf_schemes",
    "calc_adf",
    "calc_log_adf",
    "calc_adf_log10",
    "calc_element_abundance",
    "calc_total_abundances",
    "calc_he_abundance",
    "calc_o_abundance",
    "calc_n_abundance",
    "calc_ne_abundance",
    "calc_s_abundance",
    "calc_ar_abundance",
    "calc_cl_abundance",
    "calc_c_abundance",
    "calc_n_over_o",
    "calc_ne_over_o",
    "calc_c_over_o",
]
