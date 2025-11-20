"""PyNeb/pyEQUIB-like diagnostic utilities."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np

from .atom import levels_to_pairs

from .emissivity import (
    calc_emissivity,
    wavelength_for_pair,
    line_ratio,
    wavelength_for_pair,
    levels_from_wavelengths,
    level_strings_from_wave_ratio,
    wavelength_ratio_match_report,
    match_wavelengths_in_aij,
    match_wave_ratio,
)
from .solver import HC_ERG_A, calc_crit_density, calc_populations, collisional_rate_matrix


@dataclass
class DiagnosticResult:
    """Result container for deterministic or Monte Carlo diagnostics."""

    value: float
    err_minus: float | None = None
    err_plus: float | None = None
    unit: str | None = None
    samples: np.ndarray | None = None
    ratio: float | None = None
    ratio_samples: np.ndarray | None = None
    info: dict[str, Any] | None = None

    def __float__(self) -> float:
        return float(self.value)

    def __array__(self, dtype=None):
        return np.asarray(self.samples if self.samples is not None else self.value, dtype=dtype)

    def __repr__(self) -> str:
        unit = "" if self.unit is None else f" {self.unit}"
        if self.err_minus is None or self.err_plus is None:
            return f"DiagnosticResult(value={self.value:.6g}{unit})"
        return (
            f"DiagnosticResult(value={self.value:.6g}, "
            f"err_minus={self.err_minus:.6g}, err_plus={self.err_plus:.6g}, unit={self.unit!r})"
        )


def _extract_nominal(x):
    if isinstance(x, DiagnosticResult):
        return float(x.value)
    return float(x)


def _parse_flux_spec(spec):
    """Return nominal, lower sigma, upper sigma for a flux specification."""

    if isinstance(spec, dict):
        value = float(spec.get("value", spec.get("flux", spec.get("intensity"))))
        if "err_minus" in spec or "err_plus" in spec:
            em = abs(float(spec.get("err_minus", spec.get("err", 0.0))))
            ep = abs(float(spec.get("err_plus", spec.get("err", em))))
        elif "err_low" in spec or "err_high" in spec:
            em = abs(float(spec.get("err_low", spec.get("err", 0.0))))
            ep = abs(float(spec.get("err_high", spec.get("err", em))))
        else:
            em = ep = abs(float(spec.get("err", spec.get("sigma", 0.0))))
        return value, em, ep
    if isinstance(spec, (tuple, list, np.ndarray)):
        vals = list(spec)
        if len(vals) == 0:
            raise ValueError("empty flux specification")
        value = float(vals[0])
        if len(vals) == 1:
            return value, 0.0, 0.0
        if len(vals) == 2:
            err = abs(float(vals[1]))
            return value, err, err
        return value, abs(float(vals[1])), abs(float(vals[2]))
    return float(spec), 0.0, 0.0


def _normalize_flux_key(key: Any) -> str:
    s = str(key).strip().lower()
    s = s.replace("angstrom", "").replace("ang", "").replace("a", "")
    s = s.replace("[", "").replace("]", "").replace(" ", "")
    return s


def _find_flux_spec(line_fluxes: dict[str, Any], token: str):
    token_norm = _normalize_flux_key(token)
    if token in line_fluxes:
        return line_fluxes[token]
    for key, val in line_fluxes.items():
        key_norm = _normalize_flux_key(key)
        if key_norm == token_norm:
            return val
        try:
            if abs(float(key_norm) - float(token_norm)) <= 2.0:
                return val
        except Exception:
            pass
    raise KeyError(f"No flux supplied for wavelength/token {token!r}.")


def _split_ratio_terms(expr: str):
    text = str(expr).strip().replace(" ", "")
    if "/" not in text:
        raise ValueError("wave_ratio must have form 'num/(den1+den2)' when line_fluxes are used")
    left, right = text.split("/", 1)
    def terms(part):
        part = part.strip()
        if part.startswith("(") and part.endswith(")"):
            part = part[1:-1]
        return [t for t in part.split("+") if t]
    return terms(left), terms(right)


def _line_flux_ratio_from_fluxes(wave_ratio: str, line_fluxes: dict[str, Any]) -> float:
    num_terms, den_terms = _split_ratio_terms(wave_ratio)
    num = sum(_parse_flux_spec(_find_flux_spec(line_fluxes, t))[0] for t in num_terms)
    den = sum(_parse_flux_spec(_find_flux_spec(line_fluxes, t))[0] for t in den_terms)
    return float(num / den)



def _positive_flux(value: float | None, name: str, *, required: bool = True) -> float:
    """Return a finite non-negative flux, or zero for omitted optional lines."""

    if value is None:
        if required:
            raise KeyError(f"Missing required flux {name!r}.")
        return 0.0
    val = float(value)
    if not np.isfinite(val):
        raise ValueError(f"{name} must be finite.")
    if val < 0.0:
        raise ValueError(f"{name} must be non-negative.")
    return val


def _method_name_ec(method: str) -> str:
    text = str(method).strip().lower().replace("_", "").replace("-", "")
    if text in {"dm90", "dm91", "dopita", "dopitameatheringham", "dopita1990", "dopita1991"}:
        return "DM90"
    if text in {"rp10", "reidparker", "reidparker2010", "exrho", "rho"}:
        return "RP10"
    raise ValueError("method must be 'DM90'/'DM91' or 'RP10'.")


def calc_ec(
    hbeta: float | None = None,
    oiii_5007: float | None = None,
    heii_4686: float | None = None,
    *,
    oiii_4959: float | None = None,
    oiii_sum: float | None = None,
    method: str = "DM90",
    return_info: bool = False,
) -> float | DiagnosticResult:
    """Return the planetary-nebula excitation class (EC).

    Parameters
    ----------
    hbeta:
        Dereddened H beta flux or intensity.
    oiii_5007:
        Dereddened [O III] 5007 flux or intensity.  For the DM90/DM91 low-EC
        branch, this is the line used directly.  If 5007 is unavailable but
        4959 is supplied, the function estimates 5007 = 2.98 * 4959.
    heii_4686:
        Optional dereddened He II 4686 flux or intensity.
    oiii_4959:
        Optional dereddened [O III] 4959 flux or intensity.  This is used to
        form the RP10 high-excitation [O III] (4959+5007)/H beta term and can
        also be used to estimate 5007 when the latter is saturated or missing.
    oiii_sum:
        Optional explicit [O III] 4959+5007 flux.  If omitted, it is formed from
        the supplied 4959 and 5007 fluxes.
    method:
        ``"DM90"`` / ``"DM91"`` for the Dopita--Meatheringham Ex* scale
        (default), or ``"RP10"`` for the Reid--Parker Ex-rho scale.

    Notes
    -----
    The DM90/DM91 implementation uses

    ``EC = 0.45 * I(5007) / I(Hbeta)`` for the low-excitation branch, and

    ``EC = 5.54 * [I(4686)/I(Hbeta) + 0.78]`` for the high-excitation branch.

    The RP10 implementation keeps the same low-excitation branch, but uses

    ``EC = 5.54 * [I(4686)/I(Hbeta) + log10((I(4959)+I(5007))/I(Hbeta))]``

    for medium/high excitation.  The high branch is used when He II 4686 is
    supplied and the candidate high-branch EC is at least 5; otherwise the low
    [O III]/H beta branch is returned.
    """

    m = _method_name_ec(method)
    hb = _positive_flux(hbeta, "Hbeta")
    if hb <= 0.0:
        raise ZeroDivisionError("Hbeta flux must be positive.")

    f5007 = _positive_flux(oiii_5007, "[O III] 5007", required=False)
    f4959 = _positive_flux(oiii_4959, "[O III] 4959", required=False)
    if f5007 <= 0.0 and f4959 > 0.0:
        f5007 = 2.98 * f4959
        f5007_note = "Estimated [O III] 5007 = 2.98 * [O III] 4959."
    else:
        f5007_note = ""
    if f5007 <= 0.0:
        raise KeyError("Missing [O III] 5007 flux; supply oiii_5007 or oiii_4959.")

    low_ec = 0.45 * f5007 / hb
    heii = _positive_flux(heii_4686, "He II 4686", required=False)
    branch = "low"
    ec = low_ec
    high_ec = np.nan

    if heii > 0.0:
        if m == "DM90":
            high_ec = 5.54 * (heii / hb + 0.78)
        else:
            if oiii_sum is not None:
                osum = _positive_flux(oiii_sum, "[O III] 4959+5007")
            else:
                osum = f5007 + (f4959 if f4959 > 0.0 else f5007 / 2.98)
            if osum <= 0.0:
                raise ZeroDivisionError("[O III] 4959+5007 flux must be positive for RP10 high branch.")
            high_ec = 5.54 * (heii / hb + np.log10(osum / hb))
        if np.isfinite(high_ec) and high_ec >= 5.0:
            ec = float(high_ec)
            branch = "high"

    info = {
        "method": m,
        "branch": branch,
        "ec_low": float(low_ec),
        "ec_high": float(high_ec) if np.isfinite(high_ec) else None,
        "formula": (
            "EC = 0.45 I(5007)/I(Hbeta)" if branch == "low" else
            ("EC = 5.54 [I(4686)/I(Hbeta) + 0.78]" if m == "DM90" else
             "EC = 5.54 [I(4686)/I(Hbeta) + log10((I(4959)+I(5007))/I(Hbeta))]")
        ),
        "note": f5007_note,
    }
    if return_info:
        return DiagnosticResult(float(ec), unit="excitation class", info=info)
    return float(ec)


def calc_teff(
    ec: float | None = None,
    hbeta: float | None = None,
    oiii_5007: float | None = None,
    heii_4686: float | None = None,
    *,
    oiii_4959: float | None = None,
    oiii_sum: float | None = None,
    method: str = "DM90",
    return_info: bool = False,
) -> float | DiagnosticResult:
    """Estimate central-star effective temperature from excitation class.

    If ``ec`` is not supplied, it is first computed with :func:`calc_ec` using
    the same method and line fluxes.  The EC--temperature conversion is

    ``log10(Teff/K) = 4.439 + 0.1174 EC - 0.00172 EC^2``.

    This empirical conversion is based on the Dopita et al. / Dopita &
    Meatheringham excitation-class temperature scale and is also the conversion
    used by Reid & Parker for the Ex-rho excitation class.
    """

    if ec is None:
        ec_result = calc_ec(
            hbeta=hbeta,
            oiii_5007=oiii_5007,
            heii_4686=heii_4686,
            oiii_4959=oiii_4959,
            oiii_sum=oiii_sum,
            method=method,
            return_info=True,
        )
        ec_value = float(ec_result.value)
        ec_info = ec_result.info or {}
    else:
        ec_value = float(ec)
        if not np.isfinite(ec_value):
            raise ValueError("ec must be finite.")
        ec_info = {"method": _method_name_ec(method), "branch": "input", "formula": "user-supplied EC"}

    log_teff = 4.439 + 0.1174 * ec_value - 0.00172 * ec_value * ec_value
    teff = float(10.0 ** log_teff)
    info = {
        "method": _method_name_ec(method),
        "ec": ec_value,
        "log_teff": float(log_teff),
        "formula": "log10(Teff/K) = 4.439 + 0.1174 EC - 0.00172 EC^2",
        "ec_info": ec_info,
    }
    if return_info:
        return DiagnosticResult(teff, unit="K", info=info)
    return teff



def calc_teff_ec(
    hbeta: float,
    oiii_5007: float | None = None,
    heii_4686: float | None = None,
    *,
    oiii_4959: float | None = None,
    oiii_sum: float | None = None,
    method: str = "DM90",
    return_info: bool = False,
) -> tuple[float, float] | DiagnosticResult:
    """Return ``(Teff, EC)`` from nebular excitation-class line ratios.

    This is a convenience wrapper around :func:`calc_ec` and :func:`calc_teff`.
    By default it returns a two-element tuple ``(teff, ec)``.  With
    ``return_info=True``, it returns a :class:`DiagnosticResult` whose
    ``value`` is ``Teff`` and whose ``info`` dictionary contains ``ec``,
    ``ec_info``, and the EC--Teff conversion formula.
    """

    ec_result = calc_ec(
        hbeta=hbeta,
        oiii_5007=oiii_5007,
        heii_4686=heii_4686,
        oiii_4959=oiii_4959,
        oiii_sum=oiii_sum,
        method=method,
        return_info=True,
    )
    teff_result = calc_teff(ec=ec_result.value, method=method, return_info=True)
    if return_info:
        info = dict(teff_result.info or {})
        info["ec"] = float(ec_result.value)
        info["ec_info"] = ec_result.info or {}
        return DiagnosticResult(float(teff_result.value), unit="K", info=info)
    return float(teff_result.value), float(ec_result.value)


def recombination_auroral_contribution(
    ion: str,
    temperature: float,
    abundance: float,
    *,
    hbeta_flux: float = 1.0,
) -> float:
    """Return the recombination contribution to selected auroral CELs.

    The returned contribution is in the same units as ``hbeta_flux``.  The
    formulas are the Liu et al. (2000) empirical prescriptions commonly used
    to correct auroral CEL diagnostics for recombination excitation:

    ``I_R([N II] 5755) / I(Hbeta) = 3.19 t**0.30 (N2+/H+)``

    ``I_R([O II] 7320+7330) / I(Hbeta) = 9.36 t**0.44 (O2+/H+)``

    ``I_R([O III] 4363) / I(Hbeta) = 12.4 t**0.79 (O3+/H+)``

    where ``t = Te(ORL) / 1e4``.  The abundance should be the appropriate
    ORL abundance ratio: N2+/H+ for [N II] 5755, O2+/H+ for
    [O II] 7320+7330, or O3+/H+ for [O III] 4363.
    """

    name = str(ion).strip().lower().replace(" ", "_").replace("-", "_")
    t = float(temperature) / 1.0e4
    if t <= 0.0:
        raise ValueError("recombination correction temperature must be positive.")
    abundance_value = float(abundance)
    hbeta = float(hbeta_flux)
    if abundance_value < 0.0:
        raise ValueError("recombination correction abundance must be non-negative.")
    if hbeta <= 0.0:
        raise ValueError("hbeta_flux must be positive.")

    if name in {"n_ii", "nii", "n2", "n+", "n_2"}:
        return float(hbeta * 3.19 * t**0.30 * abundance_value)
    if name in {"o_ii", "oii", "o2", "o+", "o_2"}:
        return float(hbeta * 9.36 * t**0.44 * abundance_value)
    if name in {"o_iii", "oiii", "o3", "o++", "o_3"}:
        return float(hbeta * 12.4 * t**0.79 * abundance_value)
    raise ValueError("recombination auroral correction is implemented only for 'n_ii', 'o_ii', and 'o_iii'.")


def _as_wave_list(wave: float | Sequence[float]) -> list[float]:
    if isinstance(wave, (str, bytes)):
        return [float(wave)]
    try:
        return [float(w) for w in wave]  # type: ignore[arg-type]
    except TypeError:
        return [float(wave)]  # type: ignore[arg-type]


def _term_matches_wave(term: str, wave: float | Sequence[float], tolerance: float = 5.0) -> bool:
    try:
        term_value = float(_normalize_flux_key(term))
    except Exception:
        return False
    for w in _as_wave_list(wave):
        if abs(term_value - float(w)) <= float(tolerance):
            return True
    return False


def _apply_recombination_correction_to_fluxes(
    wave_ratio: str,
    line_fluxes: dict[str, Any],
    correction_flux: float,
    *,
    auroral_wave: float | Sequence[float],
    wave_tolerance: float = 5.0,
) -> dict[str, Any]:
    """Return a copy of line_fluxes with auroral recombination removed.

    For [O II] the correction is for the summed 7320+7330 auroral blend.  If
    both lines are present separately, the total recombination contribution is
    distributed over the matching terms in proportion to their observed fluxes.
    """

    num_terms, den_terms = _split_ratio_terms(wave_ratio)
    if not any(_term_matches_wave(t, auroral_wave, wave_tolerance) for t in num_terms + den_terms):
        raise ValueError(
            f"auroral_wave={auroral_wave!r} is not present in wave_ratio={wave_ratio!r}; "
            "cannot apply recombination correction."
        )
    corrected = dict(line_fluxes)
    auroral_terms = [t for t in num_terms + den_terms if _term_matches_wave(t, auroral_wave, wave_tolerance)]
    if not auroral_terms:
        raise ValueError("no auroral term found in wave_ratio.")

    matched: list[tuple[Any, Any, float]] = []
    seen_keys: set[Any] = set()
    for token in auroral_terms:
        token_norm = _normalize_flux_key(token)
        spec_key = None
        spec_value = None
        for key, val in line_fluxes.items():
            key_norm = _normalize_flux_key(key)
            if key_norm == token_norm:
                spec_key, spec_value = key, val
                break
            try:
                if abs(float(key_norm) - float(token_norm)) <= wave_tolerance:
                    spec_key, spec_value = key, val
                    break
            except Exception:
                pass
        if spec_key is None:
            spec_value = _find_flux_spec(line_fluxes, token)
            spec_key = token
        if spec_key in seen_keys:
            continue
        value, _err_m, _err_p = _parse_flux_spec(spec_value)
        matched.append((spec_key, spec_value, value))
        seen_keys.add(spec_key)

    total_auroral_flux = sum(value for _key, _spec, value in matched)
    if total_auroral_flux <= 0.0:
        raise ValueError("auroral-line flux must be positive before recombination correction.")
    corr = float(correction_flux)
    if corr >= total_auroral_flux:
        raise ValueError(
            "recombination correction is larger than or equal to the auroral-line flux; "
            f"auroral flux={total_auroral_flux:g}, correction={corr:g}."
        )

    for spec_key, spec_value, value in matched:
        share = corr * value / total_auroral_flux
        new_value = value - share
        if new_value <= 0.0:
            raise ValueError(
                "recombination correction is larger than or equal to an auroral-line flux; "
                f"auroral flux={value:g}, correction share={share:g}."
            )
        if isinstance(spec_value, dict):
            new_spec = dict(spec_value)
            if "value" in new_spec:
                new_spec["value"] = new_value
            elif "flux" in new_spec:
                new_spec["flux"] = new_value
            elif "intensity" in new_spec:
                new_spec["intensity"] = new_value
            else:
                new_spec["value"] = new_value
        elif isinstance(spec_value, (tuple, list, np.ndarray)):
            vals = list(spec_value)
            vals[0] = new_value
            new_spec = tuple(vals) if isinstance(spec_value, tuple) else vals
        else:
            new_spec = new_value
        corrected[spec_key] = new_spec
    return corrected


def _apply_recombination_correction_to_ratio(
    wave_ratio: str,
    line_flux_ratio: float,
    correction_flux: float,
    *,
    auroral_wave: float | Sequence[float],
    numerator_flux: float | None = None,
    denominator_flux: float | None = None,
    wave_tolerance: float = 5.0,
) -> float:
    """Apply an auroral-line correction to a precomputed line ratio.

    If the auroral line is in the numerator, ``denominator_flux`` is required
    and the corrected ratio is ``ratio - correction/denominator_flux``.  If the
    auroral line is in the denominator, ``numerator_flux`` is required and the
    corrected ratio is ``numerator_flux / (denominator_flux - correction)``;
    ``denominator_flux`` is inferred from ``numerator_flux / ratio`` when not
    supplied.
    """

    num_terms, den_terms = _split_ratio_terms(wave_ratio)
    in_num = any(_term_matches_wave(t, auroral_wave, wave_tolerance) for t in num_terms)
    in_den = any(_term_matches_wave(t, auroral_wave, wave_tolerance) for t in den_terms)
    if in_num and in_den:
        raise ValueError("auroral line appears in both numerator and denominator.")
    if not in_num and not in_den:
        raise ValueError(
            f"auroral_wave={auroral_wave!r} is not present in wave_ratio={wave_ratio!r}; "
            "cannot apply recombination correction."
        )
    ratio = float(line_flux_ratio)
    corr = float(correction_flux)
    if in_num:
        if denominator_flux is None:
            raise ValueError("denominator_flux is required when correcting an auroral line in the ratio numerator.")
        den = float(denominator_flux)
        if den <= 0.0:
            raise ValueError("denominator_flux must be positive.")
        corrected = ratio - corr / den
    else:
        if numerator_flux is None and denominator_flux is None:
            raise ValueError("numerator_flux or denominator_flux is required when correcting an auroral line in the ratio denominator.")
        if denominator_flux is None:
            num = float(numerator_flux)
            if ratio <= 0.0:
                raise ValueError("line_flux_ratio must be positive to infer denominator_flux.")
            den = num / ratio
        else:
            den = float(denominator_flux)
            num = ratio * den if numerator_flux is None else float(numerator_flux)
        corrected_den = den - corr
        if corrected_den <= 0.0:
            raise ValueError(
                "recombination correction is larger than or equal to the auroral-line denominator flux; "
                f"auroral flux={den:g}, correction={corr:g}."
            )
        corrected = num / corrected_den
    if corrected <= 0.0 or not np.isfinite(corrected):
        raise ValueError(f"recombination-corrected line ratio is invalid: {corrected!r}.")
    return float(corrected)


def _normalize_recombination_correction(
    recombination_correction: str | dict[str, Any] | None,
    ion_name: str | None,
) -> dict[str, Any] | None:
    if recombination_correction is None or recombination_correction is False:
        return None
    if isinstance(recombination_correction, str):
        name = recombination_correction.strip().lower()
        if name in {"none", "false", "off", "no"}:
            return None
        if name not in {"liu2000", "auto", "auroral"}:
            raise ValueError("recombination_correction must be None, 'liu2000', 'auto', or a mapping.")
        return {"ion": ion_name, "method": "liu2000"}
    if isinstance(recombination_correction, dict):
        out = dict(recombination_correction)
        out.setdefault("ion", ion_name)
        out.setdefault("method", "liu2000")
        return out
    raise TypeError("recombination_correction must be None, a string, or a mapping.")


def _recombination_correction_flux_from_config(config: dict[str, Any]) -> tuple[float, float, dict[str, Any]]:
    method = str(config.get("method", "liu2000")).strip().lower()
    if method not in {"liu2000", "auto", "auroral"}:
        raise ValueError("only the Liu et al. (2000) auroral recombination correction is currently supported.")
    ion = config.get("ion")
    if ion is None:
        raise ValueError("recombination_correction requires an ion name ('n_ii', 'o_ii', or 'o_iii').")
    ion_norm = str(ion).strip().lower().replace(" ", "_").replace("-", "_")
    if "temperature" in config:
        temperature = float(config["temperature"])
    elif "te" in config:
        temperature = float(config["te"])
    elif "orl_temperature" in config:
        temperature = float(config["orl_temperature"])
    else:
        raise ValueError("recombination_correction requires 'temperature' or 'orl_temperature' in K.")
    abundance = config.get("abundance", config.get("ion_abundance", config.get("orl_abundance")))
    if abundance is None:
        abundance = config.get("n2_abundance", config.get("o2_abundance", config.get("o3_abundance")))
    if abundance is None:
        raise ValueError("recombination_correction requires an ORL abundance ratio via 'abundance'.")
    hbeta_flux = float(config.get("hbeta_flux", config.get("hbeta", 1.0)))
    correction = recombination_auroral_contribution(ion_norm, temperature, float(abundance), hbeta_flux=hbeta_flux)
    if "auroral_wave" in config:
        raw_wave = config["auroral_wave"]
        auroral_wave = _as_wave_list(raw_wave) if isinstance(raw_wave, (list, tuple, np.ndarray)) else float(raw_wave)
    elif "auroral_waves" in config:
        auroral_wave = _as_wave_list(config["auroral_waves"])
    elif ion_norm in {"n_ii", "nii", "n2", "n+", "n_2"}:
        auroral_wave = 5755.0
    elif ion_norm in {"o_ii", "oii", "o2", "o+", "o_2"}:
        auroral_wave = [7320.0, 7330.0]
    elif ion_norm in {"o_iii", "oiii", "o3", "o++", "o_3"}:
        auroral_wave = 4363.0
    else:
        raise ValueError("auroral_wave is required for this recombination correction ion.")
    info = {
        "method": "liu2000",
        "ion": ion_norm,
        "temperature": temperature,
        "abundance": float(abundance),
        "hbeta_flux": hbeta_flux,
        "auroral_wave": auroral_wave,
        "correction_flux": correction,
    }
    return correction, auroral_wave, info


def _normalize_sample_distribution(sample_distribution: str | None) -> str:
    """Normalize Monte Carlo line-flux sampling distribution names."""

    name = "normal" if sample_distribution is None else str(sample_distribution).strip().lower()
    aliases = {
        "gaussian": "normal",
        "gauss": "normal",
        "norm": "normal",
        "uniform_range": "uniform",
        "flat": "uniform",
        "box": "uniform",
    }
    name = aliases.get(name, name)
    if name not in {"normal", "uniform"}:
        raise ValueError("sample_distribution must be 'normal' or 'uniform'.")
    return name


def _percentiles_from_ci(ci: float | None) -> tuple[float, float, float]:
    """Return lower/median/upper percentiles for a central confidence interval."""

    c = 68.0 if ci is None else float(ci)
    if not (0.0 < c < 100.0):
        raise ValueError("ci must be between 0 and 100.")
    tail = 0.5 * (100.0 - c)
    return tail, 50.0, 100.0 - tail


def _draw_flux_samples(
    wave_ratio: str,
    line_fluxes: dict[str, Any],
    nsample: int,
    rng: np.random.Generator,
    *,
    clip_positive: bool = True,
    sample_distribution: str = "normal",
) -> tuple[float, np.ndarray]:
    """Draw line-flux-level samples and return nominal ratio plus ratio samples.

    The default ``sample_distribution="normal"`` treats quoted errors as
    Gaussian 1-sigma uncertainties.  ``sample_distribution="uniform"``
    samples uniformly from ``value-err_minus`` to ``value+err_plus`` and is
    useful for reproducing papers that propagate line-flux errors with flat
    ranges.
    """

    distribution = _normalize_sample_distribution(sample_distribution)
    num_terms, den_terms = _split_ratio_terms(wave_ratio)
    all_terms = list(dict.fromkeys(num_terms + den_terms))
    samples: dict[str, np.ndarray] = {}
    for term in all_terms:
        value, err_m, err_p = _parse_flux_spec(_find_flux_spec(line_fluxes, term))
        if err_m == 0.0 and err_p == 0.0:
            arr = np.full(int(nsample), value, dtype=float)
        elif distribution == "uniform":
            arr = rng.uniform(value - err_m, value + err_p, int(nsample))
        elif abs(err_m - err_p) <= 1e-30:
            arr = rng.normal(value, err_p, int(nsample))
        else:
            # Split-normal approximation for asymmetric published errors.
            z = rng.normal(0.0, 1.0, int(nsample))
            arr = value + np.where(z < 0.0, z * err_m, z * err_p)
        if clip_positive:
            tiny = max(abs(value), 1.0) * 1e-30
            arr = np.clip(arr, tiny, np.inf)
        samples[term] = arr
    num = sum(samples[t] for t in num_terms)
    den = sum(samples[t] for t in den_terms)
    ratio_samples = num / den
    nominal = _line_flux_ratio_from_fluxes(wave_ratio, line_fluxes)
    return nominal, ratio_samples


def _draw_scalar_samples(
    spec,
    nsample: int,
    rng: np.random.Generator,
    *,
    clip_positive: bool = True,
    sample_distribution: str = "normal",
) -> tuple[float, np.ndarray]:
    """Draw samples for one scalar measured quantity.

    ``spec`` may be a value, ``(value, err)``, ``(value, err_minus, err_plus)``,
    or a dictionary accepted by :func:`_parse_flux_spec`.
    """

    distribution = _normalize_sample_distribution(sample_distribution)
    value, err_m, err_p = _parse_flux_spec(spec)
    if err_m == 0.0 and err_p == 0.0:
        arr = np.full(int(nsample), value, dtype=float)
    elif distribution == "uniform":
        arr = rng.uniform(value - err_m, value + err_p, int(nsample))
    elif abs(err_m - err_p) <= 1e-30:
        arr = rng.normal(value, err_p, int(nsample))
    else:
        z = rng.normal(0.0, 1.0, int(nsample))
        arr = value + np.where(z < 0.0, z * err_m, z * err_p)
    if clip_positive:
        tiny = max(abs(value), 1.0) * 1e-30
        arr = np.clip(arr, tiny, np.inf)
    return float(value), arr


def _summarize_samples(samples, unit=None, ratio=None, ratio_samples=None, info=None, ci: float | None = 68.0) -> DiagnosticResult:
    arr = np.asarray(samples, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return DiagnosticResult(value=np.nan, err_minus=np.nan, err_plus=np.nan, unit=unit, samples=np.asarray(samples), ratio=ratio, ratio_samples=ratio_samples, info=info)
    p_lo, p_mid, p_hi = _percentiles_from_ci(ci)
    p16, p50, p84 = np.percentile(arr, [p_lo, p_mid, p_hi])
    return DiagnosticResult(
        value=float(p50),
        err_minus=float(p50 - p16),
        err_plus=float(p84 - p50),
        unit=unit,
        samples=np.asarray(samples, dtype=float),
        ratio=ratio,
        ratio_samples=ratio_samples,
        info=info,
    )


def _sample_auxiliary(
    value,
    nsample: int,
    rng: np.random.Generator,
    *,
    clip_positive: bool = True,
    sample_distribution: str = "normal",
):
    """Draw samples for an auxiliary MC quantity such as Te or ne.

    ``value`` may be a scalar, a :class:`DiagnosticResult`, or the same
    uncertainty specifications accepted by scalar flux samplers: ``(value,
    err)``, ``(value, err_minus, err_plus)``, or a mapping with ``value`` and
    error fields.  DiagnosticResult samples are resampled with replacement so
    abundance MC can propagate previously computed Te/ne distributions.
    """

    if isinstance(value, DiagnosticResult):
        if value.samples is not None and len(value.samples) > 0:
            arr = np.asarray(value.samples, dtype=float)
            idx = rng.integers(0, len(arr), int(nsample))
            out = arr[idx]
            if clip_positive:
                tiny = max(abs(float(value.value)), 1.0) * 1e-30
                out = np.clip(out, tiny, np.inf)
            return out
        sigma = 0.0
        if value.err_minus is not None and value.err_plus is not None:
            sigma = 0.5 * (abs(float(value.err_minus)) + abs(float(value.err_plus)))
        if sigma > 0.0:
            _, out = _draw_scalar_samples(
                (float(value.value), sigma),
                int(nsample),
                rng,
                clip_positive=clip_positive,
                sample_distribution=sample_distribution,
            )
            return out
        return np.full(int(nsample), float(value.value), dtype=float)

    if isinstance(value, dict) or isinstance(value, (tuple, list, np.ndarray)):
        _, out = _draw_scalar_samples(
            value,
            int(nsample),
            rng,
            clip_positive=clip_positive,
            sample_distribution=sample_distribution,
        )
        return out

    return np.full(int(nsample), float(value), dtype=float)


def _solve_log_grid(func, lo: float, hi: float, target: float, n_iter: int = 80, guess: float | None = None) -> float:
    xs = np.logspace(np.log10(lo), np.log10(hi), 200)
    ys = np.array([func(x) for x in xs], dtype=float) - target
    ok = np.isfinite(ys)
    xs, ys = xs[ok], ys[ok]
    if len(xs) < 2:
        return np.nan
    roots: list[float] = []
    for i in range(len(xs) - 1):
        if ys[i] == 0:
            roots.append(float(xs[i]))
            continue
        if ys[i] * ys[i + 1] <= 0:
            a, b = float(xs[i]), float(xs[i + 1])
            fa = float(ys[i])
            for _ in range(n_iter):
                m = (a * b) ** 0.5
                fm = float(func(m) - target)
                if fa * fm <= 0:
                    b = m
                else:
                    a = m
                    fa = fm
            roots.append(float((a * b) ** 0.5))
    if roots:
        if guess is not None and np.isfinite(guess) and guess > 0:
            lg = np.log10(float(guess))
            return float(min(roots, key=lambda r: abs(np.log10(r) - lg)))
        return float(roots[0])
    idx = int(np.nanargmin(np.abs(ys)))
    if guess is not None and np.isfinite(guess) and guess > 0:
        # If no crossing is bracketed, search a narrow neighborhood around the
        # supplied guess first.  This is useful for cross diagnostics where very
        # low-temperature extrapolation artifacts can otherwise dominate.
        lg = np.log10(float(guess))
        mask = np.abs(np.log10(xs) - lg) <= 1.0
        if np.any(mask):
            loc = np.nanargmin(np.abs(ys[mask]))
            return float(xs[mask][int(loc)])
    return float(xs[idx])




def _normalize_diag_solver(diag_solver: str | None = None, solver: str | None = None) -> str:
    """Normalize diagnostic/root-solver names."""

    if diag_solver is not None and solver is not None and str(diag_solver).lower() != str(solver).lower():
        raise ValueError("diag_solver and solver were both supplied but do not match.")
    name = diag_solver if diag_solver is not None else solver
    name = "grid" if name is None else str(name).lower()
    aliases = {
        "default": "grid",
        "log_grid": "grid",
        "loggrid": "grid",
        "old": "grid",
        "pyneb": "equib",
        "pyequib": "equib",
        "coarse": "equib",
        "coarse_to_fine": "equib",
    }
    name = aliases.get(name, name)
    if name not in {"grid", "equib", "cpp", "cpp_fast", "f90", "f90_fast"}:
        raise ValueError("Unknown diagnostic solver {!r}; use 'grid', 'equib', 'cpp', 'cpp_fast', 'f90', or 'f90_fast'.".format(name))
    return name


def _is_mc_error_method(error_method: str | None) -> bool:
    """Return True for Monte Carlo uncertainty-propagation requests."""

    return error_method is not None and str(error_method).lower() in {"mc", "mcmc", "montecarlo", "monte_carlo"}


def _default_mc_diag_solver(diag_solver_name: str, diag_solver: str | None = None, solver: str | None = None, error_method: str | None = None) -> str:
    """Use the compiled C++ MC backend by default for MC diagnostics.

    Deterministic scalar diagnostics keep their normal default.  For
    ``error_method='mc'`` the public default is ``diag_solver='cpp_fast'``
    unless the user explicitly selected another solver.  The compiled path
    raises a clear RuntimeError if the compiled backend is missing or unusable.
    """

    if _is_mc_error_method(error_method) and diag_solver is None and solver is None:
        return "cpp_fast"
    return diag_solver_name


def _solve_equib_style(
    func,
    lo: float,
    hi: float,
    target: float,
    *,
    n_sample: int = 4,
    n_iter: int = 9,
    guess: float | None = None,
) -> float:
    """Fast pyEQUIB-style coarse-to-fine logarithmic bracket search."""

    lo = float(lo)
    hi = float(hi)
    target = float(target)
    if lo <= 0 or hi <= lo:
        return np.nan

    best_x = np.nan
    best_abs = np.inf
    roots: list[float] = []
    intervals: list[tuple[float, float, float]] = [(lo, hi, np.nan)]
    ns = max(int(n_sample), 3)

    for _ in range(max(int(n_iter), 1)):
        new_intervals: list[tuple[float, float, float]] = []
        for a0, b0, _old in intervals:
            xs = np.logspace(np.log10(a0), np.log10(b0), ns)
            ys = []
            for x in xs:
                try:
                    y = float(func(float(x)) - target)
                except Exception:
                    y = np.nan
                ys.append(y)
                if np.isfinite(y) and abs(y) < best_abs:
                    best_abs = abs(y)
                    best_x = float(x)
            for i in range(len(xs) - 1):
                y0 = ys[i]
                y1 = ys[i + 1]
                if not (np.isfinite(y0) and np.isfinite(y1)):
                    continue
                if y0 == 0.0:
                    roots.append(float(xs[i]))
                elif y0 * y1 <= 0:
                    new_intervals.append((float(xs[i]), float(xs[i + 1]), y0))
        if not new_intervals:
            break
        intervals = new_intervals

    if intervals:
        # Geometric midpoint of all remaining sign-change intervals.
        roots.extend([(a * b) ** 0.5 for a, b, _ in intervals])
    if roots:
        if guess is not None and np.isfinite(guess) and guess > 0:
            lg = np.log10(float(guess))
            return float(min(roots, key=lambda r: abs(np.log10(r) - lg)))
        return float(roots[0])
    return float(best_x) if np.isfinite(best_x) else np.nan


def _solve_diagnostic(func, lo: float, hi: float, target: float, *, guess: float | None, diag_solver: str, n_iter: int = 80) -> float:
    if diag_solver in {"equib", "cpp", "cpp_fast", "f90", "f90_fast"}:
        return _solve_equib_style(func, lo, hi, target, guess=guess)
    return _solve_log_grid(func, lo, hi, target, n_iter=n_iter, guess=guess)


def _load_atomic_data(ion_name: str, level_num: int | None = None, root: str | None = None):
    from . import io
    elj = io.read_elj(ion_name, root=root, level_num=level_num)
    aij = io.read_aij(ion_name, root=root, level_num=level_num)
    omij = io.read_omij(ion_name, root=root, level_num=level_num)
    return elj, omij, aij


def _radiative_rate_matrix(aij_data: dict[str, Any], nlevels: int | None = None) -> np.ndarray:
    """Return density-independent radiative rates as a zero-based rate matrix."""

    A_lower_upper = np.asarray(aij_data["aij"], dtype=float)
    n = int(nlevels or A_lower_upper.shape[0])
    A_lower_upper = A_lower_upper[:n, :n]
    R = np.zeros((n, n), dtype=float)
    for lower in range(n):
        for upper in range(n):
            aval = float(A_lower_upper[lower, upper])
            if aval > 0.0:
                R[upper, lower] += aval
    return R


def _line_weight_vector(
    levels: str | Sequence[int],
    elj_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None = None,
) -> np.ndarray:
    """Return per-level emissivity weights for a transition group."""

    A = np.asarray(aij_data["aij"], dtype=float)
    n = int(nlevels or A.shape[0])
    coeff = np.zeros(n, dtype=float)
    for lower, upper in levels_to_pairs(levels):
        if lower < 1 or upper < 1 or lower > A.shape[0] or upper > A.shape[1] or upper > n:
            continue
        aval = float(A[lower - 1, upper - 1])
        if aval <= 0.0:
            continue
        wave = wavelength_for_pair(aij_data, lower, upper)
        if not np.isfinite(wave) or wave <= 0.0:
            e = np.asarray(elj_data["ej"], dtype=float)
            de = float(e[upper - 1] - e[lower - 1])
            wave = 1.0e8 / de if de > 0 else np.nan
        if np.isfinite(wave) and wave > 0.0:
            coeff[upper - 1] += aval * HC_ERG_A / wave
    return coeff


def _solve_density_cpp(
    *,
    temperature: float,
    target_ratio: float,
    upper_levels: str | Sequence[int],
    lower_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None,
    dens_min: float,
    dens_max: float,
    density_guess: float | None,
) -> float:
    """Solve a density diagnostic with the optional C++ coarse-to-fine loop."""

    from . import cpp_backend

    n = int(nlevels or np.asarray(aij_data["aij"]).shape[0])
    radiative = _radiative_rate_matrix(aij_data, nlevels=n)
    coll_per_density = collisional_rate_matrix(float(temperature), 1.0, elj_data, omij_data, nlevels=n)
    numerator = _line_weight_vector(upper_levels, elj_data, aij_data, nlevels=n)
    denominator = _line_weight_vector(lower_levels, elj_data, aij_data, nlevels=n)
    value, _ratio = cpp_backend.solve_density_equib(
        radiative,
        coll_per_density,
        numerator,
        denominator,
        float(target_ratio),
        float(dens_min),
        float(dens_max),
        density_guess=1000.0 if density_guess is None else float(density_guess),
    )
    return float(value)


def _solve_density_f90(
    *,
    temperature: float,
    target_ratio: float,
    upper_levels: str | Sequence[int],
    lower_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None,
    dens_min: float,
    dens_max: float,
    density_guess: float | None,
) -> float:
    """Solve a density diagnostic with the optional Fortran coarse-to-fine loop."""

    from . import f90_backend

    n = int(nlevels or np.asarray(aij_data["aij"]).shape[0])
    radiative = _radiative_rate_matrix(aij_data, nlevels=n)
    coll_per_density = collisional_rate_matrix(float(temperature), 1.0, elj_data, omij_data, nlevels=n)
    numerator = _line_weight_vector(upper_levels, elj_data, aij_data, nlevels=n)
    denominator = _line_weight_vector(lower_levels, elj_data, aij_data, nlevels=n)
    value, _ratio = f90_backend.solve_density_equib(
        radiative,
        coll_per_density,
        numerator,
        denominator,
        float(target_ratio),
        float(dens_min),
        float(dens_max),
        density_guess=1000.0 if density_guess is None else float(density_guess),
    )
    return float(value)


def _solve_temperature_cpp_fast(
    *,
    density: float,
    target_ratio: float,
    upper_levels: str | Sequence[int],
    lower_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None,
    temp_min: float,
    temp_max: float,
    temperature_guess: float | None,
) -> float:
    """Solve a temperature diagnostic with the full C++ coarse-to-fine loop."""

    from . import cpp_backend

    n = int(nlevels or np.asarray(aij_data["aij"]).shape[0])
    radiative = _radiative_rate_matrix(aij_data, nlevels=n)
    numerator = _line_weight_vector(upper_levels, elj_data, aij_data, nlevels=n)
    denominator = _line_weight_vector(lower_levels, elj_data, aij_data, nlevels=n)
    level_g = np.asarray(elj_data["g"], dtype=float)[:n]
    level_energy = np.asarray(elj_data["ej"], dtype=float)[:n]
    level1 = np.asarray(omij_data.get("level1", []), dtype=np.int32)
    level2 = np.asarray(omij_data.get("level2", []), dtype=np.int32)
    temperatures = np.asarray(omij_data.get("temperature", []), dtype=float)
    strengths = np.asarray(omij_data.get("strength", []), dtype=float)
    if level1.size == 0 or level2.size == 0 or temperatures.size == 0 or strengths.size == 0:
        raise RuntimeError("C++ fast temperature solver requires tabulated collision strengths")
    mask = (level1 >= 1) & (level1 <= n) & (level2 >= 1) & (level2 <= n)
    level1 = np.ascontiguousarray(level1[mask], dtype=np.int32)
    level2 = np.ascontiguousarray(level2[mask], dtype=np.int32)
    strengths = np.ascontiguousarray(strengths[mask, :], dtype=float)
    value, _ratio = cpp_backend.solve_temperature_equib(
        radiative,
        level_g,
        level_energy,
        level1,
        level2,
        temperatures,
        strengths,
        numerator,
        denominator,
        float(target_ratio),
        float(density),
        float(temp_min),
        float(temp_max),
        temp_guess=10000.0 if temperature_guess is None else float(temperature_guess),
    )
    return float(value)


def _solve_temperature_f90_fast(
    *,
    density: float,
    target_ratio: float,
    upper_levels: str | Sequence[int],
    lower_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None,
    temp_min: float,
    temp_max: float,
    temperature_guess: float | None,
) -> float:
    """Solve a temperature diagnostic with the full Fortran coarse-to-fine loop."""

    from . import f90_backend

    n = int(nlevels or np.asarray(aij_data["aij"]).shape[0])
    radiative = _radiative_rate_matrix(aij_data, nlevels=n)
    numerator = _line_weight_vector(upper_levels, elj_data, aij_data, nlevels=n)
    denominator = _line_weight_vector(lower_levels, elj_data, aij_data, nlevels=n)
    level_g = np.asarray(elj_data["g"], dtype=float)[:n]
    level_energy = np.asarray(elj_data["ej"], dtype=float)[:n]
    level1 = np.asarray(omij_data.get("level1", []), dtype=np.int32)
    level2 = np.asarray(omij_data.get("level2", []), dtype=np.int32)
    temperatures = np.asarray(omij_data.get("temperature", []), dtype=float)
    strengths = np.asarray(omij_data.get("strength", []), dtype=float)
    if level1.size == 0 or level2.size == 0 or temperatures.size == 0 or strengths.size == 0:
        raise RuntimeError("Fortran fast temperature solver requires tabulated collision strengths")
    mask = (level1 >= 1) & (level1 <= n) & (level2 >= 1) & (level2 <= n)
    level1 = np.ascontiguousarray(level1[mask], dtype=np.int32)
    level2 = np.ascontiguousarray(level2[mask], dtype=np.int32)
    strengths = np.ascontiguousarray(strengths[mask, :], dtype=float)
    value, _ratio = f90_backend.solve_temperature_equib(
        radiative,
        level_g,
        level_energy,
        level1,
        level2,
        temperatures,
        strengths,
        numerator,
        denominator,
        float(target_ratio),
        float(density),
        float(temp_min),
        float(temp_max),
        temp_guess=10000.0 if temperature_guess is None else float(temperature_guess),
    )
    return float(value)




def _fast_temperature_arrays(
    *,
    upper_levels: str | Sequence[int],
    lower_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None,
):
    """Prepare shared arrays for compiled temperature/density MC solvers."""

    n = int(nlevels or np.asarray(aij_data["aij"]).shape[0])
    radiative = _radiative_rate_matrix(aij_data, nlevels=n)
    numerator = _line_weight_vector(upper_levels, elj_data, aij_data, nlevels=n)
    denominator = _line_weight_vector(lower_levels, elj_data, aij_data, nlevels=n)
    level_g = np.asarray(elj_data["g"], dtype=float)[:n]
    level_energy = np.asarray(elj_data["ej"], dtype=float)[:n]
    level1 = np.asarray(omij_data.get("level1", []), dtype=np.int32)
    level2 = np.asarray(omij_data.get("level2", []), dtype=np.int32)
    temperatures = np.asarray(omij_data.get("temperature", []), dtype=float)
    strengths = np.asarray(omij_data.get("strength", []), dtype=float)
    if level1.size == 0 or level2.size == 0 or temperatures.size == 0 or strengths.size == 0:
        raise RuntimeError("compiled MC solver requires tabulated collision strengths")
    mask = (level1 >= 1) & (level1 <= n) & (level2 >= 1) & (level2 <= n)
    return (
        radiative,
        level_g,
        level_energy,
        np.ascontiguousarray(level1[mask], dtype=np.int32),
        np.ascontiguousarray(level2[mask], dtype=np.int32),
        temperatures,
        np.ascontiguousarray(strengths[mask, :], dtype=float),
        numerator,
        denominator,
    )


def _solve_temperature_mc_compiled(
    *,
    backend: str,
    ratio_samples,
    density_samples,
    upper_levels: str | Sequence[int],
    lower_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None,
    temp_min: float,
    temp_max: float,
    temperature_guess: float | None,
):
    arrays = _fast_temperature_arrays(
        upper_levels=upper_levels, lower_levels=lower_levels,
        elj_data=elj_data, omij_data=omij_data, aij_data=aij_data, nlevels=nlevels
    )
    mod = __import__(f"chianti_tools.{backend}_backend", fromlist=["solve_temperature_mc"])
    values, solved_ratios, failures = mod.solve_temperature_mc(
        *arrays,
        np.asarray(ratio_samples, dtype=float),
        np.asarray(density_samples, dtype=float),
        float(temp_min),
        float(temp_max),
        temp_guess=10000.0 if temperature_guess is None else float(temperature_guess),
    )
    return values, solved_ratios, failures


def _solve_density_mc_compiled(
    *,
    backend: str,
    ratio_samples,
    temperature_samples,
    upper_levels: str | Sequence[int],
    lower_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None,
    dens_min: float,
    dens_max: float,
    density_guess: float | None,
):
    arrays = _fast_temperature_arrays(
        upper_levels=upper_levels, lower_levels=lower_levels,
        elj_data=elj_data, omij_data=omij_data, aij_data=aij_data, nlevels=nlevels
    )
    mod = __import__(f"chianti_tools.{backend}_backend", fromlist=["solve_density_mc"])
    values, solved_ratios, failures = mod.solve_density_mc(
        *arrays,
        np.asarray(ratio_samples, dtype=float),
        np.asarray(temperature_samples, dtype=float),
        float(dens_min),
        float(dens_max),
        density_guess=1000.0 if density_guess is None else float(density_guess),
    )
    return values, solved_ratios, failures



def _solve_abundance_compiled(
    *,
    backend: str,
    temperature: float,
    density: float,
    atomic_levels: str | Sequence[int],
    line_hbeta_ratio: float,
    hbeta_emissivity: float,
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None,
):
    """Solve one CEL abundance with a compiled scalar abundance backend."""

    n = int(nlevels or np.asarray(aij_data["aij"]).shape[0])
    radiative = _radiative_rate_matrix(aij_data, nlevels=n)
    line_coeff = _line_weight_vector(atomic_levels, elj_data, aij_data, nlevels=n)
    level_g = np.asarray(elj_data["g"], dtype=float)[:n]
    level_energy = np.asarray(elj_data["ej"], dtype=float)[:n]
    level1 = np.asarray(omij_data.get("level1", []), dtype=np.int32)
    level2 = np.asarray(omij_data.get("level2", []), dtype=np.int32)
    temperatures = np.asarray(omij_data.get("temperature", []), dtype=float)
    strengths = np.asarray(omij_data.get("strength", []), dtype=float)
    if level1.size == 0 or level2.size == 0 or temperatures.size == 0 or strengths.size == 0:
        raise RuntimeError("compiled abundance solver requires tabulated collision strengths")
    mask = (level1 >= 1) & (level1 <= n) & (level2 >= 1) & (level2 <= n)
    mod = __import__(f"chianti_tools.{backend}_backend", fromlist=["solve_abundance"])
    return mod.solve_abundance(
        radiative,
        level_g,
        level_energy,
        np.ascontiguousarray(level1[mask], dtype=np.int32),
        np.ascontiguousarray(level2[mask], dtype=np.int32),
        temperatures,
        np.ascontiguousarray(strengths[mask, :], dtype=float),
        line_coeff,
        float(temperature),
        float(density),
        float(line_hbeta_ratio),
        float(hbeta_emissivity),
    )



def _solve_abundance_mc_compiled(
    *,
    backend: str,
    temperature_samples,
    density_samples,
    line_flux_samples,
    hbeta_flux_samples,
    hbeta_emissivity_samples,
    atomic_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    nlevels: int | None,
    summary_only: bool = False,
    ci: float | None = 68.0,
):
    """Solve CEL abundance MC samples with a compiled loop backend."""

    n = int(nlevels or np.asarray(aij_data["aij"]).shape[0])
    radiative = _radiative_rate_matrix(aij_data, nlevels=n)
    line_coeff = _line_weight_vector(atomic_levels, elj_data, aij_data, nlevels=n)
    level_g = np.asarray(elj_data["g"], dtype=float)[:n]
    level_energy = np.asarray(elj_data["ej"], dtype=float)[:n]
    level1 = np.asarray(omij_data.get("level1", []), dtype=np.int32)
    level2 = np.asarray(omij_data.get("level2", []), dtype=np.int32)
    temperatures = np.asarray(omij_data.get("temperature", []), dtype=float)
    strengths = np.asarray(omij_data.get("strength", []), dtype=float)
    if level1.size == 0 or level2.size == 0 or temperatures.size == 0 or strengths.size == 0:
        raise RuntimeError("compiled abundance MC solver requires tabulated collision strengths")
    mask = (level1 >= 1) & (level1 <= n) & (level2 >= 1) & (level2 <= n)
    if summary_only:
        mod = __import__(f"chianti_tools.{backend}_backend", fromlist=["solve_abundance_mc_summary"])
        pcts = _percentiles_from_ci(ci)
        return mod.solve_abundance_mc_summary(
            radiative,
            level_g,
            level_energy,
            np.ascontiguousarray(level1[mask], dtype=np.int32),
            np.ascontiguousarray(level2[mask], dtype=np.int32),
            temperatures,
            np.ascontiguousarray(strengths[mask, :], dtype=float),
            line_coeff,
            np.asarray(temperature_samples, dtype=float),
            np.asarray(density_samples, dtype=float),
            np.asarray(line_flux_samples, dtype=float),
            np.asarray(hbeta_flux_samples, dtype=float),
            np.asarray(hbeta_emissivity_samples, dtype=float),
            percentiles=pcts,
        )
    mod = __import__(f"chianti_tools.{backend}_backend", fromlist=["solve_abundance_mc"])
    return mod.solve_abundance_mc(
        radiative,
        level_g,
        level_energy,
        np.ascontiguousarray(level1[mask], dtype=np.int32),
        np.ascontiguousarray(level2[mask], dtype=np.int32),
        temperatures,
        np.ascontiguousarray(strengths[mask, :], dtype=float),
        line_coeff,
        np.asarray(temperature_samples, dtype=float),
        np.asarray(density_samples, dtype=float),
        np.asarray(line_flux_samples, dtype=float),
        np.asarray(hbeta_flux_samples, dtype=float),
        np.asarray(hbeta_emissivity_samples, dtype=float),
    )


def _solve_cross_temden_mc_compiled(
    *,
    backend: str,
    temp_ratio_samples,
    dens_ratio_samples,
    temp_upper_levels: str | Sequence[int],
    temp_lower_levels: str | Sequence[int],
    temp_elj_data: dict[str, Any],
    temp_omij_data: dict[str, Any],
    temp_aij_data: dict[str, Any],
    temp_nlevels: int | None,
    dens_upper_levels: str | Sequence[int],
    dens_lower_levels: str | Sequence[int],
    dens_elj_data: dict[str, Any],
    dens_omij_data: dict[str, Any],
    dens_aij_data: dict[str, Any],
    dens_nlevels: int | None,
    temp_min: float,
    temp_max: float,
    temp_guess: float | None,
    dens_min: float,
    dens_max: float,
    density_guess: float | None,
    max_cross_iter: int,
    tol: float,
):
    """Solve coupled Te--ne MC samples with a compiled backend."""

    temp_arrays = _fast_temperature_arrays(
        upper_levels=temp_upper_levels, lower_levels=temp_lower_levels,
        elj_data=temp_elj_data, omij_data=temp_omij_data, aij_data=temp_aij_data, nlevels=temp_nlevels
    )
    dens_arrays = _fast_temperature_arrays(
        upper_levels=dens_upper_levels, lower_levels=dens_lower_levels,
        elj_data=dens_elj_data, omij_data=dens_omij_data, aij_data=dens_aij_data, nlevels=dens_nlevels
    )
    mod = __import__(f"chianti_tools.{backend}_backend", fromlist=["solve_cross_temden_mc"])
    return mod.solve_cross_temden_mc(
        *temp_arrays,
        *dens_arrays,
        np.asarray(temp_ratio_samples, dtype=float),
        np.asarray(dens_ratio_samples, dtype=float),
        float(temp_min), float(temp_max), 10000.0 if temp_guess is None else float(temp_guess),
        float(dens_min), float(dens_max), 1000.0 if density_guess is None else float(density_guess),
        max_cross_iter=int(max_cross_iter), tol=float(tol),
    )


# -----------------------------------------------------------------------------
# He I recombination-line temperature diagnostics
#
# The fitted-ratio approach follows the Benjamin et al. (1999, ApJ, 514, 307)
# analytic He I emissivity formalism as used with the Zhang et al. (2005,
# MNRAS, 358, 457) fitting parameters.  Zhang et al. extended the diagnostic
# to lower temperatures using the Smits (1996, MNRAS, 278, 683) He I
# recombination model together with metastable-level collisional rates.

# He I recombination temperature diagnostics live in rc.py.  These wrappers are
# kept for backward compatibility with earlier chianti-tools releases.

def he_i_temperature_ratio(*args, **kwargs):
    from .rc import he_i_temperature_ratio as _he_i_temperature_ratio
    return _he_i_temperature_ratio(*args, **kwargs)


def calc_he_i_temperature(*args, **kwargs):
    from .rc import calc_he_i_temperature as _calc_he_i_temperature
    return _calc_he_i_temperature(*args, **kwargs)



def calc_temperature(
    ion_or_line_flux_ratio=None,
    line_flux_ratio: float | None = None,
    density: float | DiagnosticResult | None = None,
    line_fluxes: dict[str, Any] | None = None,
    error_method: str | None = None,
    nsample: int = 1000,
    sample_distribution: str = "normal",
    ci: float = 68.0,
    random_seed: int | None = None,
    keep_samples: bool = True,
    clip_positive_fluxes: bool = True,
    upper_levels: str | Sequence[int] | None = None,
    lower_levels: str | Sequence[int] | None = None,
    upper_wave: str | float | Sequence[float] | None = None,
    lower_wave: str | float | Sequence[float] | None = None,
    wave_ratio: str | None = None,
    diagnostic: str | None = None,
    elj_data: dict[str, Any] | None = None,
    omij_data: dict[str, Any] | None = None,
    aij_data: dict[str, Any] | None = None,
    temp_min: float = 100.0,
    temperature_guess: float | None = 10000.0,
    temp_max: float = 1.0e7,
    nlevels: int | None = None,
    level_num: int | None = None,
    root: str | None = None,
    diag_solver: str | None = None,
    solver: str | None = None,
    pop_solver: str | None = None,
    recombination_correction: str | dict[str, Any] | None = None,
    recombination_temperature: float | None = None,
    recombination_abundance: float | None = None,
    recombination_hbeta_flux: float = 1.0,
    recombination_numerator_flux: float | None = None,
    recombination_denominator_flux: float | None = None,
    recombination_auroral_wave: float | None = None,
    recombination_wave_tolerance: float = 5.0,
    return_info: bool = False,
) -> float | DiagnosticResult | dict[str, Any]:
    """Solve electron temperature from a line-ratio diagnostic.

    Wavelength ratios may be supplied either with ``upper_wave``/``lower_wave``
    or with a compact expression such as ``wave_ratio="4363/(5007+4959)"``.

    For temperature diagnostics based on auroral [N II] 5755, [O II] 7320+7330, or [O III] 4363,
    ``recombination_correction`` may be used to subtract the Liu et al. (2000)
    recombination contribution before solving the CEL temperature.  The most
    robust mode is to pass ``line_fluxes``; for precomputed ratios also pass
    the numerator or denominator flux needed to put the correction on the same
    scale as the ratio.
    """

    if nlevels is None:
        nlevels = level_num
    diag_solver_name = _normalize_diag_solver(diag_solver=diag_solver, solver=solver)
    diag_solver_name = _default_mc_diag_solver(diag_solver_name, diag_solver=diag_solver, solver=solver, error_method=error_method)

    if diagnostic is not None:
        from .cel import get_diagnostic
        diag = get_diagnostic(diagnostic)
        if diag["kind"] != "temperature":
            raise ValueError(f"Diagnostic {diagnostic!r} is a {diag['kind']} diagnostic, not a temperature diagnostic.")
        ion_or_line_flux_ratio = diag["ion"]
        wave_ratio = diag["wave_ratio"]
        if nlevels is None:
            nlevels = diag.get("level_num")

    if isinstance(ion_or_line_flux_ratio, str):
        ion_name = ion_or_line_flux_ratio
        if (line_flux_ratio is None and line_fluxes is None) or density is None or ((upper_levels is None or lower_levels is None) and (upper_wave is None or lower_wave is None) and wave_ratio is None):
            raise ValueError("Use calc_temperature('s_ii', line_flux_ratio=..., density=..., upper_levels/lower_levels=..., upper_wave/lower_wave=..., or wave_ratio='4363/(5007+4959)').")
        if elj_data is None or omij_data is None or aij_data is None:
            elj_data, omij_data, aij_data = _load_atomic_data(ion_name, level_num=nlevels, root=root)
    else:
        if line_flux_ratio is None:
            line_flux_ratio = ion_or_line_flux_ratio

    if aij_data is not None and wave_ratio is not None and (upper_levels is None or lower_levels is None):
        upper_levels, lower_levels = level_strings_from_wave_ratio(wave_ratio, aij_data, nlevels=nlevels)
    if aij_data is not None and upper_levels is None and upper_wave is not None:
        upper_levels = levels_from_wavelengths(upper_wave, aij_data, nlevels=nlevels)
    if aij_data is not None and lower_levels is None and lower_wave is not None:
        lower_levels = levels_from_wavelengths(lower_wave, aij_data, nlevels=nlevels)
    recomb_info: dict[str, Any] | None = None
    recomb_config = _normalize_recombination_correction(recombination_correction, ion_name if isinstance(ion_or_line_flux_ratio, str) else None)
    if recomb_config is not None:
        if recombination_temperature is not None:
            recomb_config["temperature"] = recombination_temperature
        if recombination_abundance is not None:
            recomb_config["abundance"] = recombination_abundance
        if recombination_hbeta_flux is not None:
            recomb_config.setdefault("hbeta_flux", recombination_hbeta_flux)
        if recombination_auroral_wave is not None:
            recomb_config["auroral_wave"] = recombination_auroral_wave
        correction_flux, auroral_wave, recomb_info = _recombination_correction_flux_from_config(recomb_config)
        if wave_ratio is None:
            raise ValueError("wave_ratio is required when recombination_correction is supplied.")
        if line_fluxes is not None:
            line_fluxes = _apply_recombination_correction_to_fluxes(
                wave_ratio,
                line_fluxes,
                correction_flux,
                auroral_wave=auroral_wave,
                wave_tolerance=recombination_wave_tolerance,
            )
            # Force recomputation from corrected fluxes.
            line_flux_ratio = None
        elif line_flux_ratio is not None:
            line_flux_ratio = _apply_recombination_correction_to_ratio(
                wave_ratio,
                float(line_flux_ratio),
                correction_flux,
                auroral_wave=auroral_wave,
                numerator_flux=recombination_numerator_flux,
                denominator_flux=recombination_denominator_flux,
                wave_tolerance=recombination_wave_tolerance,
            )

    if line_flux_ratio is None and line_fluxes is not None:
        if wave_ratio is None:
            raise ValueError("wave_ratio is required when line_fluxes are supplied.")
        line_flux_ratio = _line_flux_ratio_from_fluxes(wave_ratio, line_fluxes)
    if line_flux_ratio is None or density is None or upper_levels is None or lower_levels is None:
        raise ValueError("line_flux_ratio or line_fluxes, density, and upper/lower levels, wavelengths, or wave_ratio are required.")
    if elj_data is None or omij_data is None or aij_data is None:
        raise ValueError("elj_data, omij_data, and aij_data are required unless an ion name is supplied.")

    if _is_mc_error_method(error_method):
        if line_fluxes is None:
            raise ValueError("line_fluxes are required for error_method='mc'.")
        rng = np.random.default_rng(random_seed)
        nominal_ratio, ratio_samples = _draw_flux_samples(
            wave_ratio, line_fluxes, int(nsample), rng, clip_positive=clip_positive_fluxes, sample_distribution=sample_distribution
        )
        density_samples = _sample_auxiliary(density, int(nsample), rng)
        if diag_solver_name in {"cpp_fast", "f90", "f90_fast"}:
            try:
                backend = "cpp" if diag_solver_name == "cpp_fast" else "f90"
                values, _solved_ratios, _failures = _solve_temperature_mc_compiled(
                    backend=backend,
                    ratio_samples=ratio_samples,
                    density_samples=density_samples,
                    upper_levels=upper_levels,
                    lower_levels=lower_levels,
                    elj_data=elj_data,
                    omij_data=omij_data,
                    aij_data=aij_data,
                    nlevels=nlevels,
                    temp_min=temp_min,
                    temp_max=temp_max,
                    temperature_guess=temperature_guess,
                )
            except Exception as exc:
                raise RuntimeError(
                    f"diag_solver={diag_solver_name!r} was requested for temperature MC, "
                    "but the compiled CEL backend is missing, unusable, or failed during execution. "
                    "Run chianti_tools.compiled_backend_status() for details."
                ) from exc
        else:
            values = np.empty(int(nsample), dtype=float)
            for i, (rs, dens_i) in enumerate(zip(ratio_samples, density_samples)):
                try:
                    values[i] = calc_temperature(
                        ion_or_line_flux_ratio,
                        line_flux_ratio=float(rs),
                        density=float(dens_i),
                        upper_levels=upper_levels,
                        lower_levels=lower_levels,
                        wave_ratio=wave_ratio,
                        elj_data=elj_data,
                        omij_data=omij_data,
                        aij_data=aij_data,
                        temp_min=temp_min,
                        temperature_guess=temperature_guess,
                        temp_max=temp_max,
                        nlevels=nlevels,
                        diag_solver=diag_solver_name,
                        pop_solver=pop_solver,
                        return_info=False,
                    )
                except Exception:
                    values[i] = np.nan
        res = _summarize_samples(
            values,
            unit="K",
            ratio=float(nominal_ratio),
            ratio_samples=ratio_samples if keep_samples else None,
            info={"diag_solver": diag_solver_name, "pop_solver": pop_solver or "numpy", "nsample": int(nsample), "wave_ratio": wave_ratio, "sample_distribution": _normalize_sample_distribution(sample_distribution), "ci": float(ci), **({"recombination_correction": recomb_info} if recomb_info is not None else {})},
            ci=ci,
        )
        if not keep_samples:
            res.samples = None
        return res

    density_value = _extract_nominal(density)

    if diag_solver_name in {"cpp_fast", "f90", "f90_fast"}:
        try:
            if diag_solver_name == "cpp_fast":
                value = _solve_temperature_cpp_fast(
                    density=float(density_value),
                    target_ratio=float(line_flux_ratio),
                    upper_levels=upper_levels,
                    lower_levels=lower_levels,
                    elj_data=elj_data,
                    omij_data=omij_data,
                    aij_data=aij_data,
                    nlevels=nlevels,
                    temp_min=temp_min,
                    temp_max=temp_max,
                    temperature_guess=temperature_guess,
                )
            else:
                value = _solve_temperature_f90_fast(
                    density=float(density_value),
                    target_ratio=float(line_flux_ratio),
                    upper_levels=upper_levels,
                    lower_levels=lower_levels,
                    elj_data=elj_data,
                    omij_data=omij_data,
                    aij_data=aij_data,
                    nlevels=nlevels,
                    temp_min=temp_min,
                    temp_max=temp_max,
                    temperature_guess=temperature_guess,
                )
        except Exception as exc:
            raise RuntimeError(
                f"diag_solver={diag_solver_name!r} was requested for temperature, "
                "but the compiled CEL backend is missing, unusable, or failed during execution. "
                "Run chianti_tools.compiled_backend_status() for details."
            ) from exc
    else:
        def f(T):
            return line_ratio(T, density_value, upper_levels, lower_levels, elj_data, omij_data, aij_data, nlevels=nlevels, pop_solver=pop_solver)

        value = _solve_diagnostic(f, temp_min, temp_max, float(line_flux_ratio), guess=temperature_guess, diag_solver=diag_solver_name)
    if return_info:
        info: dict[str, Any] = {"value": value, "upper_levels": upper_levels, "lower_levels": lower_levels, "diag_solver": diag_solver_name, "pop_solver": pop_solver or "numpy"}
        if recomb_info is not None:
            info["recombination_correction"] = recomb_info
        if wave_ratio is not None:
            info["wave_ratio"] = wavelength_ratio_match_report(wave_ratio, aij_data, nlevels=nlevels)
        elif upper_wave is not None or lower_wave is not None:
            info["upper_matches"] = match_wavelengths_in_aij(upper_wave, aij_data, nlevels=nlevels) if upper_wave is not None else []
            info["lower_matches"] = match_wavelengths_in_aij(lower_wave, aij_data, nlevels=nlevels) if lower_wave is not None else []
        return info
    return value


def calc_density(
    ion_or_line_flux_ratio=None,
    line_flux_ratio: float | None = None,
    temperature: float | DiagnosticResult | None = None,
    line_fluxes: dict[str, Any] | None = None,
    error_method: str | None = None,
    nsample: int = 1000,
    sample_distribution: str = "normal",
    ci: float = 68.0,
    random_seed: int | None = None,
    keep_samples: bool = True,
    clip_positive_fluxes: bool = True,
    upper_levels: str | Sequence[int] | None = None,
    lower_levels: str | Sequence[int] | None = None,
    upper_wave: str | float | Sequence[float] | None = None,
    lower_wave: str | float | Sequence[float] | None = None,
    wave_ratio: str | None = None,
    diagnostic: str | None = None,
    elj_data: dict[str, Any] | None = None,
    omij_data: dict[str, Any] | None = None,
    aij_data: dict[str, Any] | None = None,
    dens_min: float = 1.0,
    dens_max: float = 1.0e8,
    density_guess: float | None = 1000.0,
    nlevels: int | None = None,
    level_num: int | None = None,
    root: str | None = None,
    diag_solver: str | None = None,
    solver: str | None = None,
    pop_solver: str | None = None,
    return_info: bool = False,
) -> float | DiagnosticResult | dict[str, Any]:
    """Solve electron density from a line-ratio diagnostic.

    Wavelength ratios may be supplied either with ``upper_wave``/``lower_wave``
    or with a compact expression such as ``wave_ratio="6716/6731"``.
    """

    if nlevels is None:
        nlevels = level_num
    diag_solver_name = _normalize_diag_solver(diag_solver=diag_solver, solver=solver)
    diag_solver_name = _default_mc_diag_solver(diag_solver_name, diag_solver=diag_solver, solver=solver, error_method=error_method)

    if diagnostic is not None:
        from .cel import get_diagnostic
        diag = get_diagnostic(diagnostic)
        if diag["kind"] != "density":
            raise ValueError(f"Diagnostic {diagnostic!r} is a {diag['kind']} diagnostic, not a density diagnostic.")
        ion_or_line_flux_ratio = diag["ion"]
        wave_ratio = diag["wave_ratio"]
        if nlevels is None:
            nlevels = diag.get("level_num")

    if isinstance(ion_or_line_flux_ratio, str):
        ion_name = ion_or_line_flux_ratio
        if (line_flux_ratio is None and line_fluxes is None) or temperature is None or ((upper_levels is None or lower_levels is None) and (upper_wave is None or lower_wave is None) and wave_ratio is None):
            raise ValueError("Use calc_density('s_ii', line_flux_ratio=..., temperature=..., upper_levels/lower_levels=..., upper_wave/lower_wave=..., or wave_ratio='6716/6731').")
        if elj_data is None or omij_data is None or aij_data is None:
            elj_data, omij_data, aij_data = _load_atomic_data(ion_name, level_num=nlevels, root=root)
    else:
        if line_flux_ratio is None:
            line_flux_ratio = ion_or_line_flux_ratio

    if aij_data is not None and wave_ratio is not None and (upper_levels is None or lower_levels is None):
        upper_levels, lower_levels = level_strings_from_wave_ratio(wave_ratio, aij_data, nlevels=nlevels)
    if aij_data is not None and upper_levels is None and upper_wave is not None:
        upper_levels = levels_from_wavelengths(upper_wave, aij_data, nlevels=nlevels)
    if aij_data is not None and lower_levels is None and lower_wave is not None:
        lower_levels = levels_from_wavelengths(lower_wave, aij_data, nlevels=nlevels)
    if line_flux_ratio is None and line_fluxes is not None:
        if wave_ratio is None:
            raise ValueError("wave_ratio is required when line_fluxes are supplied.")
        line_flux_ratio = _line_flux_ratio_from_fluxes(wave_ratio, line_fluxes)
    if line_flux_ratio is None or temperature is None or upper_levels is None or lower_levels is None:
        raise ValueError("line_flux_ratio or line_fluxes, temperature, and upper/lower levels, wavelengths, or wave_ratio are required.")
    if elj_data is None or omij_data is None or aij_data is None:
        raise ValueError("elj_data, omij_data, and aij_data are required unless an ion name is supplied.")

    if _is_mc_error_method(error_method):
        if line_fluxes is None:
            raise ValueError("line_fluxes are required for error_method='mc'.")
        rng = np.random.default_rng(random_seed)
        nominal_ratio, ratio_samples = _draw_flux_samples(
            wave_ratio, line_fluxes, int(nsample), rng, clip_positive=clip_positive_fluxes, sample_distribution=sample_distribution
        )
        temperature_samples = _sample_auxiliary(temperature, int(nsample), rng)
        if diag_solver_name in {"cpp_fast", "f90", "f90_fast"}:
            try:
                backend = "cpp" if diag_solver_name == "cpp_fast" else "f90"
                values, _solved_ratios, _failures = _solve_density_mc_compiled(
                    backend=backend,
                    ratio_samples=ratio_samples,
                    temperature_samples=temperature_samples,
                    upper_levels=upper_levels,
                    lower_levels=lower_levels,
                    elj_data=elj_data,
                    omij_data=omij_data,
                    aij_data=aij_data,
                    nlevels=nlevels,
                    dens_min=dens_min,
                    dens_max=dens_max,
                    density_guess=density_guess,
                )
            except Exception as exc:
                raise RuntimeError(
                    f"diag_solver={diag_solver_name!r} was requested for density MC, "
                    "but the compiled CEL backend is missing, unusable, or failed during execution. "
                    "Run chianti_tools.compiled_backend_status() for details."
                ) from exc
        else:
            values = np.empty(int(nsample), dtype=float)
            for i, (rs, temp_i) in enumerate(zip(ratio_samples, temperature_samples)):
                try:
                    values[i] = calc_density(
                        ion_or_line_flux_ratio,
                        line_flux_ratio=float(rs),
                        temperature=float(temp_i),
                        upper_levels=upper_levels,
                        lower_levels=lower_levels,
                        wave_ratio=wave_ratio,
                        elj_data=elj_data,
                        omij_data=omij_data,
                        aij_data=aij_data,
                        dens_min=dens_min,
                        dens_max=dens_max,
                        density_guess=density_guess,
                        nlevels=nlevels,
                        diag_solver=diag_solver_name,
                        pop_solver=pop_solver,
                        return_info=False,
                    )
                except Exception:
                    values[i] = np.nan
        res = _summarize_samples(
            values,
            unit="cm^-3",
            ratio=float(nominal_ratio),
            ratio_samples=ratio_samples if keep_samples else None,
            info={"diag_solver": diag_solver_name, "pop_solver": pop_solver or "numpy", "nsample": int(nsample), "wave_ratio": wave_ratio, "sample_distribution": _normalize_sample_distribution(sample_distribution), "ci": float(ci)},
            ci=ci,
        )
        if not keep_samples:
            res.samples = None
        return res

    temperature_value = _extract_nominal(temperature)

    if diag_solver_name in {"cpp", "cpp_fast", "f90", "f90_fast"}:
        try:
            if diag_solver_name in {"cpp", "cpp_fast"}:
                value = _solve_density_cpp(
                    temperature=float(temperature_value),
                    target_ratio=float(line_flux_ratio),
                    upper_levels=upper_levels,
                    lower_levels=lower_levels,
                    elj_data=elj_data,
                    omij_data=omij_data,
                    aij_data=aij_data,
                    nlevels=nlevels,
                    dens_min=dens_min,
                    dens_max=dens_max,
                    density_guess=density_guess,
                )
            else:
                value = _solve_density_f90(
                    temperature=float(temperature_value),
                    target_ratio=float(line_flux_ratio),
                    upper_levels=upper_levels,
                    lower_levels=lower_levels,
                    elj_data=elj_data,
                    omij_data=omij_data,
                    aij_data=aij_data,
                    nlevels=nlevels,
                    dens_min=dens_min,
                    dens_max=dens_max,
                    density_guess=density_guess,
                )
        except Exception as exc:
            raise RuntimeError(
                f"diag_solver={diag_solver_name!r} was requested for density, "
                "but the compiled CEL backend is missing, unusable, or failed during execution. "
                "Run chianti_tools.compiled_backend_status() for details."
            ) from exc
    else:
        def f(ne):
            return line_ratio(temperature_value, ne, upper_levels, lower_levels, elj_data, omij_data, aij_data, nlevels=nlevels, pop_solver=pop_solver)

        value = _solve_diagnostic(f, dens_min, dens_max, float(line_flux_ratio), guess=density_guess, diag_solver=diag_solver_name)
    if return_info:
        info: dict[str, Any] = {"value": value, "upper_levels": upper_levels, "lower_levels": lower_levels, "diag_solver": diag_solver_name, "pop_solver": pop_solver or "numpy"}
        if wave_ratio is not None:
            info["wave_ratio"] = wavelength_ratio_match_report(wave_ratio, aij_data, nlevels=nlevels)
        elif upper_wave is not None or lower_wave is not None:
            info["upper_matches"] = match_wavelengths_in_aij(upper_wave, aij_data, nlevels=nlevels) if upper_wave is not None else []
            info["lower_matches"] = match_wavelengths_in_aij(lower_wave, aij_data, nlevels=nlevels) if lower_wave is not None else []
        return info
    return value




def calc_temperature_diagnostic(
    name: str,
    line_flux_ratio: float,
    density: float,
    **kwargs: Any,
) -> float | dict[str, Any]:
    """Solve temperature from a built-in CEL diagnostic name."""

    from .cel import get_diagnostic
    diag = get_diagnostic(name)
    if diag["kind"] != "temperature":
        raise ValueError(f"Diagnostic {name!r} is a {diag['kind']} diagnostic, not a temperature diagnostic.")
    kwargs.setdefault("level_num", diag.get("level_num"))
    return calc_temperature(
        diag["ion"],
        line_flux_ratio=line_flux_ratio,
        density=density,
        wave_ratio=diag["wave_ratio"],
        **kwargs,
    )


def calc_density_diagnostic(
    name: str,
    line_flux_ratio: float,
    temperature: float,
    **kwargs: Any,
) -> float | dict[str, Any]:
    """Solve density from a built-in CEL diagnostic name."""

    from .cel import get_diagnostic
    diag = get_diagnostic(name)
    if diag["kind"] != "density":
        raise ValueError(f"Diagnostic {name!r} is a {diag['kind']} diagnostic, not a density diagnostic.")
    kwargs.setdefault("level_num", diag.get("level_num"))
    return calc_density(
        diag["ion"],
        line_flux_ratio=line_flux_ratio,
        temperature=temperature,
        wave_ratio=diag["wave_ratio"],
        **kwargs,
    )



def calc_cross_temden(
    *,
    temp_ion: str,
    temp_ratio: float | None = None,
    temp_wave_ratio: str,
    dens_ion: str,
    dens_ratio: float | None = None,
    dens_wave_ratio: str,
    temp_line_fluxes: dict[str, Any] | None = None,
    dens_line_fluxes: dict[str, Any] | None = None,
    error_method: str | None = None,
    nsample: int = 1000,
    sample_distribution: str = "normal",
    ci: float = 68.0,
    random_seed: int | None = None,
    keep_samples: bool = True,
    clip_positive_fluxes: bool = True,
    temperature_init: float = 10000.0,
    density_init: float = 1000.0,
    temp_level_num: int | None = None,
    dens_level_num: int | None = None,
    level_num: int | None = None,
    root: str | None = None,
    temp_min: float = 500.0,
    temp_max: float = 1.0e7,
    dens_min: float = 1.0,
    dens_max: float = 1.0e8,
    max_iter: int = 20,
    tol: float = 1.0e-3,
    diag_solver: str | None = None,
    solver: str | None = None,
    pop_solver: str | None = None,
    return_info: bool = False,
) -> tuple[float, float] | tuple[DiagnosticResult, DiagnosticResult] | dict[str, Any]:
    """Iteratively solve a coupled temperature-density diagnostic pair.

    This compact PyNeb-inspired helper solves a temperature diagnostic and a
    density diagnostic until both are self-consistent.  It pre-loads the atomic
    data once and, at each step, chooses the diagnostic root closest to the
    current iterate.  That avoids spurious very-low-temperature roots that can
    appear when line ratios are extrapolated outside the physically useful
    nebular range.

    Wavelength ratios use the chianti-tools expression syntax, for example
    ``"5755/6548"``, ``"4363/(5007+4959)"``, and ``"6731/6716"``.

    Deterministic calculations may provide ``temp_ratio`` and ``dens_ratio``
    directly, or may provide ``temp_line_fluxes`` and ``dens_line_fluxes`` so
    the ratios are formed internally.  For uncertainty propagation, set
    ``error_method="mc"`` and provide line-flux dictionaries.  The Monte Carlo
    path perturbs individual line fluxes first, then solves the coupled
    diagnostics for each sampled ratio pair.  If no solver is explicitly set,
    the MC path defaults to ``diag_solver="cpp_fast"`` and raises a clear
    RuntimeError if the compiled backend is missing or unusable.
    """

    diag_solver_name = _normalize_diag_solver(diag_solver=diag_solver, solver=solver)
    diag_solver_name = _default_mc_diag_solver(diag_solver_name, diag_solver=diag_solver, solver=solver, error_method=error_method)

    if temp_level_num is None:
        temp_level_num = level_num
    if dens_level_num is None:
        dens_level_num = level_num

    temp_elj, temp_omij, temp_aij = _load_atomic_data(temp_ion, level_num=temp_level_num, root=root)
    dens_elj, dens_omij, dens_aij = _load_atomic_data(dens_ion, level_num=dens_level_num, root=root)
    temp_upper, temp_lower = level_strings_from_wave_ratio(temp_wave_ratio, temp_aij, nlevels=temp_level_num)
    dens_upper, dens_lower = level_strings_from_wave_ratio(dens_wave_ratio, dens_aij, nlevels=dens_level_num)

    if temp_ratio is None and temp_line_fluxes is not None:
        temp_ratio = _line_flux_ratio_from_fluxes(temp_wave_ratio, temp_line_fluxes)
    if dens_ratio is None and dens_line_fluxes is not None:
        dens_ratio = _line_flux_ratio_from_fluxes(dens_wave_ratio, dens_line_fluxes)
    if temp_ratio is None or dens_ratio is None:
        raise ValueError("temp_ratio/dens_ratio or temp_line_fluxes/dens_line_fluxes are required.")

    if _is_mc_error_method(error_method):
        if temp_line_fluxes is None or dens_line_fluxes is None:
            raise ValueError("temp_line_fluxes and dens_line_fluxes are required for error_method='mc'.")
        rng = np.random.default_rng(random_seed)
        nominal_temp_ratio, temp_ratio_samples = _draw_flux_samples(
            temp_wave_ratio, temp_line_fluxes, int(nsample), rng, clip_positive=clip_positive_fluxes, sample_distribution=sample_distribution
        )
        nominal_dens_ratio, dens_ratio_samples = _draw_flux_samples(
            dens_wave_ratio, dens_line_fluxes, int(nsample), rng, clip_positive=clip_positive_fluxes, sample_distribution=sample_distribution
        )
        failures = 0
        if diag_solver_name in {"cpp", "cpp_fast", "f90", "f90_fast"}:
            backend = "cpp" if diag_solver_name in {"cpp", "cpp_fast"} else "f90"
            try:
                temp_samples, dens_samples, _temp_solved_ratios, _dens_solved_ratios, failures = _solve_cross_temden_mc_compiled(
                    backend=backend,
                    temp_ratio_samples=temp_ratio_samples,
                    dens_ratio_samples=dens_ratio_samples,
                    temp_upper_levels=temp_upper,
                    temp_lower_levels=temp_lower,
                    temp_elj_data=temp_elj,
                    temp_omij_data=temp_omij,
                    temp_aij_data=temp_aij,
                    temp_nlevels=temp_level_num,
                    dens_upper_levels=dens_upper,
                    dens_lower_levels=dens_lower,
                    dens_elj_data=dens_elj,
                    dens_omij_data=dens_omij,
                    dens_aij_data=dens_aij,
                    dens_nlevels=dens_level_num,
                    temp_min=temp_min,
                    temp_max=temp_max,
                    temp_guess=temperature_init,
                    dens_min=dens_min,
                    dens_max=dens_max,
                    density_guess=density_init,
                    max_cross_iter=max_iter,
                    tol=tol,
                )
            except Exception as exc:
                raise RuntimeError(
                    f"diag_solver={diag_solver_name!r} was requested for cross Te/ne MC, "
                    "but the compiled CEL backend is missing, unusable, or failed during execution. "
                    "Run chianti_tools.compiled_backend_status() for details."
                ) from exc
        else:
            temp_samples = np.empty(int(nsample), dtype=float)
            dens_samples = np.empty(int(nsample), dtype=float)
            failures = 0
            for i, (tr, dr) in enumerate(zip(temp_ratio_samples, dens_ratio_samples)):
                try:
                    T_i, ne_i = calc_cross_temden(
                        temp_ion=temp_ion,
                        temp_ratio=float(tr),
                        temp_wave_ratio=temp_wave_ratio,
                        dens_ion=dens_ion,
                        dens_ratio=float(dr),
                        dens_wave_ratio=dens_wave_ratio,
                        temperature_init=temperature_init,
                        density_init=density_init,
                        temp_level_num=temp_level_num,
                        dens_level_num=dens_level_num,
                        root=root,
                        temp_min=temp_min,
                        temp_max=temp_max,
                        dens_min=dens_min,
                        dens_max=dens_max,
                        max_iter=max_iter,
                        tol=tol,
                        diag_solver=diag_solver_name,
                        pop_solver=pop_solver,
                        return_info=False,
                    )
                    temp_samples[i] = float(T_i)
                    dens_samples[i] = float(ne_i)
                except Exception:
                    failures += 1
                    temp_samples[i] = np.nan
                    dens_samples[i] = np.nan
        temp_res = _summarize_samples(
            temp_samples,
            unit="K",
            ratio=float(nominal_temp_ratio),
            ratio_samples=temp_ratio_samples if keep_samples else None,
            info={"diag_solver": diag_solver_name, "pop_solver": pop_solver or "numpy", "nsample": int(nsample), "wave_ratio": temp_wave_ratio, "mc_failures": failures, "sample_distribution": _normalize_sample_distribution(sample_distribution), "ci": float(ci)},
            ci=ci,
        )
        dens_res = _summarize_samples(
            dens_samples,
            unit="cm^-3",
            ratio=float(nominal_dens_ratio),
            ratio_samples=dens_ratio_samples if keep_samples else None,
            info={"diag_solver": diag_solver_name, "pop_solver": pop_solver or "numpy", "nsample": int(nsample), "wave_ratio": dens_wave_ratio, "mc_failures": failures, "temperature_coupled": True, "sample_distribution": _normalize_sample_distribution(sample_distribution), "ci": float(ci)},
            ci=ci,
        )
        if not keep_samples:
            temp_res.samples = None
            dens_res.samples = None
        if return_info:
            return {
                "temperature": temp_res,
                "density": dens_res,
                "diag_solver": diag_solver_name,
                "pop_solver": pop_solver or "numpy",
                "error_method": "mc",
                "nsample": int(nsample),
                "sample_distribution": _normalize_sample_distribution(sample_distribution),
                "ci": float(ci),
                "mc_failures": failures,
                "temperature_match": wavelength_ratio_match_report(temp_wave_ratio, temp_aij, nlevels=temp_level_num),
                "density_match": wavelength_ratio_match_report(dens_wave_ratio, dens_aij, nlevels=dens_level_num),
            }
        return temp_res, dens_res

    T = float(temperature_init)
    ne = float(density_init)
    history: list[dict[str, float]] = []
    converged = False
    for iteration in range(1, int(max_iter) + 1):
        new_T = float(calc_temperature(
            line_flux_ratio=float(temp_ratio),
            density=ne,
            upper_levels=temp_upper,
            lower_levels=temp_lower,
            elj_data=temp_elj,
            omij_data=temp_omij,
            aij_data=temp_aij,
            nlevels=temp_level_num,
            temp_min=temp_min,
            temp_max=temp_max,
            temperature_guess=T,
            diag_solver=diag_solver_name,
            pop_solver=pop_solver,
        ))
        new_ne = float(calc_density(
            line_flux_ratio=float(dens_ratio),
            temperature=new_T,
            upper_levels=dens_upper,
            lower_levels=dens_lower,
            elj_data=dens_elj,
            omij_data=dens_omij,
            aij_data=dens_aij,
            nlevels=dens_level_num,
            dens_min=dens_min,
            dens_max=dens_max,
            density_guess=ne,
            diag_solver=diag_solver_name,
            pop_solver=pop_solver,
        ))
        dT = abs(new_T - T) / max(abs(T), 1.0)
        dne = abs(new_ne - ne) / max(abs(ne), 1.0)
        history.append({"iteration": float(iteration), "temperature": new_T, "density": new_ne, "rel_delta_temperature": dT, "rel_delta_density": dne})
        T, ne = new_T, new_ne
        if max(dT, dne) <= float(tol):
            converged = True
            break

    if return_info:
        return {
            "temperature": T,
            "density": ne,
            "converged": converged,
            "iterations": len(history),
            "diag_solver": diag_solver_name,
            "pop_solver": pop_solver or "numpy",
            "history": history,
            "temperature_levels": {"upper_levels": temp_upper, "lower_levels": temp_lower},
            "density_levels": {"upper_levels": dens_upper, "lower_levels": dens_lower},
            "temperature_match": wavelength_ratio_match_report(temp_wave_ratio, temp_aij, nlevels=temp_level_num),
            "density_match": wavelength_ratio_match_report(dens_wave_ratio, dens_aij, nlevels=dens_level_num),
        }
    return T, ne

def hbeta_emissivity_from_sh95(
    h_i_aeff_data: Any,
    temperature: float,
    density: float,
    hbeta_column: int | None = None,
) -> float:
    """Return H-beta emissivity from SH95-like H I recombination data."""

    if h_i_aeff_data is None:
        return np.nan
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

    if temps.size != arr.shape[0] or dens.size != arr.shape[0]:
        if arr.shape[1] >= 302:
            dens = arr[:, 0]
            temps = arr[:, 1]
            atomneb_compatible = True
        else:
            return np.nan

    if hbeta_column is None:
        hbeta_column = 297 if atomneb_compatible or arr.shape[1] >= 302 else 295

    if hbeta_column < 0 or hbeta_column >= arr.shape[1]:
        return np.nan

    vals = arr[:, hbeta_column]
    # Backward-compatible fallback for older tests or custom compact SH95 arrays
    # that placed H-beta at column 293.  The pyEQUIB/SH95 compact default is
    # column 295, but a sparse user-provided array may only populate 293.
    if not np.any(np.isfinite(vals) & (vals > 0)) and hbeta_column is not None:
        for _fallback_col in (295, 293, 297):
            if 0 <= _fallback_col < arr.shape[1]:
                _fallback_vals = arr[:, _fallback_col]
                if np.any(np.isfinite(_fallback_vals) & (_fallback_vals > 0)):
                    vals = _fallback_vals
                    break
    T0 = max(float(temperature), 1.0e-300)
    ne0 = max(float(density), 1.0e-300)

    # SH95 grids commonly store the density coordinate as log10(ne), e.g.
    # 2, 3, 4, ..., rather than ne itself.  Older versions compared
    # log10(grid_value) to log10(ne), which selected the wrong density slice for
    # ne=5000 and made calc_abundance too small by a factor of about 5.6.
    dens_arr = np.asarray(dens, dtype=float)
    finite_dens = dens_arr[np.isfinite(dens_arr)]
    if finite_dens.size == 0:
        return np.nan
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
        tt = temps[mask][order]
        vv = vals[mask][order]
        return float(np.interp(np.log10(T0), np.log10(tt), vv))
    if mask.any():
        return float(vals[mask][0])
    return np.nan


def calc_abundance(
    ion_or_temperature=None,
    temperature: float | DiagnosticResult | None = None,
    density: float | DiagnosticResult | None = None,
    line_flux: Any | None = None,
    atomic_levels: str | Sequence[int] | None = None,
    wave: str | float | Sequence[float] | None = None,
    elj_data: dict[str, Any] | None = None,
    omij_data: dict[str, Any] | None = None,
    aij_data: dict[str, Any] | None = None,
    h_i_aeff_data: Any = None,
    hbeta_flux: Any = 100.0,
    hbeta_column: int | None = None,
    nlevels: int | None = None,
    level_num: int | None = None,
    root: str | None = None,
    rc_root: str | None = None,
    error_method: str | None = None,
    nsample: int = 1000,
    sample_distribution: str = "normal",
    ci: float = 68.0,
    random_seed: int | None = None,
    keep_samples: bool = True,
    clip_positive_fluxes: bool = True,
    pop_solver: str | None = None,
    return_info: bool = False,
) -> float | DiagnosticResult | dict[str, Any]:
    """Estimate ionic abundance relative to H+ from a CEL/H-beta ratio.

    Ion-name style:
    ``calc_abundance('o_iii', temperature=..., density=..., line_flux=..., wave=5007, level_num=5)``.

    Monte Carlo mode supports the same uncertainty conventions used by the
    diagnostic solvers.  ``line_flux`` and ``hbeta_flux`` may be scalar values,
    ``(value, err)`` pairs, ``(value, err_minus, err_plus)`` triples, or
    dictionaries with ``value``/``err`` fields.  If ``temperature`` or
    ``density`` is a :class:`DiagnosticResult`, its samples are propagated when
    available.
    """

    if nlevels is None:
        nlevels = level_num

    if isinstance(ion_or_temperature, str):
        ion_name = ion_or_temperature
        if temperature is None or density is None or line_flux is None or (atomic_levels is None and wave is None):
            raise ValueError("Use calc_abundance('o_iii', temperature=..., density=..., line_flux=..., atomic_levels=... or wave=...).")
        if elj_data is None or omij_data is None or aij_data is None:
            elj_data, omij_data, aij_data = _load_atomic_data(ion_name, level_num=nlevels, root=root)
        match_info = None
        if atomic_levels is None and wave is not None:
            match_info = match_wavelengths_in_aij(wave, aij_data, nlevels=nlevels)
            atomic_levels = ",".join(f"{m['level1']},{m['level2']}" for m in match_info) + ("/" if match_info else "")
    else:
        if temperature is None:
            temperature = ion_or_temperature

    match_info = locals().get("match_info", None)
    if aij_data is not None and atomic_levels is None and wave is not None:
        match_info = match_wavelengths_in_aij(wave, aij_data, nlevels=nlevels)
        atomic_levels = ",".join(f"{m['level1']},{m['level2']}" for m in match_info) + ("/" if match_info else "")
    if temperature is None or density is None or line_flux is None or atomic_levels is None:
        raise ValueError("temperature, density, line_flux, and atomic_levels or wave are required.")
    if elj_data is None or omij_data is None or aij_data is None:
        raise ValueError("elj_data, omij_data, and aij_data are required unless an ion name is supplied.")

    if h_i_aeff_data is None:
        from . import rc
        h_i_aeff_data = rc.read_h_i_aeff(rc_root=rc_root, case="b")

    if _is_mc_error_method(error_method):
        rng = np.random.default_rng(random_seed)
        nominal_line_flux, line_samples = _draw_scalar_samples(
            line_flux, int(nsample), rng, clip_positive=clip_positive_fluxes, sample_distribution=sample_distribution
        )
        nominal_hbeta_flux, hbeta_samples = _draw_scalar_samples(
            hbeta_flux, int(nsample), rng, clip_positive=clip_positive_fluxes, sample_distribution=sample_distribution
        )
        temperature_samples = _sample_auxiliary(
            temperature,
            int(nsample),
            rng,
            clip_positive=True,
            sample_distribution=sample_distribution,
        )
        density_samples = _sample_auxiliary(
            density,
            int(nsample),
            rng,
            clip_positive=True,
            sample_distribution=sample_distribution,
        )
        requested_backend_name = None if pop_solver is None else str(pop_solver).lower()
        backend_name = "cpp_fast" if requested_backend_name in {None, "auto"} else requested_backend_name
        use_fast_backend = backend_name in {"cpp_fast", "f90_fast"}
        if use_fast_backend:
            fast_backend = "cpp" if backend_name == "cpp_fast" else "f90"
            hbeta_emissivity_samples = np.asarray([
                hbeta_emissivity_from_sh95(h_i_aeff_data, float(t_i), float(ne_i), hbeta_column=hbeta_column)
                for t_i, ne_i in zip(temperature_samples, density_samples)
            ], dtype=float)
            try:
                if keep_samples:
                    values, j_line_samples, failures = _solve_abundance_mc_compiled(
                        backend=fast_backend,
                        temperature_samples=temperature_samples,
                        density_samples=density_samples,
                        line_flux_samples=line_samples,
                        hbeta_flux_samples=hbeta_samples,
                        hbeta_emissivity_samples=hbeta_emissivity_samples,
                        atomic_levels=atomic_levels,
                        elj_data=elj_data,
                        omij_data=omij_data,
                        aij_data=aij_data,
                        nlevels=nlevels,
                        summary_only=False,
                        ci=ci,
                    )
                else:
                    value, err_minus, err_plus, n_valid, failures = _solve_abundance_mc_compiled(
                        backend=fast_backend,
                        temperature_samples=temperature_samples,
                        density_samples=density_samples,
                        line_flux_samples=line_samples,
                        hbeta_flux_samples=hbeta_samples,
                        hbeta_emissivity_samples=hbeta_emissivity_samples,
                        atomic_levels=atomic_levels,
                        elj_data=elj_data,
                        omij_data=omij_data,
                        aij_data=aij_data,
                        nlevels=nlevels,
                        summary_only=True,
                        ci=ci,
                    )
                    nominal_ratio = float(nominal_line_flux) / float(nominal_hbeta_flux)
                    return DiagnosticResult(
                        value=float(value),
                        err_minus=float(err_minus),
                        err_plus=float(err_plus),
                        unit=None,
                        samples=None,
                        ratio=nominal_ratio,
                        ratio_samples=None,
                        info={
                            "error_method": "mc",
                            "nsample": int(nsample),
                            "n_valid": int(n_valid),
                            "failures": int(failures),
                            "sample_distribution": _normalize_sample_distribution(sample_distribution),
                            "ci": float(ci),
                            "atomic_levels": atomic_levels,
                            "matches": match_info or [],
                            "pop_solver": backend_name if _is_mc_error_method(error_method) else (pop_solver or "numpy"),
                            "summary_only": True,
                        },
                    )
            except Exception as exc:
                raise RuntimeError(
                    f"pop_solver={backend_name!r} was requested for abundance MC, "
                    "but the compiled CEL backend is missing, unusable, or failed during execution. "
                    "Run chianti_tools.compiled_backend_status() for details."
                ) from exc
            else:
                values = np.asarray(values, dtype=float)
        else:
            values = None
        if values is None:
            values = np.empty(int(nsample), dtype=float)
            for i, (lf_i, hb_i, t_i, ne_i) in enumerate(zip(line_samples, hbeta_samples, temperature_samples, density_samples)):
                try:
                    values[i] = calc_abundance(
                        ion_or_temperature,
                        temperature=float(t_i),
                        density=float(ne_i),
                        line_flux=float(lf_i),
                        atomic_levels=atomic_levels,
                        wave=wave,
                        elj_data=elj_data,
                        omij_data=omij_data,
                        aij_data=aij_data,
                        h_i_aeff_data=h_i_aeff_data,
                        hbeta_flux=float(hb_i),
                        hbeta_column=hbeta_column,
                        nlevels=nlevels,
                        root=root,
                        rc_root=rc_root,
                        error_method=None,
                        pop_solver=pop_solver,
                        return_info=False,
                    )
                except Exception:
                    values[i] = np.nan
        nominal_ratio = float(nominal_line_flux) / float(nominal_hbeta_flux)
        res = _summarize_samples(
            values,
            unit=None,
            ratio=nominal_ratio,
            ratio_samples=(line_samples / hbeta_samples) if keep_samples else None,
            info={
                "error_method": "mc",
                "nsample": int(nsample),
                "sample_distribution": _normalize_sample_distribution(sample_distribution),
                "ci": float(ci),
                "atomic_levels": atomic_levels,
                "matches": match_info or [],
                "pop_solver": backend_name if _is_mc_error_method(error_method) else (pop_solver or "numpy"),
            },
            ci=ci,
        )
        if not keep_samples:
            res.samples = None
        return res

    temperature_value = _extract_nominal(temperature)
    density_value = _extract_nominal(density)
    line_flux_value = _parse_flux_spec(line_flux)[0]
    hbeta_flux_value = _parse_flux_spec(hbeta_flux)[0]

    j_hb = hbeta_emissivity_from_sh95(h_i_aeff_data, temperature_value, density_value, hbeta_column=hbeta_column)
    if not np.isfinite(j_hb) or j_hb <= 0:
        raise ValueError("A valid H-beta emissivity coefficient is required for abundance calculation.")
    ratio = float(line_flux_value) / float(hbeta_flux_value)
    backend = None if pop_solver is None else str(pop_solver).lower()
    if backend in {"cpp", "c++", "cpp_fast"}:
        value, j_line = _solve_abundance_compiled(
            backend="cpp",
            temperature=temperature_value,
            density=density_value,
            atomic_levels=atomic_levels,
            line_hbeta_ratio=ratio,
            hbeta_emissivity=j_hb,
            elj_data=elj_data,
            omij_data=omij_data,
            aij_data=aij_data,
            nlevels=nlevels,
        )
    elif backend in {"f90", "fortran", "fortran90", "f90_fast"}:
        value, j_line = _solve_abundance_compiled(
            backend="f90",
            temperature=temperature_value,
            density=density_value,
            atomic_levels=atomic_levels,
            line_hbeta_ratio=ratio,
            hbeta_emissivity=j_hb,
            elj_data=elj_data,
            omij_data=omij_data,
            aij_data=aij_data,
            nlevels=nlevels,
        )
    else:
        j_line = calc_emissivity(temperature=temperature_value, density=density_value, atomic_levels=atomic_levels,
                                 elj_data=elj_data, omij_data=omij_data, aij_data=aij_data, nlevels=nlevels,
                                 pop_solver=pop_solver)
        value = float(ratio * j_hb / j_line) if j_line > 0 else np.nan
    if return_info:
        return {"value": value, "atomic_levels": atomic_levels, "matches": match_info or [], "j_line": j_line, "j_hbeta": j_hb, "pop_solver": pop_solver or "numpy"}
    return value


def print_ionic(
    ion_or_temperature,
    temperature: float | None = None,
    density: float | None = None,
    elj_data: dict[str, Any] | None = None,
    omij_data: dict[str, Any] | None = None,
    aij_data: dict[str, Any] | None = None,
    h_i_aeff_data: Any = None,
    nlevels: int | None = None,
    level_num: int | None = None,
    root: str | None = None,
    rc_root: str | None = None,
) -> None:
    """Print a pyEQUIB-like ionic summary."""

    if nlevels is None:
        nlevels = level_num

    if not isinstance(ion_or_temperature, str):
        temp_val = float(ion_or_temperature)
        dens_val = float(temperature)
        if isinstance(density, dict) and isinstance(elj_data, dict) and isinstance(omij_data, dict):
            real_elj = density
            real_omij = elj_data
            real_aij = omij_data
        else:
            real_elj = elj_data
            real_omij = omij_data
            real_aij = aij_data
    else:
        ion_name = ion_or_temperature
        if temperature is None or density is None:
            raise ValueError("For ion-name style, use print_ionic('o_iii', temperature, density).")
        temp_val = float(temperature)
        dens_val = float(density)
        try:
            real_elj, real_omij, real_aij = _load_atomic_data(ion_name, level_num=nlevels, root=root)
        except ValueError as exc:
            raise ValueError(
                "CHIANTI root is not set. Pass root=..., call chianti_tools.set_root(...), "
                "or install bundled data with chianti_tools.download_chianti('11')."
            ) from exc

        if h_i_aeff_data is None:
            try:
                from . import rc
                h_i_aeff_data = rc.read_h_i_aeff(rc_root=rc_root, case="b")
            except ValueError as exc:
                raise ValueError(
                    "rc_data root is not set. Pass rc_root=..., call chianti_tools.rc.set_rc_root(...), "
                    "or download recombination data with chianti_tools.rc.download_rc()."
                ) from exc

    if real_elj is None or real_omij is None or real_aij is None:
        raise ValueError("elj_data, omij_data, and aij_data are required.")

    pop = calc_populations(temp_val, dens_val, real_elj, real_omij, real_aij, nlevels=nlevels)
    ncrit = calc_crit_density(temp_val, real_elj, real_omij, real_aij, nlevels=len(pop))
    A = np.asarray(real_aij["aij"], dtype=float)

    print(f"Temperature = {float(temp_val):9.1f} K")
    print(f"Density = {float(dens_val):9.1f} cm-3")
    print()
    print("Level    Populations   Critical Densities")
    for i, (p, nc) in enumerate(zip(pop, ncrit), start=1):
        print(f"Level {i}:   {p:9.3E}   {nc:9.3E}")
    print()

    for upper in range(2, len(pop) + 1):
        avals, waves, labels, emis = [], [], [], []
        for lower in range(1, upper):
            aval = float(A[lower - 1, upper - 1])
            avals.append(aval)
            wave = wavelength_for_pair(real_aij, lower, upper)
            if not np.isfinite(wave) or wave <= 0:
                try:
                    e = np.asarray(real_elj["ej"], dtype=float)
                    de = float(e[upper - 1] - e[lower - 1])
                    wave = 1.0e8 / de if de > 0 else np.nan
                except Exception:
                    pass
            waves.append(wave)
            labels.append(f"({upper}-->{lower})")
            emis.append(pop[upper - 1] * aval * HC_ERG_A / wave / max(float(dens_val), 1.0e-300) if aval > 0 and np.isfinite(wave) and wave > 0 else 0.0)
        print(" ".join(f"{x:10.3E}" for x in avals))
        print(" ".join(_format_wavelength(w) for w in waves))
        print(" ".join(f"{lab:>10s}" for lab in labels))
        print(" ".join(f"{x:10.3E}" for x in emis))
        print()

    if h_i_aeff_data is not None:
        hb = hbeta_emissivity_from_sh95(h_i_aeff_data, temp_val, dens_val)
        print(f"H-beta emissivity: {hb:.3E} N(H+) Ne  [erg/s]")


def _format_wavelength(wave: float) -> str:
    if not np.isfinite(wave) or wave <= 0:
        return f"{'':>10s}"
    if wave >= 1.0e4:
        return f"{wave/1.0e4:9.2f}um"
    return f"{wave:9.2f}A"
