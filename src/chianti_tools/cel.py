"""Built-in CEL line and diagnostic definitions.

These definitions are convenience aliases inspired by common nebular
line lists.  Calculations still use the selected CHIANTI atomic data; the
wavelengths here are only used to select the nearest CHIANTI transitions.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .io import parse_ion_name


def _norm_text(text: str) -> str:
    return "".join(ch.lower() for ch in str(text) if ch.isalnum())


def _norm_ion(ion: str) -> str:
    try:
        atom, stage = parse_ion_name(str(ion))
        return f"{atom}_{stage.lower()}"
    except Exception:
        return str(ion).strip().lower().replace(" ", "_")


# A compact, curated set of common CEL lines.  The wavelengths are familiar
# observed/vacuum-air catalog values used only for line lookup and labels; the
# actual emissivity calculation uses the nearest transition in the selected
# CHIANTI .wgfa file.
_BUILTIN_CEL_LINES: dict[str, list[dict[str, Any]]] = {
    "o_iii": [
        {"label": "[O III] 4363", "wavelength": 4363.21, "kind": "auroral"},
        {"label": "[O III] 4959", "wavelength": 4958.91, "kind": "nebular"},
        {"label": "[O III] 5007", "wavelength": 5006.84, "kind": "nebular"},
        {"label": "[O III] 52 um", "wavelength": 518000.0, "kind": "far-infrared"},
        {"label": "[O III] 88 um", "wavelength": 883400.0, "kind": "far-infrared"},
    ],
    "n_ii": [
        {"label": "[N II] 5755", "wavelength": 5754.60, "kind": "auroral"},
        {"label": "[N II] 6548", "wavelength": 6548.05, "kind": "nebular"},
        {"label": "[N II] 6584", "wavelength": 6583.45, "kind": "nebular"},
    ],
    "s_ii": [
        {"label": "[S II] 4069", "wavelength": 4068.60, "kind": "auroral"},
        {"label": "[S II] 4076", "wavelength": 4076.35, "kind": "auroral"},
        {"label": "[S II] 6716", "wavelength": 6716.44, "kind": "nebular"},
        {"label": "[S II] 6731", "wavelength": 6730.82, "kind": "nebular"},
    ],
    "o_ii": [
        {"label": "[O II] 3726", "wavelength": 3726.03, "kind": "nebular"},
        {"label": "[O II] 3729", "wavelength": 3728.82, "kind": "nebular"},
        {"label": "[O II] 7320", "wavelength": 7319.99, "kind": "auroral"},
        {"label": "[O II] 7330", "wavelength": 7330.73, "kind": "auroral"},
    ],
    "s_iii": [
        {"label": "[S III] 6312", "wavelength": 6312.10, "kind": "auroral"},
        {"label": "[S III] 9069", "wavelength": 9068.60, "kind": "nebular"},
        {"label": "[S III] 9532", "wavelength": 9530.60, "kind": "nebular"},
    ],
    "ar_iii": [
        {"label": "[Ar III] 5192", "wavelength": 5191.82, "kind": "auroral"},
        {"label": "[Ar III] 7136", "wavelength": 7135.80, "kind": "nebular"},
        {"label": "[Ar III] 7751", "wavelength": 7751.10, "kind": "nebular"},
    ],
    "ar_iv": [
        {"label": "[Ar IV] 4711", "wavelength": 4711.37, "kind": "nebular"},
        {"label": "[Ar IV] 4740", "wavelength": 4740.17, "kind": "nebular"},
    ],
    "cl_iii": [
        {"label": "[Cl III] 5518", "wavelength": 5517.66, "kind": "nebular"},
        {"label": "[Cl III] 5538", "wavelength": 5537.60, "kind": "nebular"},
    ],
    "ne_iii": [
        {"label": "[Ne III] 3869", "wavelength": 3868.76, "kind": "nebular"},
        {"label": "[Ne III] 3968", "wavelength": 3967.47, "kind": "nebular"},
    ],
}

_DIAGNOSTICS: list[dict[str, Any]] = [
    {"name": "[O III] 4363/(5007+4959)", "kind": "temperature", "ion": "o_iii", "wave_ratio": "4363/(5007+4959)", "level_num": 5},
    {"name": "[O III] 4363/5007", "kind": "temperature", "ion": "o_iii", "wave_ratio": "4363/5007", "level_num": 5},
    {"name": "[O III] 4363/4959", "kind": "temperature", "ion": "o_iii", "wave_ratio": "4363/4959", "level_num": 5},
    {"name": "[N II] 5755/(6584+6548)", "kind": "temperature", "ion": "n_ii", "wave_ratio": "5755/(6584+6548)", "level_num": 5},
    {"name": "[N II] 5755/6548", "kind": "temperature", "ion": "n_ii", "wave_ratio": "5755/6548", "level_num": 5},
    {"name": "[S II] (4076+4069)/(6731+6716)", "kind": "temperature", "ion": "s_ii", "wave_ratio": "(4076+4069)/(6731+6716)", "level_num": 5},
    {"name": "[S III] 6312/9069", "kind": "temperature", "ion": "s_iii", "wave_ratio": "6312/9069"},
    {"name": "[Ar III] 5192/(7136+7751)", "kind": "temperature", "ion": "ar_iii", "wave_ratio": "5192/(7136+7751)"},
    {"name": "[S II] 6731/6716", "kind": "density", "ion": "s_ii", "wave_ratio": "6731/6716", "level_num": 5},
    {"name": "[S II] 6716/6731", "kind": "density", "ion": "s_ii", "wave_ratio": "6716/6731", "level_num": 5},
    {"name": "[O II] 3729/3726", "kind": "density", "ion": "o_ii", "wave_ratio": "3729/3726"},
    {"name": "[O II] 3726/3729", "kind": "density", "ion": "o_ii", "wave_ratio": "3726/3729"},
    {"name": "[Ar IV] 4740/4711", "kind": "density", "ion": "ar_iv", "wave_ratio": "4740/4711"},
    {"name": "[Cl III] 5538/5518", "kind": "density", "ion": "cl_iii", "wave_ratio": "5538/5518"},
]

_DIAG_BY_NORM = {_norm_text(d["name"]): dict(d) for d in _DIAGNOSTICS}
# A few common spelling aliases.
for _alias, _target in {
    "OIII4363over5007plus4959": "[O III] 4363/(5007+4959)",
    "OIII43635007": "[O III] 4363/5007",
    "NII5755over6584plus6548": "[N II] 5755/(6584+6548)",
    "SII67316716": "[S II] 6731/6716",
    "SII67166731": "[S II] 6716/6731",
}.items():
    _DIAG_BY_NORM[_norm_text(_alias)] = dict(_DIAG_BY_NORM[_norm_text(_target)])


def list_diagnostics(kind: str | None = None, ion: str | None = None, return_info: bool = False):
    """List built-in CEL diagnostic definitions.

    Parameters
    ----------
    kind:
        Optional ``"temperature"``/``"T"`` or ``"density"``/``"D"`` filter.
    ion:
        Optional ion filter, such as ``"o_iii"`` or ``"O III"``.
    return_info:
        If true, return dictionaries.  Otherwise return diagnostic names.
    """

    kind_norm = None
    if kind is not None:
        k = str(kind).strip().lower()
        if k.startswith("t"):
            kind_norm = "temperature"
        elif k.startswith("d"):
            kind_norm = "density"
        else:
            raise ValueError("kind must be 'temperature'/'T' or 'density'/'D'.")
    ion_norm = _norm_ion(ion) if ion is not None else None
    out = []
    for item in _DIAGNOSTICS:
        if kind_norm is not None and item["kind"] != kind_norm:
            continue
        if ion_norm is not None and item["ion"] != ion_norm:
            continue
        out.append(dict(item) if return_info else item["name"])
    return out


def get_diagnostic(name: str) -> dict[str, Any]:
    """Return a built-in CEL diagnostic definition by name."""

    key = _norm_text(name)
    if key in _DIAG_BY_NORM:
        return dict(_DIAG_BY_NORM[key])
    available = ", ".join(list_diagnostics())
    raise KeyError(f"Unknown CEL diagnostic {name!r}. Available diagnostics: {available}")


def list_lines(ion: str, *, unit: str = "A", return_info: bool = True):
    """List common CEL lines for an ion.

    The built-in list is a convenience catalog.  Calculations still use the
    selected CHIANTI transition nearest to the requested wavelength.
    """

    from .io import _convert_angstrom_values, _normalize_spectral_unit

    ion_norm = _norm_ion(ion)
    if ion_norm not in _BUILTIN_CEL_LINES:
        raise KeyError(f"No built-in CEL line list is available for {ion!r}.")
    unit_norm = _normalize_spectral_unit(unit, default="A")
    out = []
    for row in _BUILTIN_CEL_LINES[ion_norm]:
        item = dict(row)
        item["ion"] = ion_norm
        item["wavelength_A"] = float(row["wavelength"])
        item["wavelength"] = float(_convert_angstrom_values(row["wavelength"], unit=unit_norm))
        item["unit"] = unit_norm
        out.append(item if return_info else item["wavelength"])
    return out


def get_line(ion: str, wave: float | str, *, unit: str = "A") -> dict[str, Any]:
    """Return the nearest common CEL line-label entry for an ion."""

    from .io import _convert_angstrom_values, _normalize_spectral_unit

    unit_norm = _normalize_spectral_unit(unit, default="A")
    target = float(wave)
    if unit_norm == "A":
        target_A = target
    elif unit_norm == "um":
        target_A = target / 1.0e-4
    elif unit_norm == "cm":
        target_A = target / 1.0e-8
    elif unit_norm == "eV":
        target_A = 12398.419843320026 / target
    elif unit_norm == "keV":
        target_A = 12.398419843320026 / target
    else:  # pragma: no cover
        target_A = target
    rows = list_lines(ion, unit="A", return_info=True)
    idx = int(np.argmin([abs(r["wavelength_A"] - target_A) for r in rows]))
    item = dict(rows[idx])
    item["target_wavelength_A"] = float(target_A)
    item["delta_wavelength_A"] = float(item["wavelength_A"] - target_A)
    item["wavelength"] = float(_convert_angstrom_values(item["wavelength_A"], unit=unit_norm))
    item["unit"] = unit_norm
    return item


def get_line_label(ion: str, wave: float | str, *, unit: str = "A") -> str:
    """Return the label for the nearest built-in CEL line."""

    return str(get_line(ion, wave, unit=unit)["label"])


def print_line_list(ion: str, *, unit: str = "A") -> None:
    """Print the built-in common CEL line list for an ion."""

    rows = list_lines(ion, unit=unit, return_info=True)
    print(f"Common CEL lines for {_norm_ion(ion)}")
    for row in rows:
        print(f"  {row['label']:<18s} {row['wavelength']:12.6g} {row['unit']:<3s}  {row.get('kind', '')}")
