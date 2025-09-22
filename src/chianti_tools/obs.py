"""Observed emission-line table helpers.

The functions in this module provide a lightweight observation-table workflow
for real nebular line lists.  The first supported format is the CDS/VizieR
pipe-delimited line table used by Danehkar (2021, ApJS, 257, 58), but the
normalized output is intentionally generic: each row is a plain dictionary with
machine-friendly column names, parsed ion names, line labels, blend flags, and
line-kind classifications.
"""

from __future__ import annotations

from pathlib import Path
import re
from typing import Iterable, Sequence

import numpy as np

__all__ = [
    "LineTable",
    "read_line_table",
    "read_cds_line_table",
    "select_object",
    "parse_line_label",
    "make_line_label",
    "classify_line",
    "get_line_intensity",
    "calc_line_ratio_from_table",
    "calc_cel_ionic_abundance_from_table",
    "calc_cel_ionic_abundances_from_table",
]

_ROMAN = {
    "I": 1,
    "II": 2,
    "III": 3,
    "IV": 4,
    "V": 5,
    "VI": 6,
    "VII": 7,
    "VIII": 8,
    "IX": 9,
    "X": 10,
    "XI": 11,
    "XII": 12,
    "XIII": 13,
    "XIV": 14,
    "XV": 15,
    "XVI": 16,
    "XVII": 17,
    "XVIII": 18,
    "XIX": 19,
    "XX": 20,
}

_INT_ROMAN = {v: k for k, v in _ROMAN.items()}
_ELEMENT_CASE = {
    "H": "H", "HE": "He", "LI": "Li", "BE": "Be", "B": "B", "C": "C",
    "N": "N", "O": "O", "F": "F", "NE": "Ne", "NA": "Na", "MG": "Mg",
    "AL": "Al", "SI": "Si", "P": "P", "S": "S", "CL": "Cl", "AR": "Ar",
    "K": "K", "CA": "Ca", "SC": "Sc", "TI": "Ti", "V": "V", "CR": "Cr",
    "MN": "Mn", "FE": "Fe", "CO": "Co", "NI": "Ni", "CU": "Cu", "ZN": "Zn",
}


class LineTable(list):
    """A lightweight list-of-dicts container for observed line tables.

    ``LineTable`` behaves like a normal list, but carries optional metadata and
    convenience accessors.  Keeping it list-based avoids a hard dependency on
    pandas while remaining easy to convert into other table libraries.
    """

    def __init__(self, rows: Iterable[dict] = (), metadata: dict | None = None):
        super().__init__(rows)
        self.metadata = {} if metadata is None else dict(metadata)

    @property
    def object_names(self):
        return sorted({row.get("object_name", "") for row in self if row.get("object_name")})

    @property
    def png_names(self):
        return sorted({row.get("png", "") for row in self if row.get("png")})


def _parse_float(value):
    text = str(value).strip()
    if not text or text == "*" or text == "---":
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _parse_int(value):
    text = str(value).strip()
    if not text or text == "*" or text == "---":
        return None
    try:
        return int(text)
    except ValueError:
        return None


def _clean_ion_text(ion_label: str) -> str:
    text = str(ion_label).strip()
    text = text.replace("[", "").replace("]", "")
    text = text.replace("+", " ").replace("*", " ")
    text = re.sub(r"\s+", " ", text).strip()
    return text


def _ion_to_parts(ion_label: str):
    """Return ``(element, stage)`` from an observational ion label."""

    text = _clean_ion_text(ion_label)
    if not text:
        return None, None

    # Hydrogen rows in line lists often use labels such as "H 4" for H-beta,
    # where the number is the upper Balmer quantum number rather than ion stage.
    if re.fullmatch(r"H\s*\d+", text, flags=re.IGNORECASE):
        return "H", 1

    m = re.match(r"^([A-Za-z]{1,2})\s*([IVXLCDM]+|\d+)?", text)
    if not m:
        return None, None
    elem = _ELEMENT_CASE.get(m.group(1).upper(), m.group(1).capitalize())
    stage_token = m.group(2)
    if not stage_token:
        stage = 1
    elif stage_token.isdigit():
        stage = int(stage_token)
    else:
        stage = _ROMAN.get(stage_token.upper())
    return elem, stage


def _ion_to_chianti_name(ion_label: str) -> str | None:
    elem, stage = _ion_to_parts(ion_label)
    if elem is None or stage is None:
        return None
    roman = _INT_ROMAN.get(stage, str(stage))
    return f"{elem.lower()}_{roman.lower()}"


def make_line_label(ion_label: str, wavelength, unit: str = "A") -> str | None:
    """Make a compact label such as ``O3_5007A`` from an ion and wavelength.

    Parameters
    ----------
    ion_label:
        Observational ion label, for example ``"[O III]"``, ``"He I"``,
        ``"H 4"``, or ``"Mg I]"``.
    wavelength:
        Laboratory wavelength.  Angstrom wavelengths are rounded to the nearest
        integer in the compact label.
    unit:
        Wavelength unit suffix.  The default is ``"A"``.
    """

    elem, stage = _ion_to_parts(ion_label)
    wave = _parse_float(wavelength)
    if elem is None or stage is None or wave is None:
        return None
    suffix = str(unit)
    if suffix.lower() in {"a", "angstrom", "angstroms"}:
        wave_text = str(int(round(wave)))
        suffix = "A"
    else:
        wave_text = (f"{wave:.4f}".rstrip("0").rstrip("."))
    return f"{elem}{stage}_{wave_text}{suffix}"


def parse_line_label(label: str) -> dict:
    """Parse compact labels such as ``O3_5007A`` or ``Ne3_15.5um``.

    Returns a dictionary containing the element symbol, ion stage, CHIANTI-style
    ion name, wavelength, and unit.
    """

    text = str(label).strip()
    m = re.fullmatch(r"([A-Z][a-z]?)(\d+)_([0-9]+(?:\.[0-9]+)?)(A|AA|Angstrom|um|micron|cm|nm)", text)
    if not m:
        raise ValueError(f"Could not parse line label {label!r}; expected e.g. 'O3_5007A'.")
    elem = _ELEMENT_CASE.get(m.group(1).upper(), m.group(1))
    stage = int(m.group(2))
    wave = float(m.group(3))
    unit = m.group(4)
    roman = _INT_ROMAN.get(stage, str(stage))
    ion = f"{elem.lower()}_{roman.lower()}"
    return {
        "label": text,
        "element": elem,
        "ion_stage": stage,
        "ion": ion,
        "wavelength": wave,
        "unit": "A" if unit in {"A", "AA", "Angstrom"} else unit,
    }


def classify_line(ion_label: str, mult: str | None = None) -> str:
    """Classify an observed line as ``CEL``, ``RL``, ``H``, or ``unknown``."""

    ion_text = str(ion_label).strip()
    mult_text = "" if mult is None else str(mult).strip().upper()
    clean = _clean_ion_text(ion_text).upper()

    if clean.startswith("H ") or re.fullmatch(r"H\s*\d+", clean):
        return "H"
    if mult_text.startswith("F") or ion_text.startswith("[") or ion_text.endswith("]"):
        return "CEL"
    if mult_text.startswith("V"):
        return "RL"
    if clean.startswith("HE I") or clean.startswith("HE II"):
        return "RL"
    return "unknown"


def _read_pipe_table4(path: Path):
    rows = []
    last_measured_index = None
    with path.open("r", encoding="utf-8") as fh:
        for line_no, line in enumerate(fh, start=1):
            raw = line.rstrip("\n")
            if not raw.strip() or raw.lstrip().startswith("#"):
                continue
            parts = raw.split("|")
            if len(parts) != 16:
                raise ValueError(f"Expected 16 pipe-delimited fields in {path} line {line_no}, got {len(parts)}")
            (
                png,
                name,
                ref,
                lab,
                ion,
                obs,
                flux,
                e_flux,
                inten,
                e_inten_low,
                e_inten_high,
                mult,
                low,
                up,
                g1,
                g2,
            ) = parts

            flux_note = "*" if "*" in flux else ""
            inten_note = "*" if "*" in inten else ""
            g2_note = "*" if "*" in g2 else ""
            is_blend = bool(flux_note or inten_note or g2_note)
            row = {
                "row_index": len(rows),
                "source_line_number": line_no,
                "png": png.strip(),
                "object_name": name.strip(),
                "reference": ref.strip(),
                "wavelength_lab": _parse_float(lab),
                "ion_label": ion.strip(),
                "wavelength_obs": _parse_float(obs),
                "flux_obs": _parse_float(flux),
                "flux_obs_note": flux_note,
                "flux_obs_err_percent": _parse_float(e_flux),
                "intensity_dered": _parse_float(inten),
                "intensity_dered_note": inten_note,
                "intensity_err_low_percent": _parse_float(e_inten_low),
                "intensity_err_high_percent": _parse_float(e_inten_high),
                "multiplet": mult.strip(),
                "lower_term": low.strip(),
                "upper_term": up.strip(),
                "g_lower": _parse_int(g1),
                "g_upper": _parse_int(g2),
                "g_upper_note": g2_note,
                "is_blend": is_blend,
                "blend_parent_index": last_measured_index if is_blend else None,
            }
            row["ion"] = _ion_to_chianti_name(row["ion_label"])
            row["line_label"] = make_line_label(row["ion_label"], row["wavelength_lab"])
            row["line_kind"] = classify_line(row["ion_label"], row["multiplet"])
            rows.append(row)
            if not is_blend and (row["flux_obs"] is not None or row["intensity_dered"] is not None):
                last_measured_index = row["row_index"]
    return LineTable(rows, metadata={"format": "cds_table4", "source": str(path)})


def read_cds_line_table(path, readme: str | Path | None = None) -> LineTable:
    """Read a CDS/VizieR pipe-delimited emission-line table.

    The current parser targets the pipe-delimited form of ``table4.dat`` from
    Danehkar (2021, ApJS, 257, 58).  The ``readme`` argument is accepted for API
    clarity and future fixed-width parsing, but the current pipe-delimited file
    already contains all necessary column separators.
    """

    table = _read_pipe_table4(Path(path))
    if readme is not None:
        table.metadata["readme"] = str(readme)
    return table


def read_line_table(path, *, format: str = "auto", readme: str | Path | None = None) -> LineTable:
    """Read an observed emission-line table and return a normalized ``LineTable``.

    Parameters
    ----------
    path:
        Input file path.
    format:
        ``"auto"`` or ``"cds"``.  ``"auto"`` currently recognizes the
        pipe-delimited CDS table4 layout.
    readme:
        Optional CDS ``ReadMe`` path for provenance.
    """

    fmt = str(format).lower()
    if fmt not in {"auto", "cds", "vizier"}:
        raise ValueError("Unsupported line-table format {!r}; use 'auto' or 'cds'.".format(format))
    return read_cds_line_table(path, readme=readme)


def select_object(table: Iterable[dict], *, name: str | None = None, png: str | None = None, reference: str | None = None) -> LineTable:
    """Select rows for one object by object name, PNG name, and/or reference."""

    out = []
    name_norm = None if name is None else str(name).strip().lower()
    png_norm = None if png is None else str(png).strip().lower()
    ref_norm = None if reference is None else str(reference).strip().lower()
    for row in table:
        if name_norm is not None and str(row.get("object_name", "")).strip().lower() != name_norm:
            continue
        if png_norm is not None and str(row.get("png", "")).strip().lower() != png_norm:
            continue
        if ref_norm is not None and str(row.get("reference", "")).strip().lower() != ref_norm:
            continue
        out.append(dict(row))
    meta = getattr(table, "metadata", {}).copy() if hasattr(table, "metadata") else {}
    meta.update({"selection_name": name, "selection_png": png, "selection_reference": reference})
    return LineTable(out, metadata=meta)


def _normalize_ion_query(ion: str | None):
    if ion is None:
        return None
    text = str(ion).strip()
    if "_" in text:
        return text.lower()
    return _ion_to_chianti_name(text)


def _row_value(row: dict, value_col: str):
    val = row.get(value_col)
    if val is None:
        return None
    try:
        if np.isnan(val):
            return None
    except TypeError:
        pass
    return float(val)


def get_line_intensity(
    table: Iterable[dict],
    label: str | None = None,
    *,
    ion: str | None = None,
    wavelength: float | None = None,
    value_col: str = "intensity_dered",
    tolerance: float = 2.0,
    allow_blends: bool = False,
):
    """Return the intensity/flux for a line in a normalized observation table.

    Lines may be selected by compact label, e.g. ``"O3_5007A"``, or by
    ``ion="o_iii", wavelength=5007``.  The nearest matching wavelength within
    ``tolerance`` Angstrom is used.
    """

    target_ion = _normalize_ion_query(ion)
    target_wave = wavelength
    target_label = None
    if label is not None:
        parsed = parse_line_label(label)
        target_label = parsed["label"]
        target_ion = parsed["ion"]
        target_wave = parsed["wavelength"]

    candidates = []
    for row in table:
        if not allow_blends and row.get("is_blend"):
            continue
        if target_label is not None and row.get("line_label") == target_label:
            val = _row_value(row, value_col)
            if val is not None:
                candidates.append((0.0, row, val))
            continue
        if target_ion is not None and row.get("ion") != target_ion:
            continue
        if target_wave is None:
            continue
        wave = row.get("wavelength_lab")
        if wave is None:
            continue
        delta = abs(float(wave) - float(target_wave))
        if delta <= tolerance:
            val = _row_value(row, value_col)
            if val is not None:
                candidates.append((delta, row, val))

    if not candidates:
        raise KeyError(f"No line found for label={label!r}, ion={ion!r}, wavelength={wavelength!r}.")
    candidates.sort(key=lambda item: item[0])
    return candidates[0][2]


def _sum_waves(table, ion, expr: str, value_col: str, tolerance: float):
    vals = []
    for token in re.findall(r"\d+(?:\.\d+)?", expr):
        vals.append(get_line_intensity(table, ion=ion, wavelength=float(token), value_col=value_col, tolerance=tolerance))
    if not vals:
        raise ValueError(f"No wavelengths found in expression {expr!r}.")
    return float(np.sum(vals))


def calc_line_ratio_from_table(
    table: Iterable[dict],
    *,
    wave_ratio: str | None = None,
    ratio: str | None = None,
    ion: str | None = None,
    value_col: str = "intensity_dered",
    tolerance: float = 2.0,
):
    """Compute a line ratio from an observed line table.

    Examples
    --------
    ``wave_ratio="4363/(5007+4959)", ion="o_iii"`` computes the classic
    [O III] temperature-sensitive ratio from dereddened intensities.

    Compact label expressions such as ``ratio="O3_4363A/(O3_5007A+O3_4959A)"``
    are also supported.
    """

    expr = ratio if ratio is not None else wave_ratio
    if expr is None:
        raise ValueError("Provide wave_ratio= or ratio=.")
    text = str(expr).replace(" ", "")
    if "/" not in text:
        raise ValueError("Ratio expression must contain '/'.")
    num, den = text.split("/", 1)
    den = den.strip()
    if den.startswith("(") and den.endswith(")"):
        den = den[1:-1]

    if re.search(r"[A-Za-z]", text) and ion is None:
        def eval_label_sum(part):
            labels = [tok for tok in part.split("+") if tok]
            if not labels:
                raise ValueError(f"No labels found in expression part {part!r}.")
            return float(np.sum([get_line_intensity(table, label=lab, value_col=value_col, tolerance=tolerance) for lab in labels]))
        return eval_label_sum(num) / eval_label_sum(den)

    if ion is None:
        raise ValueError("ion= is required for wavelength-only ratios.")
    numerator = _sum_waves(table, ion, num, value_col, tolerance)
    denominator = _sum_waves(table, ion, den, value_col, tolerance)
    return numerator / denominator


def _find_line_row(
    table: Iterable[dict],
    *,
    label: str | None = None,
    ion: str | None = None,
    wavelength: float | None = None,
    value_col: str = "intensity_dered",
    tolerance: float = 2.0,
    allow_blends: bool = False,
):
    """Return the best matching line row and value for an observed line."""

    target_ion = _normalize_ion_query(ion)
    target_wave = wavelength
    target_label = None
    if label is not None:
        parsed = parse_line_label(label)
        target_label = parsed["label"]
        target_ion = parsed["ion"]
        target_wave = parsed["wavelength"]

    candidates = []
    for row in table:
        if not allow_blends and row.get("is_blend"):
            continue
        if target_label is not None and row.get("line_label") == target_label:
            val = _row_value(row, value_col)
            if val is not None:
                candidates.append((0.0, row, val))
            continue
        if target_ion is not None and row.get("ion") != target_ion:
            continue
        if target_wave is None:
            continue
        wave = row.get("wavelength_lab")
        if wave is None:
            continue
        delta = abs(float(wave) - float(target_wave))
        if delta <= tolerance:
            val = _row_value(row, value_col)
            if val is not None:
                candidates.append((delta, row, val))
    if not candidates:
        raise KeyError(f"No line found for label={label!r}, ion={ion!r}, wavelength={wavelength!r}.")
    candidates.sort(key=lambda item: item[0])
    return candidates[0][1], candidates[0][2]


def _line_flux_spec_from_row(row: dict, value_col: str, err_low_col: str | None, err_high_col: str | None):
    value = _row_value(row, value_col)
    if value is None:
        raise ValueError("Selected line has no finite intensity/flux value.")
    err_low_pct = 0.0 if err_low_col is None or row.get(err_low_col) is None else float(row.get(err_low_col))
    err_high_pct = err_low_pct if err_high_col is None or row.get(err_high_col) is None else float(row.get(err_high_col))
    return (float(value), abs(float(value)) * abs(err_low_pct) / 100.0, abs(float(value)) * abs(err_high_pct) / 100.0)


def calc_cel_ionic_abundance_from_table(
    table: Iterable[dict],
    *,
    ion: str,
    wavelength: float,
    temperature,
    density,
    value_col: str = "intensity_dered",
    err_low_col: str | None = "intensity_err_low_percent",
    err_high_col: str | None = "intensity_err_high_percent",
    hbeta_flux=100.0,
    h_i_aeff_data=None,
    wave: float | str | Sequence[float] | None = None,
    level_num: int | None = 5,
    tolerance: float = 2.0,
    allow_blends: bool = False,
    error_method: str | None = None,
    nsample: int = 1000,
    sample_distribution: str = "normal",
    ci: float = 68.0,
    random_seed: int | None = None,
    keep_samples: bool = True,
    pop_solver: str | None = None,
    root: str | None = None,
    rc_root: str | None = None,
    elj_data=None,
    omij_data=None,
    aij_data=None,
):
    """Calculate a CEL ionic abundance from one line in an observed table.

    The line intensity is selected by ``ion`` and ``wavelength`` and passed to
    :func:`chianti_tools.calc_abundance`.  If ``error_method="mc"`` is used,
    the table's lower/upper percent intensity-error columns are converted to an
    absolute line-flux uncertainty before Monte Carlo propagation.
    """

    from .diagnostics import calc_abundance

    row, _value = _find_line_row(
        table,
        ion=ion,
        wavelength=float(wavelength),
        value_col=value_col,
        tolerance=tolerance,
        allow_blends=allow_blends,
    )
    line_flux = _line_flux_spec_from_row(row, value_col, err_low_col, err_high_col)
    use_wave = wavelength if wave is None else wave
    result = calc_abundance(
        ion,
        temperature=temperature,
        density=density,
        line_flux=line_flux,
        hbeta_flux=hbeta_flux,
        h_i_aeff_data=h_i_aeff_data,
        wave=use_wave,
        elj_data=elj_data,
        omij_data=omij_data,
        aij_data=aij_data,
        level_num=level_num,
        root=root,
        rc_root=rc_root,
        error_method=error_method,
        nsample=nsample,
        sample_distribution=sample_distribution,
        ci=ci,
        random_seed=random_seed,
        keep_samples=keep_samples,
        pop_solver=pop_solver,
    )
    try:
        info = {} if getattr(result, "info", None) is None else dict(result.info)
        info.update({"row": row, "line_flux_spec": line_flux, "value_col": value_col})
        result.info = info
    except Exception:
        pass
    return result



def calc_cel_ionic_abundances_from_table(
    table: Iterable[dict],
    line_specs: Iterable[dict],
    *,
    conditions: dict | None = None,
    value_col: str = "intensity_dered",
    err_low_col: str | None = "intensity_err_low_percent",
    err_high_col: str | None = "intensity_err_high_percent",
    hbeta_flux=100.0,
    h_i_aeff_data=None,
    level_num: int | None = 5,
    tolerance: float = 2.0,
    allow_blends: bool = False,
    error_method: str | None = None,
    nsample: int = 1000,
    sample_distribution: str = "normal",
    ci: float = 68.0,
    random_seed: int | None = None,
    keep_samples: bool = True,
    pop_solver: str | None = None,
    root: str | None = None,
    rc_root: str | None = None,
):
    """Calculate several CEL ionic abundances from one observed table.

    This batch helper is a workflow-level cache around
    :func:`calc_cel_ionic_abundance_from_table`.  It reuses the H I H-beta
    recombination grid and CHIANTI atomic arrays for repeated lines of the same
    ion, which is useful for PB 6-style abundance benchmarks containing line
    pairs such as [O III] 4959/5007, [S II] 6716/6731, [Cl III] 5518/5538, and
    [Ar IV] 4711/4740.

    ``line_specs`` is an iterable of dictionaries.  Required keys are ``ion``
    and ``wavelength``.  Optional keys include ``temperature``, ``density``,
    ``te_key``, ``ne_key``, ``wave``, ``level_num``, ``tolerance``,
    ``allow_blends``, and ``random_seed``.  If ``conditions`` is supplied,
    ``te_key`` and ``ne_key`` are looked up there.

    Returns a list of dictionaries with keys ``spec``, ``result``, ``row``, and
    ``exception``.  This shape lets callers preserve failed rows without
    stopping a full benchmark table.
    """

    from . import rc
    from .diagnostics import _load_atomic_data

    specs = [dict(spec) for spec in line_specs]
    if h_i_aeff_data is None:
        h_i_aeff_data = rc.read_h_i_aeff(rc_root=rc_root, case="b")

    atomic_cache = {}
    out = []
    for idx, spec in enumerate(specs):
        try:
            ion = spec["ion"]
            wavelength = float(spec["wavelength"])
            spec_level_num = spec.get("level_num", level_num)
            cache_key = (str(ion).lower(), int(spec_level_num or 0), root)
            if cache_key not in atomic_cache:
                atomic_cache[cache_key] = _load_atomic_data(ion, level_num=spec_level_num, root=root)
            elj_data, omij_data, aij_data = atomic_cache[cache_key]

            row, _value = _find_line_row(
                table,
                ion=ion,
                wavelength=wavelength,
                value_col=value_col,
                tolerance=float(spec.get("tolerance", tolerance)),
                allow_blends=bool(spec.get("allow_blends", allow_blends)),
            )
            temperature = spec.get("temperature")
            density = spec.get("density")
            if conditions is not None:
                if temperature is None and spec.get("te_key") is not None:
                    temperature = conditions[spec["te_key"]]
                if density is None and spec.get("ne_key") is not None:
                    density = conditions[spec["ne_key"]]
            if temperature is None or density is None:
                raise ValueError("Each line spec needs temperature/density or te_key/ne_key with conditions.")

            result = calc_cel_ionic_abundance_from_table(
                table,
                ion=ion,
                wavelength=wavelength,
                temperature=temperature,
                density=density,
                value_col=value_col,
                err_low_col=err_low_col,
                err_high_col=err_high_col,
                hbeta_flux=spec.get("hbeta_flux", hbeta_flux),
                h_i_aeff_data=h_i_aeff_data,
                wave=spec.get("wave", wavelength),
                level_num=spec_level_num,
                tolerance=float(spec.get("tolerance", tolerance)),
                allow_blends=bool(spec.get("allow_blends", allow_blends)),
                error_method=error_method,
                nsample=nsample,
                sample_distribution=sample_distribution,
                ci=ci,
                random_seed=spec.get("random_seed", None if random_seed is None else int(random_seed) + idx),
                keep_samples=keep_samples,
                pop_solver=pop_solver,
                root=root,
                rc_root=rc_root,
                elj_data=elj_data,
                omij_data=omij_data,
                aij_data=aij_data,
            )
            out.append({"spec": spec, "result": result, "row": row, "exception": None})
        except Exception as exc:
            out.append({"spec": spec, "result": None, "row": None, "exception": exc})
    return out
