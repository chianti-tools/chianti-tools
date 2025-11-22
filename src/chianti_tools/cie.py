"""
chianti_tools.cie

Reader and interpolator for CHIANTI collisional-ionization-equilibrium
(CIE) ion fractions from ``ioneq/chianti.ioneq``.

The parser is intentionally lightweight and supports the ``chianti.ioneq`` file
layout used by CHIANTI 6, 7, 8, 9, 10, and 11:

    N_T N_Z
    logT_1 logT_2 ... logT_N
    Z ion_stage f_1 f_2 ... f_N

where ``ion_stage`` is the CHIANTI stage number: 1 is neutral, 2 is singly
ionized, 3 is doubly ionized, etc.  Thus ``O III`` maps to ``Z=8`` and
``stage=3``.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from .io import _ELEMENTS, _Z_BY_ELEMENT, parse_ion_name, _require_root


@dataclass(frozen=True)
class IoneqTable:
    """Parsed CHIANTI ``chianti.ioneq`` table."""

    log_temperature: np.ndarray
    fractions: Mapping[tuple[int, int], np.ndarray]
    path: Path
    n_temperature: int
    n_elements: int

    @property
    def temperature(self) -> np.ndarray:
        """Electron-temperature grid in Kelvin."""

        return 10.0 ** self.log_temperature

    def ion_fraction(self, z: int, stage: int) -> np.ndarray:
        """Return the tabulated fraction array for ``(Z, stage)``."""

        key = (int(z), int(stage))
        try:
            return np.asarray(self.fractions[key], dtype=float)
        except KeyError as exc:
            raise KeyError(f"Ion fraction not available for Z={z}, stage={stage}.") from exc


def ioneq_path(root: str | Path | None = None, path: str | Path | None = None) -> Path:
    """Return the path to ``chianti.ioneq``.

    Parameters
    ----------
    root:
        CHIANTI database root.  The file is expected at
        ``root/ioneq/chianti.ioneq``.
    path:
        Optional direct path to a ``chianti.ioneq`` file.  If supplied, it takes
        precedence over ``root``.
    """

    if path is not None:
        out = Path(path).expanduser()
    else:
        out = _require_root(root) / "ioneq" / "chianti.ioneq"
    if not out.exists():
        raise FileNotFoundError(f"CHIANTI ion-equilibrium file not found: {out}")
    return out


def _float_token(token: str) -> float:
    return float(str(token).replace("D", "E").replace("d", "e"))


def _parse_ioneq_data_line(line: str, n_temperature: int) -> tuple[int, int, list[float]] | None:
    """Parse one physical ``chianti.ioneq`` data line.

    Old CHIANTI files use fixed-width scientific-notation fields.  Extremely
    small fractions can have three-digit exponents (for example ``5.660e-203``),
    causing adjacent fields to appear concatenated when split on whitespace.
    The fixed-width parser is therefore the primary path.
    """

    if len(line) >= 6:
        head = line[:6].split()
        if len(head) >= 2:
            try:
                z = int(head[0])
                stage = int(head[1])
                vals: list[float] = []
                body = line[6:]
                for i in range(n_temperature):
                    chunk = body[i * 10:(i + 1) * 10].strip()
                    vals.append(_float_token(chunk) if chunk else 0.0)
                return z, stage, vals
            except Exception:
                pass

    parts = line.split()
    if len(parts) < 3:
        return None
    try:
        z = int(parts[0])
        stage = int(parts[1])
        vals = [_float_token(x) for x in parts[2:2 + n_temperature]]
        if len(vals) < n_temperature:
            vals.extend([0.0] * (n_temperature - len(vals)))
        return z, stage, vals[:n_temperature]
    except Exception:
        return None


@lru_cache(maxsize=16)
def _read_ioneq_cached(path_str: str, mtime_ns: int, size: int) -> IoneqTable:
    path = Path(path_str)
    lines = path.read_text(errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"{path} is too short to be a CHIANTI chianti.ioneq file.")

    header = lines[0].split()
    if len(header) < 2:
        raise ValueError(f"First line of {path} must contain n_temperature and n_elements.")
    n_temperature = int(header[0])
    n_elements = int(header[1])

    logt_tokens = lines[1].split()
    if len(logt_tokens) < n_temperature:
        raise ValueError(f"Second line of {path} has {len(logt_tokens)} temperatures; expected {n_temperature}.")
    log_temperature = np.asarray([_float_token(x) for x in logt_tokens[:n_temperature]], dtype=float)

    # CHIANTI 6--11 files use one logical record per physical line:
    #   Z stage f_1 ... f_NT
    # Some rows omit trailing zeros, so pad short rows with zeros.
    fractions: dict[tuple[int, int], np.ndarray] = {}
    for line in lines[2:]:
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith(("%", "#", ";")):
            break
        parsed = _parse_ioneq_data_line(line, n_temperature)
        if parsed is None:
            continue
        z, stage, vals_list = parsed
        if z < 1 or z > n_elements or stage < 1 or stage > z + 1:
            continue
        vals = np.asarray(vals_list[:n_temperature], dtype=float)
        vals = np.where(vals < 0.0, 0.0, vals)
        fractions[(z, stage)] = vals

    if not fractions:
        raise ValueError(f"No ion-fraction rows were parsed from {path}.")
    return IoneqTable(
        log_temperature=log_temperature,
        fractions=fractions,
        path=path,
        n_temperature=n_temperature,
        n_elements=n_elements,
    )


def read_ioneq(root: str | Path | None = None, path: str | Path | None = None) -> IoneqTable:
    """Read CHIANTI ``ioneq/chianti.ioneq``.

    The result is cached by file path, mtime, and size, so repeated calls are
    inexpensive while still noticing file replacement.
    """

    p = ioneq_path(root=root, path=path)
    st = p.stat()
    return _read_ioneq_cached(str(p.resolve()), int(st.st_mtime_ns), int(st.st_size))


def clear_cache() -> None:
    """Clear the in-memory ``chianti.ioneq`` table cache."""

    _read_ioneq_cached.cache_clear()


def ion_to_z_stage(ion: str | tuple[str, str | int]) -> tuple[int, int, str]:
    """Return ``(Z, CHIANTI_stage, element)`` for a flexible ion label."""

    element, stage = parse_ion_name(ion)
    try:
        z = _Z_BY_ELEMENT[element]
    except KeyError as exc:
        raise ValueError(f"Unsupported element {element!r}; supported elements are {_ELEMENTS!r}.") from exc
    if stage < 1 or stage > z + 1:
        raise ValueError(f"Ion stage {stage} is outside the allowed range 1..{z+1} for {element}.")
    return z, int(stage), element


def available_ions(root: str | Path | None = None, path: str | Path | None = None) -> list[tuple[str, int]]:
    """Return available ions as ``(element, CHIANTI_stage)`` pairs."""

    table = read_ioneq(root=root, path=path)
    out = []
    for z, stage in sorted(table.fractions):
        if 1 <= z <= len(_ELEMENTS):
            out.append((_ELEMENTS[z - 1], stage))
    return out


def get_ion_fraction_grid(
    ion: str | tuple[str, str | int],
    *,
    root: str | Path | None = None,
    path: str | Path | None = None,
    return_info: bool = False,
):
    """Return tabulated CIE fractions for one ion.

    Returns ``(temperature, fraction)`` by default.  With ``return_info=True``,
    returns a dictionary with temperature, log_temperature, fraction, Z, stage,
    ion, and source path.
    """

    table = read_ioneq(root=root, path=path)
    z, stage, element = ion_to_z_stage(ion)
    frac = table.ion_fraction(z, stage)
    if return_info:
        return {
            "ion": f"{element}_{stage}",
            "element": element,
            "z": z,
            "stage": stage,
            "temperature": table.temperature.copy(),
            "log_temperature": table.log_temperature.copy(),
            "fraction": frac.copy(),
            "path": table.path,
            "n_temperature": table.n_temperature,
            "n_elements": table.n_elements,
        }
    return table.temperature.copy(), frac.copy()


def calc_ion_fraction(
    ion: str | tuple[str, str | int],
    temperature,
    *,
    root: str | Path | None = None,
    path: str | Path | None = None,
    log_temperature: bool = False,
    clip: bool = True,
    return_info: bool = False,
):
    """Interpolate the CHIANTI CIE ion fraction for one ion.

    Parameters
    ----------
    ion:
        Flexible ion label such as ``"O III"``, ``"o_iii"``, ``"OIII"``, or
        ``("o", 3)``.  The stage is the CHIANTI stage number, so ``O III`` is
        stage 3.
    temperature:
        Electron temperature in Kelvin by default.  If ``log_temperature=True``,
        this is interpreted as log10(Te/K).  Scalars and arrays are supported.
    clip:
        If True, temperatures outside the tabulated range are clipped to the
        nearest tabulated endpoint.  If False, out-of-range values return NaN.
    return_info:
        If True, return a dictionary with the interpolated fraction and metadata.

    Notes
    -----
    Interpolation is linear in log10 temperature and linear in the tabulated
    ion fraction.  This matches the common use of CHIANTI ion-equilibrium grids
    without imposing logarithmic interpolation on fractions that can be zero.
    """

    table = read_ioneq(root=root, path=path)
    z, stage, element = ion_to_z_stage(ion)
    frac_grid = table.ion_fraction(z, stage)

    x = np.asarray(temperature, dtype=float)
    scalar = x.ndim == 0
    logt = x.astype(float) if log_temperature else np.log10(x.astype(float))
    if not clip:
        out = np.interp(logt, table.log_temperature, frac_grid)
        outside = (logt < table.log_temperature[0]) | (logt > table.log_temperature[-1])
        out = np.where(outside, np.nan, out)
    else:
        logt_clip = np.clip(logt, table.log_temperature[0], table.log_temperature[-1])
        out = np.interp(logt_clip, table.log_temperature, frac_grid)
    out = np.asarray(out, dtype=float)

    if scalar:
        value = float(out)
    else:
        value = out

    if return_info:
        return {
            "ion": f"{element}_{stage}",
            "element": element,
            "z": z,
            "stage": stage,
            "temperature": temperature,
            "log_temperature": float(logt) if scalar else logt,
            "fraction": value,
            "path": table.path,
            "interpolation": "linear fraction vs log10 temperature",
            "clip": bool(clip),
            "temperature_range": (float(table.temperature[0]), float(table.temperature[-1])),
            "log_temperature_range": (float(table.log_temperature[0]), float(table.log_temperature[-1])),
        }
    return value


# User-facing alias with the conventional CIE name.
calc_cie_fraction = calc_ion_fraction
