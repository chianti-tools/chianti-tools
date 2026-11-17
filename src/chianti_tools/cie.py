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


@dataclass(frozen=True)
class ColFit:
    """Voronov (1997) electron-impact ionization fit."""

    z: int
    n_bound: int
    de_ev: float
    p: float
    a: float
    x: float
    k: float


@dataclass(frozen=True)
class RRFit:
    """Badnell (2006) radiative recombination fit."""

    z: int
    n_before: int
    a: float
    b: float
    t0: float
    t1: float
    c: float | None = None
    t2: float | None = None


@dataclass(frozen=True)
class HDRFit:
    """High-temperature dielectronic recombination fit."""

    z: int
    n_after: int
    a: float
    b: float
    t0: float
    t1: float


@dataclass(frozen=True)
class LDRFit:
    """Low-temperature dielectronic recombination fit."""

    z: int
    n_after: int
    a: float
    b: float
    c: float
    d: float
    f: float
    order: int = 0


@dataclass(frozen=True)
class AtomicFitData:
    """Parsed atomic rate-fit tables for the analytic CIE method."""

    col: Mapping[tuple[int, int], ColFit]
    rr: Mapping[tuple[int, int], RRFit]
    hdr: Mapping[tuple[int, int], HDRFit]
    ldr: Mapping[tuple[int, int], tuple[LDRFit, ...]]
    path: Path




def _method_name(method: str) -> str:
    text = str(method).strip().lower().replace("-", "_")
    if text in {"chianti", "ioneq", "table", "tabulated"}:
        return "chianti"
    if text in {"fit", "analytic", "rates", "rate_fit", "ratefit"}:
        return "fit"
    raise ValueError("method must be 'chianti' or 'fit'/'analytic'.")


def default_atomic_path(path: str | Path | None = None) -> Path:
    """Return the default bundled atomic rate-fit data folder.

    The source tree stores the folder at ``<project-root>/atomic``.  A custom
    path can be supplied with ``atomic_path=...`` in the fit-based CIE routines.
    """

    if path is not None:
        out = Path(path).expanduser()
    else:
        out = Path(__file__).resolve().parents[2] / "atomic"
        if not out.exists():
            out = Path(__file__).absolute().parent / "atomic"
    if not out.exists():
        raise FileNotFoundError(
            f"Atomic rate-fit folder not found: {out}. "
            "Pass atomic_path=... or include the project-root atomic/ folder."
        )
    return out


def _find_atomic_file(root: Path, candidates: tuple[str, ...]) -> Path:
    for cand in candidates:
        p = root / cand
        if p.exists():
            return p
    for cand in candidates:
        name = Path(cand).name
        hits = list(root.rglob(name))
        if hits:
            return hits[0]
    raise FileNotFoundError(f"Could not find any of {candidates!r} under {root}")


def _parse_col(path: Path) -> dict[tuple[int, int], ColFit]:
    out: dict[tuple[int, int], ColFit] = {}
    with path.open(errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split()
            try:
                z = int(parts[-9])
                n_bound = int(parts[-8])
                de_ev = float(parts[-7])
                p = float(parts[-6])
                a = float(parts[-5])
                x = float(parts[-4])
                k = float(parts[-3])
            except Exception:
                continue
            out[(z, n_bound)] = ColFit(z, n_bound, de_ev, p, a, x, k)
    return out


def _parse_rr(path: Path) -> dict[tuple[int, int], RRFit]:
    out: dict[tuple[int, int], RRFit] = {}
    with path.open(errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("-") or s.startswith("Z|"):
                continue
            if "|" not in s:
                continue
            parts = [p.strip() for p in s.split("|")]
            if len(parts) < 6:
                continue
            try:
                z = int(parts[0])
                n_before = int(parts[1])
                a = float(parts[2])
                b = float(parts[3])
                t0 = float(parts[4])
                t1 = float(parts[5])
                c = float(parts[6]) if len(parts) > 6 and parts[6] else None
                t2 = float(parts[7]) if len(parts) > 7 and parts[7] else None
            except Exception:
                continue
            out[(z, n_before)] = RRFit(z, n_before, a, b, t0, t1, c, t2)
    return out


def _parse_hdr(path: Path) -> dict[tuple[int, int], HDRFit]:
    out: dict[tuple[int, int], HDRFit] = {}
    with path.open(errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 6:
                continue
            try:
                z = int(parts[0])
                n_after = int(parts[1])
                a, b, t0, t1 = map(float, parts[2:6])
            except Exception:
                continue
            out[(z, n_after)] = HDRFit(z, n_after, a, b, t0, t1)
    return out


def _parse_ldr(path: Path) -> dict[tuple[int, int], tuple[LDRFit, ...]]:
    tmp: dict[tuple[int, int], list[LDRFit]] = {}
    order_count: dict[tuple[int, int], int] = {}
    with path.open(errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 7:
                continue
            try:
                z = int(parts[0])
                n_after = int(parts[1])
                a, b, c, d, f = map(float, parts[2:7])
            except Exception:
                continue
            key = (z, n_after)
            order = order_count.get(key, 0)
            order_count[key] = order + 1
            tmp.setdefault(key, []).append(LDRFit(z, n_after, a, b, c, d, f, order))
    return {k: tuple(v) for k, v in tmp.items()}


@lru_cache(maxsize=8)
def _read_atomic_fit_data_cached(path_str: str, signature: tuple[tuple[str, int, int], ...]) -> AtomicFitData:
    root = Path(path_str)
    col_file = _find_atomic_file(root, ("col/cfit.dat", "cfit.dat"))
    rec_file = _find_atomic_file(root, ("rec/table1.dat", "table1.dat"))
    hdr_file = _find_atomic_file(root, ("die/hdr.dat", "hdr.dat"))
    ldr_file = _find_atomic_file(root, ("die/ldr.dat", "ldr.dat"))
    return AtomicFitData(
        col=_parse_col(col_file),
        rr=_parse_rr(rec_file),
        hdr=_parse_hdr(hdr_file),
        ldr=_parse_ldr(ldr_file),
        path=root,
    )


def read_atomic_fit_data(atomic_path: str | Path | None = None) -> AtomicFitData:
    """Read the bundled/custom atomic rate-fit data used by ``method='fit'``."""

    root = default_atomic_path(atomic_path)
    files = [
        _find_atomic_file(root, ("col/cfit.dat", "cfit.dat")),
        _find_atomic_file(root, ("rec/table1.dat", "table1.dat")),
        _find_atomic_file(root, ("die/hdr.dat", "hdr.dat")),
        _find_atomic_file(root, ("die/ldr.dat", "ldr.dat")),
    ]
    signature = tuple((str(p.relative_to(root)), int(p.stat().st_mtime_ns), int(p.stat().st_size)) for p in files)
    return _read_atomic_fit_data_cached(str(root.resolve()), signature)


def _col_rate(temperature: float, fit: ColFit | None) -> float:
    if fit is None or temperature <= 0.0:
        return 0.0
    te_ev = temperature * 8.617385e-5
    if te_ev <= 0.0:
        return 0.0
    u = fit.de_ev / te_ev
    if u > 700.0:
        return 0.0
    try:
        return fit.a * (1.0 + fit.p * np.sqrt(u)) / (fit.x + u) * (u ** fit.k) * np.exp(-u)
    except Exception:
        return 0.0


def _rr_rate(temperature: float, fit: RRFit | None) -> float:
    if fit is None or temperature <= 0.0:
        return 0.0
    b = fit.b
    if fit.c is not None and fit.t2 is not None:
        b = b + fit.c * np.exp(-fit.t2 / temperature)
    x0 = np.sqrt(temperature / fit.t0)
    x1 = np.sqrt(temperature / fit.t1)
    den = x0 * ((1.0 + x0) ** (1.0 - b)) * ((1.0 + x1) ** (1.0 + b))
    return float(fit.a / den) if den > 0.0 else 0.0


def _hdr_rate(temperature: float, fit: HDRFit | None) -> float:
    if fit is None or temperature <= 0.0:
        return 0.0
    if fit.t0 / temperature > 700.0:
        return 0.0
    val = fit.a * (temperature ** -1.5) * np.exp(-fit.t0 / temperature) * (
        1.0 + fit.b * np.exp(-fit.t1 / temperature)
    )
    return float(max(val, 0.0))


def _ldr_rate(temperature: float, fits: tuple[LDRFit, ...] | None) -> float:
    if not fits or temperature <= 0.0:
        return 0.0
    # Nussbaumer--Storey duplicate oxygen entries: first for T < 2e4 K,
    # second for T > 2e4 K.
    if len(fits) == 2 and fits[0].z == 8 and fits[0].n_after in (5, 8):
        use = (fits[0] if temperature < 2.0e4 else fits[1],)
    else:
        use = fits
    t = temperature / 1.0e4
    total = 0.0
    for fit in use:
        poly = fit.a / t + fit.b + fit.c * t + fit.d * t * t
        arg = -fit.f / t
        if arg < -700.0:
            continue
        val = 1.0e-12 * poly * (t ** -1.5) * np.exp(arg)
        if val > 0.0:
            total += float(val)
    return total


def calc_fit_fraction_grid_for_z(
    z: int,
    temperature: float,
    *,
    atomic_path: str | Path | None = None,
    atomic_data: AtomicFitData | None = None,
) -> np.ndarray:
    """Return fit-based CIE fractions for one element at one temperature.

    The returned array is indexed by CHIANTI stage minus one.  For example,
    ``out[0]`` is the neutral fraction and ``out[2]`` is the O III-style
    doubly-ionized fraction for oxygen.
    """

    z = int(z)
    if z < 1 or z > 30:
        raise ValueError("Fit-based CIE currently supports Z=1--30.")
    t = float(temperature)
    if not np.isfinite(t) or t <= 0.0:
        raise ValueError("temperature must be positive and finite.")
    data = atomic_data if atomic_data is not None else read_atomic_fit_data(atomic_path)

    # Internal balance is expressed in N = number of bound electrons:
    # N=Z neutral, N=0 fully stripped.
    logf = np.full(z + 1, -np.inf, dtype=float)
    logf[z] = 0.0
    for n_bound in range(z, 0, -1):
        ion = _col_rate(t, data.col.get((z, n_bound)))
        recomb = (
            _rr_rate(t, data.rr.get((z, n_bound - 1)))
            + _hdr_rate(t, data.hdr.get((z, n_bound)))
            + _ldr_rate(t, data.ldr.get((z, n_bound)))
        )
        if ion <= 0.0:
            logf[n_bound - 1] = -np.inf
        elif recomb <= 0.0:
            logf[n_bound - 1] = logf[n_bound] + 700.0
        else:
            logf[n_bound - 1] = logf[n_bound] + np.log(ion) - np.log(recomb)
    m = np.nanmax(logf)
    if not np.isfinite(m):
        by_bound = np.zeros(z + 1)
        by_bound[z] = 1.0
    else:
        by_bound = np.where(np.isfinite(logf), np.exp(logf - m), 0.0)
        s = float(np.sum(by_bound))
        if s > 0.0:
            by_bound /= s
        else:
            by_bound[:] = 0.0
            by_bound[z] = 1.0

    # Convert N-bound-electron order into CHIANTI stage order:
    # stage = charge + 1 = Z - N + 1.
    by_stage = np.zeros(z + 1)
    for stage in range(1, z + 2):
        n_bound = z - stage + 1
        by_stage[stage - 1] = by_bound[n_bound]
    return by_stage


def calc_fit_ion_fraction(
    ion: str | tuple[str, str | int],
    temperature,
    *,
    atomic_path: str | Path | None = None,
    log_temperature: bool = False,
    return_info: bool = False,
):
    """Compute an approximate CIE ion fraction from atomic rate fits."""

    z, stage, element = ion_to_z_stage(ion)
    x = np.asarray(temperature, dtype=float)
    scalar = x.ndim == 0
    temp = 10.0 ** x.astype(float) if log_temperature else x.astype(float)
    data = read_atomic_fit_data(atomic_path)
    flat = np.ravel(temp)
    out = np.empty_like(flat, dtype=float)
    for i, tv in enumerate(flat):
        by_stage = calc_fit_fraction_grid_for_z(z, float(tv), atomic_data=data)
        out[i] = by_stage[stage - 1]
    out = out.reshape(temp.shape)
    value = float(out) if scalar else out
    if return_info:
        return {
            "ion": f"{element}_{stage}",
            "element": element,
            "z": z,
            "stage": stage,
            "temperature": temperature,
            "log_temperature": float(x) if scalar and log_temperature else (float(np.log10(temp)) if scalar else np.log10(temp)),
            "fraction": value,
            "path": data.path,
            "method": "fit",
            "interpolation": "none; direct adjacent-stage rate-balance solve",
            "atomic_data": "Voronov1997 CI + Badnell2006 RR + high/low-temperature DR fits",
        }
    return value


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
    atomic_path: str | Path | None = None,
    method: str = "chianti",
    log_temperature: bool = False,
    clip: bool = True,
    return_info: bool = False,
):
    """Return a CIE ion fraction for one ion.

    With the default ``method="chianti"``, this interpolates the CHIANTI
    ``ioneq/chianti.ioneq`` table.  With ``method="fit"`` (alias
    ``"analytic"``), it computes an approximate adjacent-stage CIE balance from
    the bundled atomic rate fits in the project-root ``atomic/`` folder.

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

    selected_method = _method_name(method)
    if selected_method == "fit":
        return calc_fit_ion_fraction(
            ion,
            temperature,
            atomic_path=atomic_path,
            log_temperature=log_temperature,
            return_info=return_info,
        )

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
            "method": "chianti",
            "interpolation": "linear fraction vs log10 temperature",
            "clip": bool(clip),
            "temperature_range": (float(table.temperature[0]), float(table.temperature[-1])),
            "log_temperature_range": (float(table.log_temperature[0]), float(table.log_temperature[-1])),
        }
    return value


# User-facing alias with the conventional CIE name.
calc_cie_fraction = calc_ion_fraction
