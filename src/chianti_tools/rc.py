"""ASCII/TEXT recombination-data readers for AtomNeb-style rc_data trees."""

from __future__ import annotations

from pathlib import Path
from typing import Any
import shutil
import urllib.request
import zipfile

import numpy as np


RC_SUBDIRS = {
    "collection": "rc_collection",
    "ppb91": "rc_PPB91",
    "sh95": "rc_SH95",
    "pfsd12": "rc_he_ii_PFSD12",
    "fsl13": "rc_n_iii_FSL13",
    "ssb17": "rc_o_iii_SSB17",
}


_DEFAULT_RC_ROOT: Path | None = None


RC_DATA_REPOSITORY = "https://github.com/atomneb/rc2atomneb"
RC_DATA_ZIP_URL = "https://github.com/atomneb/rc2atomneb/archive/refs/heads/main.zip"


def _package_root() -> Path:
    """Return the installed/source package root directory."""

    here = Path(__file__).resolve()
    if here.parent.parent.name == "src":
        return here.parent.parent.parent
    return here.parent.parent


def bundled_rc_path() -> Path:
    """Return the conventional bundled rc_data path ``<package>/rc_data``."""

    return _package_root() / "rc_data"


def _is_rc_data_root(path: str | Path) -> bool:
    """Return True if a directory looks like AtomNeb/rc2atomneb rc_data."""

    p = Path(path)
    if not p.exists() or not p.is_dir():
        return False
    required_any = [
        p / "rc_SH95",
        p / "rc_collection",
        p / "rc_PPB91",
        p / "rc_he_ii_PFSD12",
        p / "rc_n_iii_FSL13",
        p / "rc_o_iii_SSB17",
    ]
    return any(x.exists() and x.is_dir() for x in required_any)


def _announce_rc_root(root: str | Path) -> None:
    """Print a short user-facing recombination-data root message."""

    print(f"chianti-tools: using recombination line data at {Path(root).expanduser().resolve()}")


def _find_default_rc_root() -> Path | None:
    """Return configured root or bundled rc_data when available."""

    if _DEFAULT_RC_ROOT is not None:
        return _DEFAULT_RC_ROOT
    bundled = bundled_rc_path()
    if _is_rc_data_root(bundled):
        return bundled
    return None


def _find_extracted_rc_data(parent: Path) -> Path:
    """Find rc_data after extracting the rc2atomneb repository ZIP."""

    parent = Path(parent)
    direct = parent / "rc_data"
    if _is_rc_data_root(direct):
        return direct
    if _is_rc_data_root(parent):
        return parent

    candidates = []
    for p in parent.rglob("rc_data"):
        if _is_rc_data_root(p):
            candidates.append(p)
    if candidates:
        candidates.sort(key=lambda p: (len(p.relative_to(parent).parts), str(p)))
        return candidates[0]

    listing = []
    for p in sorted(parent.iterdir()):
        kind = "dir" if p.is_dir() else "file"
        listing.append(f"{kind}: {p.name}")
    raise RuntimeError(
        "Could not identify rc_data in downloaded rc2atomneb archive.\n"
        f"Extraction directory: {parent}\n"
        "Top-level extracted entries:\n  "
        + "\n  ".join(listing[:80])
        + "\n\nManual workaround: clone https://github.com/atomneb/rc2atomneb and call "
          "chianti_tools.rc.set_rc_root('/path/to/rc2atomneb/rc_data')."
    )


def download_rc(
    *,
    dest: str | Path | None = None,
    overwrite: bool = False,
    url: str = RC_DATA_ZIP_URL,
) -> Path:
    """Download AtomNeb/rc2atomneb ``rc_data`` into ``<package>/rc_data``.

    The source repository is ``https://github.com/atomneb/rc2atomneb``.  The
    function downloads the repository ZIP archive, extracts its ``rc_data``
    directory, moves it to the destination, sets it as the active rc root, and
    returns the destination path.

    Parameters
    ----------
    dest:
        Destination directory. Defaults to ``<package>/rc_data``.
    overwrite:
        Replace an existing destination when ``True``. When ``False`` and the
        destination already exists, no download is performed.
    url:
        ZIP archive URL. Defaults to the main branch of atomneb/rc2atomneb.
    """

    dest = Path(dest).expanduser() if dest is not None else bundled_rc_path()

    if _is_rc_data_root(dest) and not overwrite:
        print(f"chianti-tools: recombination line data already exists at {dest}; not downloading again.")
        set_rc_root(dest)
        return dest

    dest.parent.mkdir(parents=True, exist_ok=True)
    tmpdir = dest.parent / ".rc_data_download"
    if tmpdir.exists():
        shutil.rmtree(tmpdir)
    tmpdir.mkdir(parents=True)

    archive = tmpdir / "rc2atomneb-main.zip"
    print(f"chianti-tools: downloading recombination line data from {url}")
    urllib.request.urlretrieve(url, archive)

    print(f"chianti-tools: unpacking {archive}")
    with zipfile.ZipFile(archive, "r") as z:
        z.extractall(tmpdir)

    extracted = _find_extracted_rc_data(tmpdir)
    if dest.exists():
        shutil.rmtree(dest)
    shutil.copytree(extracted, dest)

    shutil.rmtree(tmpdir, ignore_errors=True)
    set_rc_root(dest)
    return dest



def set_rc_root(rc_root: str | Path) -> Path:
    """Set the default AtomNeb ``rc_data`` root used by recombination readers."""

    global _DEFAULT_RC_ROOT
    _DEFAULT_RC_ROOT = Path(rc_root).expanduser()
    _announce_rc_root(_DEFAULT_RC_ROOT)
    return _DEFAULT_RC_ROOT


def get_rc_root() -> Path | None:
    """Return the configured default ``rc_data`` root or bundled data if present."""

    return _find_default_rc_root()


def _require_rc_root(rc_root: str | Path | None = None) -> Path:
    if rc_root is not None:
        out = Path(rc_root).expanduser()
        _announce_rc_root(out)
        return out
    found = _find_default_rc_root()
    if found is not None:
        return found
    raise ValueError(
        "rc_data root is not set and bundled rc_data were not found. "
        "Pass rc_root=..., call chianti_tools.rc.set_rc_root(...), or download "
        "the AtomNeb/rc2atomneb recombination data with chianti_tools.rc.download_rc() or chianti_tools.download_rc()."
    )


def _trim_info(data: dict, keep: set[str], all_info: bool) -> dict:
    if all_info:
        return data
    return {k: v for k, v in data.items() if k in keep}


def rc_path(rc_root: str | Path | None, collection: str, filename: str | None = None) -> Path:
    """Return a path inside an AtomNeb ``rc_data`` source tree."""

    root = _require_rc_root(rc_root)
    sub = RC_SUBDIRS.get(collection.lower(), collection)
    path = root / sub
    return path / filename if filename else path


def available_rc_files(rc_root: str | Path | None = None) -> dict[str, list[Path]]:
    """List available recombination ASCII/TEXT files by collection."""

    out: dict[str, list[Path]] = {}
    root = _require_rc_root(rc_root)
    for key, sub in RC_SUBDIRS.items():
        folder = root / sub
        if folder.exists():
            out[key] = sorted([p for p in folder.iterdir() if p.is_file()])
    return out


def _noncomment_lines(path: Path) -> list[str]:
    lines = []
    for raw in path.read_text(errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("#") or s.startswith("%"):
            continue
        lines.append(s)
    return lines


def read_numeric_table(path: str | Path, skip_first: int = 0) -> np.ndarray:
    """Read a whitespace-separated numeric table with ragged-row padding."""

    rows = []
    for line in _noncomment_lines(Path(path))[skip_first:]:
        vals = []
        for tok in line.replace(",", " ").split():
            try:
                vals.append(float(tok.replace("D", "E").replace("d", "e")))
            except Exception:
                pass
        if vals:
            rows.append(vals)
    if not rows:
        return np.zeros((0, 0), dtype=float)
    ncol = max(len(r) for r in rows)
    arr = np.full((len(rows), ncol), np.nan, dtype=float)
    for i, row in enumerate(rows):
        arr[i, : len(row)] = row
    return arr


def read_sh95_file(
    path: str | Path,
    atomneb_compatible: bool = False,
    all_info: bool = False,
) -> dict[str, Any]:
    """Read one Storey & Hummer 1995 SH95 coefficient file.

    By default, ``aeff`` excludes the first two temperature/density columns
    because these are returned separately as ``temperature`` and ``density``.
    Set ``atomneb_compatible=True`` to keep the first two columns in ``aeff``.
    Set ``all_info=True`` to include file path and grid-size metadata.
    """

    path = Path(path)
    lines = _noncomment_lines(path)
    if not lines:
        data = {"file": str(path), "temp_num": 0, "dens_num": 0, "aeff": np.zeros((0, 0)), "temperature": np.array([]), "density": np.array([]), "atomneb_compatible": atomneb_compatible}
        return _trim_info(data, {"aeff", "temperature", "density"}, all_info)
    header = lines[0].split()
    temp_num = int(float(header[0])) if header else 0
    dens_num = int(float(header[1])) if len(header) > 1 else 0
    ngrid = temp_num * dens_num
    arr = read_numeric_table(path, skip_first=1)
    if ngrid > 0:
        arr = arr[:ngrid, :302] if arr.shape[1] >= 302 else arr[:ngrid, :]
    temperature = arr[:, 0] if arr.size else np.array([])
    density = arr[:, 1] if arr.shape[1] >= 2 else np.array([])
    aeff = arr if atomneb_compatible else (arr[:, 2:] if arr.shape[1] >= 3 else np.zeros((arr.shape[0], 0)))
    data = {
        "file": str(path),
        "temp_num": temp_num,
        "dens_num": dens_num,
        "aeff": aeff,
        "temperature": temperature,
        "density": density,
        "atomneb_compatible": atomneb_compatible,
    }
    return _trim_info(data, {"aeff", "temperature", "density"}, all_info)


def read_h_i_aeff(
    rc_root: str | Path | None = None,
    case: str = "b",
    atomneb_compatible: bool = False,
    all_info: bool = False,
) -> dict[str, Any]:
    """Read H I effective recombination data from ``rc_SH95``. Default is case B."""

    case = case.lower().strip()
    if case not in {"a", "b"}:
        raise ValueError("case must be 'a' or 'b'")
    return read_sh95_file(
        rc_path(rc_root, "sh95", f"h_ii_aeff_{case}.dat"),
        atomneb_compatible=atomneb_compatible,
        all_info=all_info,
    )


def read_he_ii_aeff(
    rc_root: str | Path | None = None,
    case: str = "a",
    atomneb_compatible: bool = False,
    all_info: bool = False,
) -> dict[str, Any]:
    """Read He II effective recombination data from ``rc_SH95``."""

    case = case.lower().strip()
    if case not in {"a", "b"}:
        raise ValueError("case must be 'a' or 'b'")
    return read_sh95_file(
        rc_path(rc_root, "sh95", f"he_iii_aeff_{case}.dat"),
        atomneb_compatible=atomneb_compatible,
        all_info=all_info,
    )


def read_collection_file(rc_root: str | Path | None, name: str) -> dict[str, Any]:
    """Read one file from ``rc_collection`` as a numeric table."""

    path = rc_path(rc_root, "collection", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def read_ppb91_file(rc_root: str | Path | None, name: str) -> dict[str, Any]:
    """Read one PPB91 source file as a numeric table."""

    path = rc_path(rc_root, "ppb91", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def read_pfsd12_file(rc_root: str | Path | None, name: str) -> dict[str, Any]:
    """Read one PFSD12 He I source file as a numeric table."""

    path = rc_path(rc_root, "pfsd12", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def read_fsl13_file(rc_root: str | Path | None, name: str) -> dict[str, Any]:
    """Read one FSL13 N III source file as a numeric table."""

    path = rc_path(rc_root, "fsl13", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def find_ssb17_oii_lines(rc_root: str | Path | None = None) -> Path:
    """Find ``OIIlines_ABC`` or ``OIIlines_ABC.txt`` for SSB17."""

    folder = rc_path(rc_root, "ssb17")
    for name in ["OIIlines_ABC.txt", "OIIlines_ABC"]:
        path = folder / name
        if path.exists():
            return path
    raise FileNotFoundError(
        "SSB17 O II data not found. Download OIIlines_ABC from "
        "https://cdsarc.cds.unistra.fr/ftp/VI/150/DataFiles/OIIlines_ABC "
        "or https://cdsarc.cds.unistra.fr/viz-bin/cat/VI/150 and place it in "
        f"{folder}/OIIlines_ABC or {folder}/OIIlines_ABC.txt"
    )


def read_ssb17_oii_lines(rc_root: str | Path | None = None) -> dict[str, Any]:
    """Read the SSB17 O II line table as raw text rows."""

    path = find_ssb17_oii_lines(rc_root)
    lines = _noncomment_lines(path)
    return {"file": str(path), "lines": lines, "n_lines": len(lines)}


# Announce bundled recombination data when available and no explicit root was set.
try:
    _bundled_rc = bundled_rc_path()
    if _is_rc_data_root(_bundled_rc) and get_rc_root() == _bundled_rc:
        _announce_rc_root(_bundled_rc)
except Exception:
    pass


# -----------------------------------------------------------------------------
# pyEQUIB-like recombination-line emissivity and abundance helpers
# -----------------------------------------------------------------------------

HC_ERG_A = 1.9864458571489286e-8


def _as_array_data(data):
    """Return a numeric array from a recombination-data object."""

    if data is None:
        return np.zeros((0, 0), dtype=float)
    if isinstance(data, dict):
        for key in ("data", "aeff", "array", "coeff", "coefficients"):
            if key in data:
                return np.asarray(data[key], dtype=float)
    return np.asarray(data, dtype=float)


def _nearest_row_by_wavelength(arr: np.ndarray, wavelength: float | None) -> np.ndarray:
    """Select a row whose first column is closest to a wavelength."""

    arr = np.asarray(arr, dtype=float)
    if arr.ndim == 1:
        return arr
    if arr.ndim != 2 or arr.size == 0:
        return np.array([], dtype=float)
    if wavelength is None or arr.shape[1] == 0:
        return arr[0]
    w = arr[:, 0]
    ok = np.isfinite(w)
    if not np.any(ok):
        return arr[0]
    idx_ok = np.where(ok)[0]
    idx = idx_ok[np.argmin(np.abs(w[idx_ok] - float(wavelength)))]
    return arr[int(idx)]


def _interp_grid_coefficient(data, temperature: float, density: float, column: int | None = None) -> float:
    """Interpolate SH95-style compact-grid coefficient data."""

    if isinstance(data, dict):
        arr = np.asarray(data.get("aeff", data.get("data", [])), dtype=float)
        temps = np.asarray(data.get("temperature", []), dtype=float)
        dens = np.asarray(data.get("density", []), dtype=float)
        atomneb_compatible = bool(data.get("atomneb_compatible", False))
    else:
        arr = np.asarray(data, dtype=float)
        temps = arr[:, 0] if arr.ndim == 2 and arr.shape[1] >= 2 else np.array([])
        dens = arr[:, 1] if arr.ndim == 2 and arr.shape[1] >= 2 else np.array([])
        atomneb_compatible = arr.ndim == 2 and arr.shape[1] >= 302

    if arr.ndim != 2 or arr.size == 0:
        return np.nan

    if temps.size != arr.shape[0] or dens.size != arr.shape[0]:
        if arr.shape[1] >= 3:
            temps = arr[:, 0]
            dens = arr[:, 1]
            values = arr[:, 2:]
        else:
            return np.nan
    else:
        values = arr[:, 2:] if atomneb_compatible else arr

    if values.ndim != 2 or values.size == 0:
        return np.nan

    if column is None:
        column = 0
    # Accept pyEQUIB/AtomNeb one-based-like line numbers by clipping.
    col = int(column)
    if col >= values.shape[1] and col - 1 >= 0:
        col = col - 1
    if col < 0 or col >= values.shape[1]:
        return np.nan

    vals = values[:, col]
    T0 = max(float(temperature), 1.0e-300)
    ne0 = max(float(density), 1.0e-300)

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
    mask = np.isfinite(temps) & np.isfinite(density_coord) & np.isfinite(vals) & (temps > 0) & (vals > 0) & (density_coord == nearest_coord)
    if mask.sum() >= 2:
        order = np.argsort(temps[mask])
        return float(np.interp(np.log10(T0), np.log10(temps[mask][order]), vals[mask][order]))
    if mask.any():
        return float(vals[mask][0])
    return np.nan


def _collection_coefficient(row: np.ndarray, temperature: float) -> float:
    """Evaluate simple RC-collection coefficient row.

    RC-collection rows generally have ``Wavelength, a, b, c, d, f``.  The
    effective recombination coefficient parameterization used by the AtomNeb
    RC collection is approximated here as

        alpha_eff = 1e-14 * a * (T/1e4)^b / (1 + c*(T/1e4)^d) * exp(f*(1-T/1e4))

    When the row does not match that structure, the first positive coefficient
    after the wavelength is returned as a fallback.
    """

    row = np.asarray(row, dtype=float).ravel()
    if row.size >= 6 and np.isfinite(row[1]):
        t4 = max(float(temperature), 1.0e-300) / 1.0e4
        a, b, c, d, f = row[1:6]
        denom = 1.0 + c * (t4 ** d) if np.isfinite(c) and np.isfinite(d) else 1.0
        if abs(denom) < 1.0e-300:
            denom = 1.0
        val = 1.0e-14 * a * (t4 ** b) / denom * np.exp(f * (1.0 - t4))
        if np.isfinite(val) and val > 0:
            return float(val)
    vals = row[1:]
    vals = vals[np.isfinite(vals) & (vals > 0)]
    return float(vals[0]) if vals.size else np.nan


def _ppb91_coefficient(row: np.ndarray, temperature: float) -> float:
    """Evaluate a PPB91-style coefficient row with a,b,c,d columns."""

    row = np.asarray(row, dtype=float).ravel()
    if row.size >= 7:
        # Wavelength a b c d ...
        t4 = max(float(temperature), 1.0e-300) / 1.0e4
        a, b, c, d = row[1:5]
        val = 1.0e-14 * a * (t4 ** b) / (1.0 + c * (t4 ** d))
        if np.isfinite(val) and val > 0:
            return float(val)
    vals = row[1:]
    vals = vals[np.isfinite(vals) & (vals > 0)]
    return float(vals[0]) if vals.size else np.nan


def _line_energy_factor(wavelength: float | None) -> float:
    """Return h*c/lambda in erg, or one when wavelength is unavailable."""

    if wavelength is None or not np.isfinite(float(wavelength)) or float(wavelength) <= 0:
        return 1.0
    return HC_ERG_A / float(wavelength)


def _emiss_from_alpha(alpha_eff: float, wavelength: float | None) -> float:
    """Convert effective recombination coefficient to emissivity coefficient."""

    if not np.isfinite(alpha_eff) or alpha_eff <= 0:
        return np.nan
    return float(alpha_eff * _line_energy_factor(wavelength))


def _get_hbeta_emissivity(h_i_aeff_data, temperature: float, density: float) -> float:
    """Use diagnostics H-beta helper to avoid duplicating SH95 indexing."""

    from .diagnostics import hbeta_emissivity_from_sh95
    return hbeta_emissivity_from_sh95(h_i_aeff_data, temperature, density)


def _abund_from_emiss(line_flux, line_emiss, h_i_aeff_data, temperature, density, hbeta_flux=100.0):
    hb = _get_hbeta_emissivity(h_i_aeff_data, temperature, density)
    if not np.isfinite(hb) or hb <= 0 or not np.isfinite(line_emiss) or line_emiss <= 0:
        return np.nan
    return float((float(line_flux) / float(hbeta_flux)) * hb / line_emiss)


def calc_emiss_he_i_rl(temperature: float, density: float, linenum: int, he_i_aeff_data) -> float:
    """He I recombination-line emissivity coefficient, pyEQUIB-like API."""

    return _interp_grid_coefficient(he_i_aeff_data, temperature, density, column=int(linenum))


def calc_abund_he_i_rl(temperature: float, density: float, linenum: int, line_flux: float, he_i_aeff_data, h_i_aeff_data, hbeta_flux: float = 100.0) -> float:
    emiss = calc_emiss_he_i_rl(temperature, density, linenum, he_i_aeff_data)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_he_ii_rl(temperature: float, density: float, he_ii_aeff_data, column: int = 293, wavelength: float = 4685.64) -> float:
    """He II 4686 recombination-line emissivity coefficient."""

    alpha = _interp_grid_coefficient(he_ii_aeff_data, temperature, density, column=column)
    return _emiss_from_alpha(alpha, wavelength) if alpha > 1e-20 else alpha


def calc_abund_he_ii_rl(temperature: float, density: float, line_flux: float, he_ii_aeff_data, h_i_aeff_data, hbeta_flux: float = 100.0) -> float:
    emiss = calc_emiss_he_ii_rl(temperature, density, he_ii_aeff_data)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_c_ii_rl(temperature: float, density: float, wavelength: float, c_ii_rc_data) -> float:
    row = _nearest_row_by_wavelength(_as_array_data(c_ii_rc_data), wavelength)
    return _emiss_from_alpha(_collection_coefficient(row, temperature), wavelength)


def calc_abund_c_ii_rl(temperature: float, density: float, wavelength: float, line_flux: float, c_ii_rc_data, h_i_aeff_data, hbeta_flux: float = 100.0) -> float:
    return _abund_from_emiss(line_flux, calc_emiss_c_ii_rl(temperature, density, wavelength, c_ii_rc_data), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_c_iii_rl(temperature: float, density: float, wavelength: float, c_iii_rc_data) -> float:
    row = _nearest_row_by_wavelength(_as_array_data(c_iii_rc_data), wavelength)
    return _emiss_from_alpha(_ppb91_coefficient(row, temperature), wavelength)


def calc_abund_c_iii_rl(temperature: float, density: float, wavelength: float, line_flux: float, c_iii_rc_data, h_i_aeff_data, hbeta_flux: float = 100.0) -> float:
    return _abund_from_emiss(line_flux, calc_emiss_c_iii_rl(temperature, density, wavelength, c_iii_rc_data), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_n_ii_rl(temperature: float, density: float, wavelength: float, n_ii_rc_data, n_ii_rc_br=None) -> float:
    row = _nearest_row_by_wavelength(_as_array_data(n_ii_rc_data), wavelength)
    emiss = _emiss_from_alpha(_collection_coefficient(row, temperature), wavelength)
    if n_ii_rc_br is not None:
        br_row = _nearest_row_by_wavelength(_as_array_data(n_ii_rc_br), wavelength)
        br_vals = np.asarray(br_row, dtype=float).ravel()[1:]
        br_vals = br_vals[np.isfinite(br_vals) & (br_vals > 0)]
        if br_vals.size:
            emiss *= float(br_vals[0])
    return emiss


def calc_abund_n_ii_rl(temperature: float, density: float, wavelength: float, line_flux: float, n_ii_rc_data, h_i_aeff_data, n_ii_rc_br=None, hbeta_flux: float = 100.0) -> float:
    return _abund_from_emiss(line_flux, calc_emiss_n_ii_rl(temperature, density, wavelength, n_ii_rc_data, n_ii_rc_br=n_ii_rc_br), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_o_ii_rl(temperature: float, density: float, wavelength: float, o_ii_rc_data, o_ii_rc_br=None) -> float:
    row = _nearest_row_by_wavelength(_as_array_data(o_ii_rc_data), wavelength)
    emiss = _emiss_from_alpha(_collection_coefficient(row, temperature), wavelength)
    if o_ii_rc_br is not None:
        br_row = _nearest_row_by_wavelength(_as_array_data(o_ii_rc_br), wavelength)
        br_vals = np.asarray(br_row, dtype=float).ravel()[1:]
        br_vals = br_vals[np.isfinite(br_vals) & (br_vals > 0)]
        if br_vals.size:
            emiss *= float(br_vals[0])
    return emiss


def calc_abund_o_ii_rl(temperature: float, density: float, wavelength: float, line_flux: float, o_ii_rc_data, h_i_aeff_data, o_ii_rc_br=None, hbeta_flux: float = 100.0) -> float:
    return _abund_from_emiss(line_flux, calc_emiss_o_ii_rl(temperature, density, wavelength, o_ii_rc_data, o_ii_rc_br=o_ii_rc_br), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_n_iii_rl(temperature: float, density: float, wavelength: float, n_iii_rc_data) -> float:
    row = _nearest_row_by_wavelength(_as_array_data(n_iii_rc_data), wavelength)
    return _emiss_from_alpha(_ppb91_coefficient(row, temperature), wavelength)


def calc_abund_n_iii_rl(temperature: float, density: float, wavelength: float, line_flux: float, n_iii_rc_data, h_i_aeff_data, hbeta_flux: float = 100.0) -> float:
    return _abund_from_emiss(line_flux, calc_emiss_n_iii_rl(temperature, density, wavelength, n_iii_rc_data), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_ne_ii_rl(temperature: float, density: float, wavelength: float, ne_ii_rc_data) -> float:
    row = _nearest_row_by_wavelength(_as_array_data(ne_ii_rc_data), wavelength)
    return _emiss_from_alpha(_collection_coefficient(row, temperature), wavelength)


def calc_abund_ne_ii_rl(temperature: float, density: float, wavelength: float, line_flux: float, ne_ii_rc_data, h_i_aeff_data, hbeta_flux: float = 100.0) -> float:
    return _abund_from_emiss(line_flux, calc_emiss_ne_ii_rl(temperature, density, wavelength, ne_ii_rc_data), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


# Short aliases matching pyEQUIB naming style are intentionally not imported
# into the top level by default; access these through chianti_tools.rc.
