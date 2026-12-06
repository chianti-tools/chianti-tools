"""Schema-v2 BlackHoleWeather active-cell export (not native Parthenon restart).

Hydrodynamic values are already in physical units. Native cell geometry,
rather than the reference voxel grid, defines the HydroCells representation.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import json
import operator
import numpy as np

from ._common import HydroCells, MeshInfo, MYR

# Exact schema-v2 field types, independent of byte order and padding.
MEMBER_DTYPE = np.dtype([
    ("voxel_id", "i8"), ("voxel_center_cm", "f8", (3,)),
    ("grid_id", "i8"), ("local_cell_id", "i8"), ("level", "i4"),
    ("source_center_cm", "f8", (3,)), ("source_width_cm", "f8", (3,)),
    ("source_volume_cm3", "f8"), ("density_g_cm3", "f8"),
    ("temperature_K", "f8"), ("pressure_erg_cm3", "f8"),
    ("velocity_km_s", "f8", (3,)), ("radial_velocity_km_s", "f8"),
    ("nH_cm3", "f8"), ("metallicity_solar", "f8"),
    ("sigma_subgrid_1d_km_s", "f8"),
])


@dataclass(init=False)
class BlackHoleWeatherCells(HydroCells):
    """HydroCells with the original structured rows and export metadata.

    ``members`` retains native IDs, level, nH, metallicity, radial velocity
    and optional dispersion (NaN means unavailable). It is not a dense cube.
    ``metadata`` contains snapshot-level attributes even for a chunk.
    The inherited plasma_state uses the caller's explicit Composition,
    not the export's hydrogen density or metallicity automatically.
    """
    members: np.ndarray = field(default=None, repr=False)
    metadata: dict = field(default_factory=dict, repr=False)

    def __init__(self, position_cm, width_cm, velocity_cm_s, mass_density,
                 pressure, temperature, cell_volume, time_myr, source, mu,
                 passive_scalars=None, members=None, metadata=None, *, mesh=None):
        # Preserve the v0.5.0 constructor argument order, including on Python 3.9.
        self.members=members
        self.metadata={} if metadata is None else metadata
        if mesh is None and members is not None:
            mesh=MeshInfo(members["level"],members["grid_id"],members["local_cell_id"],
                          "BlackHoleWeather source member IDs","exported active cells",
                          local_id_order="source export convention")
        super().__init__(position_cm,width_cm,velocity_cm_s,mass_density,pressure,
                         temperature,cell_volume,time_myr,source,mu,
                         {} if passive_scalars is None else passive_scalars,mesh=mesh)

    @property
    def hydrogen_density_exported(self):
        return self.members["nH_cm3"]

    @property
    def metallicity_solar(self):
        return self.members["metallicity_solar"]


def _h5py():
    try:
        import h5py
    except ImportError as exc:
        raise ImportError("BlackHoleWeather reader requires optional h5py") from exc
    return h5py


def _plain(value):
    if isinstance(value, np.ndarray):
        return _plain(value.tolist())
    if isinstance(value, (list, tuple)):
        return [_plain(x) for x in value]
    if isinstance(value, np.generic):
        return _plain(value.item())
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return value


def _header(f):
    """Validate required metadata and schema; return JSON-friendly attributes."""
    if "members" not in f or not isinstance(f["members"], _h5py().Dataset):
        raise ValueError("Not a BlackHoleWeather members export; native Parthenon restart is not supported here")
    table = f["members"]
    m = {k: _plain(v) for k, v in f.attrs.items()}
    if m.get("schema_version") != 2:
        raise ValueError("Only BlackHoleWeather schema_version=2 is supported")
    if m.get("complete") is not True:
        raise ValueError("Incomplete BlackHoleWeather export")
    if m.get("assignment") != "source cell center; one row per active cell":
        raise ValueError("Unsupported cell assignment")
    if m.get("volume_semantics") != "full source-cell volume, not voxel overlap":
        raise ValueError("Unsupported volume semantics")
    if m.get("voxel_order") != "C: id = (ix * Ny + iy) * Nz + iz":
        raise ValueError("Unsupported voxel ordering")
    if table.ndim != 1 or not len(table) or m.get("source_cell_count") != len(table):
        raise ValueError("Invalid member table shape or source cell count")
    for name in MEMBER_DTYPE.names:
        if name not in (table.dtype.names or ()):
            raise ValueError(f"Missing members field: {name}")
        actual = table.dtype[name]
        expected = MEMBER_DTYPE[name]
        if (actual.shape != expected.shape or actual.base.kind != expected.base.kind
                or actual.base.itemsize != expected.base.itemsize):
            raise ValueError(f"Invalid dtype for members field: {name}")
    try:
        shape = np.asarray(m["shape_xyz"])
        left = np.asarray(m["left_edge_cm"], dtype=float)
        origin = np.asarray(m["radial_origin_cm"], dtype=float)
        bulk = np.asarray(m["bulk_velocity_km_s"], dtype=float)
        pixel = float(m["pixel_size_cm"])
        assumptions = json.loads(m["assumptions"])
        mu = float(assumptions["mu"])
        X = float(assumptions["hydrogen_mass_fraction"])
        time = float(m["time_s"])
        masses = [float(m[k]) for k in ("source_mass_g", "assigned_mass_g")]
    except (KeyError, TypeError, ValueError, OverflowError) as exc:
        raise ValueError("Invalid or missing BlackHoleWeather metadata") from exc
    if (shape.shape != (3,) or shape.dtype.kind not in "iu" or np.any(shape <= 0)
            or int(shape[0])*int(shape[1])*int(shape[2]) > np.iinfo(np.int64).max):
        raise ValueError("Invalid reference voxel dimensions")
    if any(a.shape != (3,) or not np.all(np.isfinite(a)) for a in (left, origin, bulk)):
        raise ValueError("Invalid domain or velocity coordinates")
    if not (np.isfinite(pixel) and pixel > 0 and np.isfinite(mu) and mu > 0
            and 0 < X <= 1 and np.isfinite(time) and time >= 0
            and all(np.isfinite(a) and a > 0 for a in masses)):
        raise ValueError("Invalid physical metadata")
    if not np.all(np.isfinite(left + shape*pixel)):
        raise ValueError("Invalid domain bounds")
    m["assumptions"] = assumptions
    return m



def _slice_mask(center_cm, width_cm, plane_cm, meta):
    """Half-open native-cell slice with domain-scaled roundoff tolerance.

    A plane within tolerance of a shared face belongs to the cell on its
    positive-coordinate side. Never select both adjacent layers merely
    because subtraction of large physical coordinates shifts a face by
    a few floating-point ulps.
    """
    left = np.asarray(meta["left_edge_cm"], dtype=float)
    right = left + np.asarray(meta["shape_xyz"])*meta["pixel_size_cm"]
    scale = max(np.max(np.abs(left)), np.max(np.abs(right)),
                float(meta["pixel_size_cm"]), abs(plane_cm))
    # Same roundoff convention as local geometry validation; cap the
    # tolerance relative to each cell so a tiny cell cannot disappear.
    width = np.asarray(width_cm, dtype=float)
    tol = np.minimum(64*np.finfo(float).eps*scale, width*1e-6)
    delta = plane_cm - np.asarray(center_cm, dtype=float)
    half = .5*width
    return (delta >= -half-tol) & (delta < half-tol)


def _validate(rows, meta):
    for name in MEMBER_DTYPE.names:
        a = rows[name]
        if a.dtype.kind == "f":
            if name == "sigma_subgrid_1d_km_s":
                if np.any(np.isinf(a)) or np.any(a < 0):
                    raise ValueError("Invalid subgrid dispersion")
            elif not np.all(np.isfinite(a)):
                raise ValueError(f"Nonfinite members field: {name}")
    for name in ("source_width_cm", "source_volume_cm3", "density_g_cm3", "temperature_K"):
        if np.any(rows[name] <= 0):
            raise ValueError(f"Nonpositive members field: {name}")
    for name in ("pressure_erg_cm3", "nH_cm3", "metallicity_solar", "grid_id",
                 "local_cell_id", "level"):
        if np.any(rows[name] < 0):
            raise ValueError(f"Negative members field: {name}")
    volume = np.prod(rows["source_width_cm"], axis=1)
    if not np.allclose(volume, rows["source_volume_cm3"], rtol=1e-10, atol=0):
        raise ValueError("Native cell width/volume mismatch")
    shape = np.array(meta["shape_xyz"], dtype=np.int64)
    left = np.array(meta["left_edge_cm"])
    pixel = float(meta["pixel_size_cm"])
    right = left + shape*pixel
    # Allow coordinate roundoff at cell and voxel boundaries.
    tol = 64*np.finfo(float).eps*max(np.max(np.abs(left)), np.max(np.abs(right)), pixel)
    pos = rows["source_center_cm"]
    half = rows["source_width_cm"]*.5
    if np.any(pos-half < left-tol) or np.any(pos+half > right+tol):
        raise ValueError("Native cell outside simulation domain")
    ids = rows["voxel_id"]
    if np.any(ids < 0) or np.any(ids >= int(shape[0])*int(shape[1])*int(shape[2])):
        raise ValueError("Voxel ID outside reference grid")
    ix = ids//(shape[1]*shape[2])
    iy = (ids//shape[2]) % shape[1]
    iz = ids % shape[2]
    vlo = left + np.column_stack((ix,iy,iz))*pixel
    if np.any(np.abs(rows["voxel_center_cm"]-(vlo+pixel*.5)) > tol):
        raise ValueError("Voxel ID/center mismatch")
    if np.any(pos < vlo-tol) or np.any(pos > vlo+pixel+tol):
        raise ValueError("Source center outside assigned voxel")


def _as_cells(rows, meta, filename):
    # Views preserve all original values without copying the table; only
    # velocities require conversion (km/s -> cm/s).
    return BlackHoleWeatherCells(
        tuple(rows["source_center_cm"][:, i] for i in range(3)),
        tuple(rows["source_width_cm"][:, i] for i in range(3)),
        tuple(rows["velocity_km_s"][:, i]*1e5 for i in range(3)),
        rows["density_g_cm3"], rows["pressure_erg_cm3"], rows["temperature_K"],
        rows["source_volume_cm3"], float(meta["time_s"])/MYR, str(filename),
        float(meta["assumptions"]["mu"]), members=rows,
        metadata=meta,
        mesh=MeshInfo(rows["level"], rows["grid_id"], rows["local_cell_id"],
                      "BlackHoleWeather source member IDs", "exported active cells",
                      meta["left_edge_cm"],
                      np.asarray(meta["left_edge_cm"]) + np.asarray(meta["shape_xyz"])*meta["pixel_size_cm"],
                      local_id_order="source export convention"),
    )


def _step(table, chunk_size):
    if chunk_size is None:
        return table.chunks[0] if table.chunks else 65536
    if isinstance(chunk_size, (bool, np.bool_)):
        raise ValueError("chunk_size must be a positive integer")
    size = operator.index(chunk_size)
    if size <= 0:
        raise ValueError("chunk_size must be a positive integer")
    return size


def blackholeweather_metadata(filename):
    """Read and validate snapshot metadata without loading the member rows."""
    with _h5py().File(filename, "r") as f:
        return _header(f)


def iter_blackholeweather(filename, *, chunk_size=None):
    """Yield validated, independently aligned HydroCells chunks in file order.

    Default chunk size follows the HDF5 dataset. Exhaust the iterator to
    validate all rows. Global geometry/leaf overlap is not validated here.
    """
    with _h5py().File(filename, "r") as f:
        meta = _header(f)
        table = f["members"]
        size = _step(table, chunk_size)
        for start in range(0, len(table), size):
            rows = table[start:start+size]
            _validate(rows, meta)
            yield _as_cells(rows, meta, filename)


def read_blackholeweather(filename, *, chunk_size=None):
    """Read the entire export as HydroCells with original member metadata.

    Chunked I/O limits temporary allocations, but the returned object is
    in memory (roughly 4.3 GB for the 20.45-million-cell reference).
    Use iter_blackholeweather for bounded-memory access. No dense cube,
    unit overrides, temperature derivation, or voxel averaging is applied.
    """
    with _h5py().File(filename, "r") as f:
        meta = _header(f)
        table = f["members"]
        size = _step(table, chunk_size)
        rows = np.empty(table.shape, dtype=table.dtype)
        for start in range(0, len(table), size):
            end = min(start+size,len(table))
            table.read_direct(rows, source_sel=np.s_[start:end], dest_sel=np.s_[start:end])
            _validate(rows[start:end], meta)
    return _as_cells(rows, meta, filename)
