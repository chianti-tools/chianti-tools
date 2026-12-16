"""M12.8f: read-only native BHW inventory and reproducible chunk catalog.

No PIE, radiation source, temperature replacement, dense grid or atomic solver.
The catalog references the original snapshot; it does not duplicate its cells.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import hashlib
import json
import math
import operator
import numpy as np

from ..synth.leaf import validate_leaf_geometry
from ..synth.model import Composition
from ..synth.readers.blackholeweather import (MEMBER_DTYPE, iter_blackholeweather,
                                             blackholeweather_metadata)
from ..synth.readers._common import MH, PC

SCHEMA = "chianti-tools-bhw-preparation-v1"
T_MIN, T_MAX = 1e4, 1e8
# Historical M11 centre-selected exclusion, not an AGN source boundary.
SINK_RADIUS_PC = 3.052
SINK_CENTER_PC = (0., 0., 0.)
BELOW_WARM, ABOVE_WARM, HISTORICAL_SINK = 1, 2, 4
REFERENCE_MASS_G = 4.054700551486728e44
REFERENCE_CELLS = 20447232
REFERENCE_LEVELS = {**{i: 1835008 for i in range(10)}, 10: 2097152}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(8 * 1024**2), b""):
            h.update(b)
    return h.hexdigest()


def json_sha(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"),
                                    allow_nan=False).encode()).hexdigest()


def row_digest(rows):
    """All required schema-v2 fields in fixed order, little-endian, no padding."""
    h = hashlib.sha256()
    for name in MEMBER_DTYPE.names:
        dt = MEMBER_DTYPE[name].base.newbyteorder("<")
        h.update(name.encode("ascii") + b"\0")
        h.update(np.ascontiguousarray(rows[name], dtype=dt).tobytes())
    return h.hexdigest()


def composition_info(composition):
    require(isinstance(composition, Composition), "explicit composition required")
    return dict(abundances={str(z): a for z, a in composition.abundances.items()},
                hydrogen_mass_fraction=composition.hydrogen_mass_fraction,
                mass_per_hydrogen_g=composition.mass_per_hydrogen,
                metallicity_policy="fixed adopted mixture; preserve exported metallicity separately")


@dataclass
class PreparedChunk:
    """Original cells plus aligned adopted n_H and provisional scope flags."""
    start: int
    cells: object
    hydrogen_density_adopted: np.ndarray
    flags: np.ndarray

    @property
    def eligible_geometry_temperature(self):
        # Provisional selection only; no rate/SED/opacity qualification.
        return self.flags == 0


def prepare_chunk(cells, composition, start=0, *, allow_composition_mismatch=False):
    export_x = float(cells.metadata["assumptions"]["hydrogen_mass_fraction"])
    x = composition.hydrogen_mass_fraction
    require(allow_composition_mismatch or math.isclose(x, export_x, rel_tol=1e-6),
            "explicit allow_composition_mismatch required")
    rho = np.asarray(cells.mass_density, dtype=float)
    nexp = np.asarray(cells.hydrogen_density_exported, dtype=float)
    require(np.allclose(nexp, rho*export_x/MH, rtol=1e-6, atol=0),
            "exported n_H inconsistent with declared hydrogen mass fraction")
    nh = rho / composition.mass_per_hydrogen
    require(np.isfinite(nh).all() and np.all(nh > 0), "invalid adopted hydrogen density")
    temp = np.asarray(cells.temperature)
    flags = np.zeros(len(rho), dtype=np.uint8)
    flags[temp < T_MIN] |= BELOW_WARM
    flags[temp > T_MAX] |= ABOVE_WARM
    dx,dy,dz = (p/PC-c for p, c in zip(cells.position_cm, SINK_CENTER_PC))
    flags[np.hypot(np.hypot(dx,dy),dz) < SINK_RADIUS_PC] |= HISTORICAL_SINK
    return PreparedChunk(start, cells, nh, flags)


def chunk_record(p):
    c = p.cells
    mass = c.mass_density*c.cell_volume
    bins = {}
    for flag in np.unique(p.flags):
        keep = p.flags == flag
        bins[str(int(flag))] = dict(cells=int(keep.sum()), mass_g=float(mass[keep].sum()),
                                   volume_cm3=float(c.cell_volume[keep].sum()))
    return dict(start=p.start, stop=p.start+len(mass), rows_sha256=row_digest(c.members),
                flags_sha256=hashlib.sha256(p.flags.tobytes()).hexdigest(), bins=bins)


def build_catalog(chunks, metadata, composition, *, snapshot_sha256, chunk_size,
                  allow_composition_mismatch=False, reference=False):
    """One full streamed field pass, using accepted sparse global leaf audit.

    The latter retains O(N) compact keys/IDs, not a dense finest grid.
    """
    chunk_size = operator.index(chunk_size)
    require(chunk_size > 0, "chunk size must be positive")
    records, limits = [], {}
    count = 0
    n = int(metadata["source_cell_count"])

    def update(name, a):
        low, high = float(np.min(a)), float(np.max(a))
        old = limits.get(name, [low, high])
        limits[name] = [min(low, old[0]), max(high, old[1])]

    def source():
        nonlocal count
        for c in chunks:
            require(c.metadata == metadata, "chunk metadata changed")
            require(len(c.cell_volume) == min(chunk_size, n-count) and count < n,
                    "invalid chunk boundaries")
            p = prepare_chunk(c, composition, count,
                              allow_composition_mismatch=allow_composition_mismatch)
            records.append(chunk_record(p))
            for name, a in (("temperature_K", c.temperature), ("density_g_cm3", c.mass_density),
                            ("exported_n_H_cm3", c.hydrogen_density_exported),
                            ("adopted_n_H_cm3", p.hydrogen_density_adopted),
                            ("metallicity_solar_exported", c.metallicity_solar),
                            ("pressure_erg_cm3", c.pressure),
                            ("speed_km_s", np.linalg.norm(c.members["velocity_km_s"], axis=1)),
                            ("width_pc", c.members["source_width_cm"]/PC)):
                update(name, a)
            count += len(c.cell_volume)
            yield c

    geometry = validate_leaf_geometry(source(), expected_mass_g=metadata["source_mass_g"],
                                      expected_cell_count=n)
    require(geometry["status"] == "PASS", "global leaf geometry failed: " + str(geometry["gates"]))
    require(count == n and math.isclose(geometry["mass_g"], metadata["assigned_mass_g"],
                                      rel_tol=1e-10), "count or assigned mass mismatch")
    bins = {}
    for flag in sorted({k for rec in records for k in rec["bins"]}):
        rows = [rec["bins"][flag] for rec in records if flag in rec["bins"]]
        bins[flag] = dict(cells=sum(v["cells"] for v in rows),
                          mass_g=math.fsum(v["mass_g"] for v in rows),
                          volume_cm3=math.fsum(v["volume_cm3"] for v in rows))
    require(sum(b["cells"] for b in bins.values()) == n and
            math.isclose(math.fsum(b["mass_g"] for b in bins.values()),geometry["mass_g"],rel_tol=1e-10) and
            math.isclose(math.fsum(b["volume_cm3"] for b in bins.values()),geometry["volume_cm3"],rel_tol=1e-10),
            "mask inventory does not close")
    if reference:
        require(n == REFERENCE_CELLS and geometry["root_dimensions"] == [128]*3 and
                geometry["level_counts"] == REFERENCE_LEVELS, "reference hierarchy mismatch")
        require(math.isclose(geometry["mass_g"], REFERENCE_MASS_G, rel_tol=1e-10) and
                np.allclose(np.subtract(geometry["domain_right_cm"], geometry["domain_left_cm"]),
                            100000*PC, rtol=1e-8, atol=0) and
                math.isclose(metadata["time_s"], 2802946035851587., rel_tol=1e-10),
                "reference mass/domain/time mismatch")
        for name, expected, tol in (("temperature_K",[1.,2.558217e10],1e-6),
                                    ("density_g_cm3",[1.000029e-30,2.927154e-20],1e-6),
                                    ("width_pc",[.762939453125,781.25],1e-8)):
            require(np.allclose(limits[name], expected, rtol=tol, atol=0), "reference "+name+" mismatch")
        require(math.isclose(limits["speed_km_s"][1],73143.438015,rel_tol=1e-6),
                "reference maximum speed mismatch")
    return dict(schema=SCHEMA, snapshot_sha256=snapshot_sha256, metadata=metadata,
                metadata_sha256=json_sha(metadata), composition=composition_info(composition),
                allow_composition_mismatch=bool(allow_composition_mismatch),
                chunk_size=chunk_size, geometry=geometry, ranges=limits, flag_bins=bins,
                flags={"1":"T below provisional warm range","2":"T above provisional warm range",
                       "4":"historical centre-selected sink exclusion","0":"provisional geometry/T candidate only"},
                temperature_range_K=[T_MIN,T_MAX], historical_sink_center_pc=list(SINK_CENTER_PC),
                historical_sink_radius_pc=SINK_RADIUS_PC, records=records,
                radiation_source=None, physical_equivalence=False, reference_hierarchy=bool(reference))


def iter_prepared_cells(snapshot, catalog):
    """Verify immutable source and exact chunk identities before yielding.

    Exhaust the iterator to check total count. Unsupported rows are retained;
    callers must honor flags and add actual rate/illumination coverage checks.
    """
    require(catalog["schema"] == SCHEMA and digest(snapshot) == catalog["snapshot_sha256"],
            "prepared snapshot identity mismatch")
    meta = blackholeweather_metadata(snapshot)
    require(json_sha(meta) == catalog["metadata_sha256"], "prepared metadata identity mismatch")
    comp = Composition({int(z): a for z,a in catalog["composition"]["abundances"].items()})
    require(composition_info(comp)==catalog["composition"], "prepared composition mismatch")
    from itertools import zip_longest
    start=0
    for c, rec in zip_longest(iter_blackholeweather(snapshot, chunk_size=catalog["chunk_size"]),
                             catalog["records"]):
        require(c is not None and rec is not None, "prepared chunk count mismatch")
        p=prepare_chunk(c,comp,start,allow_composition_mismatch=catalog["allow_composition_mismatch"])
        require(chunk_record(p)==rec, "prepared chunk identity mismatch")
        start=rec["stop"]
        yield p
    require(start==meta["source_cell_count"], "prepared total count mismatch")
