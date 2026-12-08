"""Bounded-memory reader qualification on the actual BHW export.

Tests reader alignment, native volume, reference voxel mapping, and mass/
domain volume totals. These are not proofs of global leaf non-overlap.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
import h5py

from chianti_tools import synth
from chianti_tools.synth.readers._common import PC, MYR, MSUN, MH
from chianti_tools.synth.readers.blackholeweather import _slice_mask

TOL = 1e-10


def qualify(path, chunk_size=None, reference_snapshot=False):
    start = perf_counter()
    meta = synth.blackholeweather_metadata(path)
    counts = {}
    count = 0
    mass = volume = 0.
    limits = {k: [float("inf"), -float("inf")] for k in
              ("temperature_K", "density_g_cm3", "cell_width_pc",
               "speed_kms", "exported_hydrogen_mass_fraction")}
    missing_sigma = 0
    max_alignment_error = 0.
    slices = {"x=0": [0,0.], "y=0": [0,0.], "z=0": [0,0.], "y=5kpc": [0,0.]}
    planes = ((0,0.),(1,0.),(2,0.),(1,5000*PC))
    # A separate read of the original records independently checks alignment,
    # field order and unit conversion without trusting the reader's members.
    with h5py.File(path, "r") as f:
        table = f["members"]
        for cells in synth.iter_blackholeweather(path, chunk_size=chunk_size):
            n = len(cells.mass_density)
            raw = table[count:count+n]
            count += n
            pairs = [(cells.mass_density, raw["density_g_cm3"]),
                     (cells.pressure, raw["pressure_erg_cm3"]),
                     (cells.temperature, raw["temperature_K"]),
                     (cells.cell_volume, raw["source_volume_cm3"])]
            for axis in range(3):
                pairs.extend([
                    (cells.position_cm[axis], raw["source_center_cm"][:, axis]),
                    (cells.width_cm[axis], raw["source_width_cm"][:, axis]),
                    (cells.velocity_cm_s[axis], raw["velocity_km_s"][:, axis]*1e5),
                ])
            for actual, expected in pairs:
                scale = max(float(np.max(np.abs(expected))), np.finfo(float).tiny)
                max_alignment_error = max(max_alignment_error,
                                          float(np.max(np.abs(actual-expected))/scale))
            for key in raw.dtype.names:
                if not np.array_equal(cells.members[key], raw[key], equal_nan=True):
                    raise ValueError(f"Metadata or raw member mismatch: {key}")
            mass += float(np.sum(cells.mass_density*cells.cell_volume))
            volume += float(np.sum(cells.cell_volume))
            levels, numbers = np.unique(cells.refinement_level, return_counts=True)
            for level, num in zip(levels, numbers):
                counts[int(level)] = counts.get(int(level), 0) + int(num)
            values = (cells.temperature, cells.mass_density,
                      raw["source_width_cm"]/PC,
                      np.linalg.norm(raw["velocity_km_s"], axis=1),
                      raw["nH_cm3"]*MH/raw["density_g_cm3"])
            for key, value in zip(limits, values):
                limits[key][0] = min(limits[key][0], float(np.min(value)))
                limits[key][1] = max(limits[key][1], float(np.max(value)))
            if reference_snapshot:
                for (key, stat), (axis, plane) in zip(slices.items(), planes):
                    pos = raw["source_center_cm"][:,axis]
                    wid = raw["source_width_cm"]
                    mask = _slice_mask(pos,wid[:,axis],plane,meta)
                    stat[0] += int(np.count_nonzero(mask))
                    other = [i for i in range(3) if i != axis]
                    stat[1] += float(np.sum(wid[mask,other[0]]*wid[mask,other[1]]))
            missing_sigma += int(np.count_nonzero(np.isnan(raw["sigma_subgrid_1d_km_s"])))
            if cells.time_myr != meta["time_s"]/MYR or cells.mu != meta["assumptions"]["mu"]:
                raise ValueError("Time or hydro mu mismatch")
    expected_volume = float(np.prod(np.asarray(meta["shape_xyz"])*meta["pixel_size_cm"]))
    source_mass = meta["source_mass_g"]
    assigned_mass = meta["assigned_mass_g"]
    checks = {
        "cell_count": count == meta["source_cell_count"],
        "source_mass": abs(mass/source_mass-1) <= TOL,
        "assigned_mass": abs(mass/assigned_mass-1) <= TOL,
        "domain_volume": abs(volume/expected_volume-1) <= TOL,
        "field_alignment": max_alignment_error <= TOL,
        "validated_schema_rows_and_geometry": True,
    }
    if reference_snapshot:
        # Ten centered refinement shells, each 128^2 minus 64^2,
        # plus the innermost 128^2 plane. The previous 278528 count
        # was a double-sided shared-face selection, not a reference.
        central_count = 10*(128**2-64**2)+128**2
        expected_counts = [central_count]*3+[53248]
        domain_widths = np.asarray(meta["shape_xyz"])*meta["pixel_size_cm"]
        slice_areas = [float(np.prod(np.delete(domain_widths, axis))) for axis,_ in planes]
        slice_area_ratios = {k:stat[1]/area for (k,stat),area in zip(slices.items(),slice_areas)}
        checks["reference_slice_counts"] = all(s[0]==n for s,n in zip(slices.values(), expected_counts))
        checks["reference_slice_area"] = all(abs(ratio-1)<=1e-8 for ratio in slice_area_ratios.values())
        checks["reference_temperature_extrema"] = bool(np.allclose(limits["temperature_K"], [1.,2.558217e10],rtol=1e-6,atol=0))
        checks["reference_density_extrema"] = bool(np.allclose(limits["density_g_cm3"], [1.000029e-30,2.927154e-20],rtol=1e-6,atol=0))
        checks["reference_max_speed"] = bool(np.isclose(limits["speed_kms"][1],73143.438015,rtol=1e-6,atol=0))
        checks.update({
            "reference_cells": count == 20447232,
            "reference_level_counts": counts == {**{i:1835008 for i in range(10)},10:2097152},
            "reference_time": abs(meta["time_s"]/2802946035851587.0-1) <= TOL,
            "reference_mass": abs(mass/4.054700551486728e44-1) <= TOL,
            "reference_domain": np.allclose(np.array(meta["shape_xyz"])*meta["pixel_size_cm"],
                                             100000*PC, rtol=1e-8, atol=0),
            "reference_min_width": abs(limits["cell_width_pc"][0]/0.762939453125-1) <= 1e-8,
            "reference_max_width": abs(limits["cell_width_pc"][1]/781.25-1) <= 1e-8,
        })
    return {
        "status": "PASS" if all(checks.values()) else "FAIL",
        "source": str(path), "metadata": meta, "cells": count,
        "level_counts": counts, "time_myr": meta["time_s"]/MYR,
        "mass_g": mass, "mass_msun": mass/MSUN,
        "volume_kpc3": volume/(1000*PC)**3,
        "mass_conservation_ratio": mass/source_mass,
        "assigned_mass_conservation_ratio": mass/assigned_mass,
        "volume_conservation_ratio": volume/expected_volume,
        "field_alignment_max_error_over_peak": max_alignment_error,
        "ranges": limits, "slice_counts_and_area_cm2": slices if reference_snapshot else None,
        "slice_area_ratios": slice_area_ratios if reference_snapshot else None, "missing_sigma_subgrid_cells": missing_sigma,
        "checks": checks, "tolerance": TOL, "seconds": perf_counter()-start,
        "not_qualified": ["global leaf overlap or unique source IDs",
                          "CIE atomic emissivity", "multiresolution projection"],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot")
    p.add_argument("--chunk-size", type=int)
    p.add_argument("--reference-snapshot", action="store_true",
                   help="also check supplied snapshot 02080 against reported reference counts/units")
    p.add_argument("--out", default="blackholeweather_qualification.json")
    a = p.parse_args()
    try:
        result = qualify(a.snapshot, a.chunk_size, a.reference_snapshot)
    except Exception as exc:
        result = {"status":"FAIL", "error":f"{type(exc).__name__}: {exc}"}
    report = json.dumps(result, indent=2, allow_nan=False)
    Path(a.out).write_text(report+"\n")
    print(report)
    return 0 if result["status"] == "PASS" else 1

if __name__ == "__main__":
    raise SystemExit(main())
