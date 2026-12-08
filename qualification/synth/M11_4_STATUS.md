# M11.4 — v0.5.3 Conservative multiresolution projection

**Status: ACCEPTED (2026-12-11).** M11.3 accepted on all four real
snapshots; its workstation evidence is retained under evidence_m11_3.

## Implementation
An independent axis-aligned projector, synth.project_amr, consumes
qualified native Cartesian leaf cells. Each pixel receives
epsilon_i V_i (dx_overlap/dx_i)(dy_overlap/dy_i)(dz_overlap/dz_i).
The third overlap is unity unless the user specifies an LOS depth window.
Pixel area is computed from its two edges; the luminosity map is in
erg/s per pixel, and intensity is L/(4 pi A), in erg/s/cm^2/sr.
Geometrical volume and path-length maps use the same weights. Cropped
loss is summed directly (no subtraction of nearly equal total powers).

The implementation enumerates only actual footprint/pixel intersections,
with a single-pixel fast path and bounded positive-contribution batches.
Memory scales with output pixels, input chunk size and pair budget (plus
the caller's data); work scales with the number of intersections. A very
large cell covering many fine pixels can still be computationally costly.
No C++ changes or dense 3D covering grid. Native readers are eager;
the BHW member reader can stream the file. Run the M11.3 audit before
projecting a full snapshot; overlapping input leaves are not deduplicated.

Preselected LineEmission objects are rejected: arbitrary fractional region
weights cannot specify exact spatial footprints. Use the pixel and depth
bounds for exact rectangular clipping. Off-axis projection, AMR PPV,
efficient shared emissivity tables and large-scale CIE qualification are
outside this milestone. The existing M10 projection/PPV/FITS APIs are
unchanged. The qualification test field is density times unit specific
power, not CIE; it does not require CHIANTI atomic data.

## Qualification
- Independent pixel-by-pixel 3D overlap oracle on a mixed-width mesh;
  all axes, uneven pixels, cropped depth, tiny pair batches and 60 decades
  of emissivity contrast. Exact parity with existing uniform projection
  for aligned grids and supplied LineEmission.
- Three real Athena superwind snapshots: full x/y/z and nonuniform
  cropped y/depth maps. Across 12 cases, all gates passed: reference mass,
  luminosity budget, independent clipped volume and mass, analytical
  volume, pixel path length, surface brightness and nonnegative output.
- Full-size synthetic BHW-like hierarchy: 20,447,232 leaves, 11 levels,
  128^2 pixels. No dense finest-level cube. Actual BHW is not present
  locally; workstation projection qualification is required.
- Full regression results and exact numerical diagnostics are retained in
  evidence_m11_4.

## Workstation qualification (no installation)
From the extracted v0.5.3 directory, use the same snapshots and units
as the accepted M11.3 reference report. Change SNAP if needed.

```bash
export PYTHONPATH="$PWD/src"
SNAP=../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf
set -o pipefail
python qualification/synth/qualify_amr_projection.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --blackholeweather "$SNAP" \
  --reference-json qualification/synth/evidence_m11_3/workstation/leaf_qualification.json \
  --out amr_projection.json 2>&1 | tee amr_projection.log
python -m pytest -q -o addopts='' -o faulthandler_timeout=60 2>&1 | tee pytest-v0.5.3.log
tar czf artifacts-v0.5.3.tar.gz amr_projection.json amr_projection.log pytest-v0.5.3.log
```

Optional density-column figure (full-depth 20 kpc field):

```bash
MPLBACKEND=Agg python examples/synth_amr_projection.py "$SNAP" \
  --axis y --fov-kpc 20 --bins 512 --out bhw_column_xz
```

The figure uses unit specific power to obtain a mass column in g/cm^2.
To restrict the sightline use --depth-kpc 20. This is a projected column,
not a central slice. The synthetic benchmark can be repeated with
`python qualification/synth/benchmark_amr_projection.py`.

Local quantitative results: maximum native mass error 7.66e-15;
maximum native pixel path-length relative error 4.38e-14.
Synthetic 20.4M leaf projection: 4.24 s on the local environment,
mass error 3.80e-15, maximum pixel path-length error 3.92e-11.
Numerical full-field lost power relative to input is at roundoff scale
because physical boundaries are represented in floating point.
532 passed, 8 skipped, 1 warning in 15.71s

Workstation acceptance: 16/16 cases passed (four datasets, full x/y/z
and clipped y); BHW maximum mass relative error 2.18e-15, maximum
path length error 3.25e-11; regression 532 passed, 8 skipped in 14.83 s.
The 512 x 512 real BHW mass-column NPZ and figure are retained.
