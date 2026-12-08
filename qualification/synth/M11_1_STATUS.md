# M11.1 — v0.5.0 BlackHoleWeather HDF5 reader (accepted)

**Status: ACCEPTED 2026-12-11.** Corrected real snapshot passed all 18
qualification gates and 481 regression tests. Base: accepted v0.4.10 (M10.11).
No changes to the CIE atomic physics, composition, region, projection,
instrument or FITS algorithms.

## Scope and provenance

The shared BlackHoleWeather export is a schema-v2 HDF5 structured dataset
`members`, with 16 fields, not a native Parthenon restart even though it
has the same .rhdf suffix. The user-provided HDF5 header and field list
define the schema; no external code or simulation data have been
incorporated into the distribution.

Original source geometry and fields are kept in the inherited HydroCells
arrays and raw members table. Velocity alone is multiplied by 1e5.
Hydrodynamic temperature is not recomputed from pressure. The declared
hydro mu, physical time, full source-cell volume and reference voxel
metadata are retained. The reference voxel ID is not used as the cell
identity; duplicate voxel IDs are legitimate. Missing subgrid dispersion
is represented by NaN, never replaced by zero. Exported nH and
metallicity are accessible but the existing Composition/PlasmaState
still use their explicit abundance prescription.

The iterator reads and validates one HDF5 chunk at a time; the eager
reader returns an in-memory HydroCells subclass. No uniform 3-D cube or
pre-emissivity averaging is generated.

## Qualification gates

- HDF5 complete flag, version, metadata, compound dtype, row count and
  declared assignment, volume semantics and voxel ordering.
- Finite physical fields, positive density/temperature/width/volume,
  nonnegative pressure; NaN allowed only in optional dispersion.
- Local geometry: product of native widths equals source volume to
  1e-10 relative, native cells inside domain, voxel ID/center and native
  center assignment consistent (floating-point boundary tolerance).
- Independent raw-record comparison of all fields, alignment, time,
  hydro mu, and conversion into physical reader units.
- Total mass compared with both source and assigned mass; total volume
  compared with full domain volume; relative gate 1e-10.
- Reference mode additionally checks the independently reported reference
  count, all levels, time, mass, domain, min/max cell widths, temperature
  and density ranges and maximum speed; four slice counts and their summed
  areas. Rounded reported extrema use 1e-6 relative tolerance.
- Missing dispersion count and implied hydrogen mass fraction reported.
  No forced composition or metallicity conversion.

These are not a proof that distinct active cells never overlap or have
unique source IDs: a duplicate and a gap could conserve total volume.
Formal leaf coverage, native SMR/AMR output readers, and multiresolution
conservative projection are later milestones. The M10 projection and
CIE temperature treatment must not be treated as qualified for BHW yet.

## Real snapshot reference (user-provided preliminary results)

These are prior independent diagnostics, not execution of the new reader.

| Quantity | Reference |
|---|---:|
| Schema | 2 |
| File | snapshot_high_turb_02080.rhdf |
| Active cells | 20,447,232 |
| Levels 0–9 | 1,835,008 cells each |
| Level 10 | 2,097,152 |
| Time | 88.82 Myr |
| Domain | 100 kpc per axis |
| Native cell width | 0.762939 — 781.25 pc |
| Source mass | 4.054700551486728e44 g |
| Domain volume | 1e6 kpc^3 |
| Previous mass ratio | 0.9999999999999987 |
| Previous volume ratio | 1.0 |
| Temperature | 1 — 2.558217e10 K |
| Density | 1.000029e-30 — 2.927154e-20 g/cm^3 |
| Max speed | 73143.438015 km/s |
| Center slices x/y/z | 139,264 expected unique cells each (see correction) |
| y=5 kpc slice | 53,248 intersecting cells |
| HDF5 chunks | 65,536 rows, gzip |
| Native row size | 188 bytes |

## Workstation qualification (no installation of chianti-tools)

From the extracted v0.5.0 directory, set SNAP to the actual path:

```bash
export PYTHONPATH="$PWD/src"
SNAP=/path/to/snapshot_high_turb_02080.rhdf
python -c "import chianti_tools as ct; print(ct.__version__)"
set -o pipefail
python qualification/synth/qualify_blackholeweather.py "$SNAP" \
  --reference-snapshot --out blackholeweather_qualification.json \
  2>&1 | tee blackholeweather_qualification.log
python -m pytest -v -o faulthandler_timeout=60 \
  2>&1 | tee pytest-v0.5.0.log
python examples/plot_bhw.py "$SNAP" --axis y --plane 0 \
  --fov 100 20 2 0.2 --out bhw_xz_v050.png
tar czf artifacts-v0.5.0.tar.gz blackholeweather_qualification.json \
  blackholeweather_qualification.log pytest-v0.5.0.log bhw_xz_v050.png
```

Use --chunk-size only to override the native HDF5 chunk length.
The qualifier intentionally reads each chunk independently twice to
check reader alignment. No CHIANTI database is needed for this reader
qualification. The actual snapshot is not bundled; do not upload
or redistribute the group's snapshot for this milestone.

## Local results


Python 3.12.16, NumPy 2.3.5, h5py 3.16.0, Astropy 8.0.3, pytest 9.2.0.
Full regression: **477 passed, 8 skipped, 0 failed** (485 collected,
13.69 s). 24 new cases cover compressed mixed-size cells, physical
unit/field preservation, chunk sizes, contiguous HDF5, schema errors,
native-restart rejection, plasma-state compatibility, independent
qualification, and the plotting/inspection CLI. One existing third-party
pytest deprecation warning. Synthetic fixture: 15 active cells, 7 level
0 and 8 level 1, 8 distinct reference voxels; repeated voxel IDs retained,
mass and volume conserved. The real snapshot is not available locally.
See local_pytest_v0.5.0.log and evidence_m11_1 for the synthetic evidence.


## First workstation run and slice-selection correction (2026-12-11)

Workstation Python 3.14.6, CHIANTI 11.0.2: 477 passed, 8 skipped in
12.35 s. Real reader report took 35.549 s. All checks except the aggregate
reference slice area gate passed. Mass ratio 0.999999999999999;
assigned mass ratio identical; volume ratio 1.0000000000000004;
field alignment exactly zero. Exported X is 0.62 to roundoff; every
subgrid dispersion is NaN (unavailable).

The x=0, y=0 and z=0 selections each returned 278528 rows and
1.9042812267307e47 cm^2, exactly twice the domain area. The y=5 kpc
slice returned 53248 rows and 9.521406133653512e46 cm^2, agreeing with
the physical domain. This is consistent with double inclusion of
adjacent cells at shared faces due to coordinate roundoff. The
underlying mass/volume and field alignment are unaffected.

Corrected candidate: use a scale-aware half-open face convention
(shared face assigned to positive-coordinate side) in both the
qualifier and plotting example. The tolerance is 64 float64 eps times
domain-coordinate scale, capped at 1e-6 of the cell width. The corrected
central count reference follows 10*(128^2-64^2)+128^2=139264 for the
nested centered refinement; off-axis reference remains 53248. Compare
slice areas to the actual domain metadata; the 1e-8 gate is unchanged.
Report each area ratio independently. Four added tests exercise
roundoff at levels 0,5,10 and mixed-resolution planar area.

The initial failed workstation evidence is kept under
evidence_m11_1/first_workstation. The real corrected result was subsequently returned and passed (see below). Global leaf
coverage/non-overlap is still a separate M11.3 gate.

Corrected local regression: 481 passed, 8 skipped, 0 failed
(489 collected, 12.73 s). Log: local_pytest_v0.5.0-slice-fix.log.


## Corrected workstation acceptance (2026-12-11)

**ACCEPTED.** Python 3.14.6, CHIANTI 11.0.2, Linux.
All 18 reader and reference gates pass. 481 passed, 8 skipped,
0 failed, 489 collected, 11.74 seconds. Real snapshot reader qualification
36.834810119 seconds. All 20,447,232 active cells processed.
Field alignment error exactly zero. Source and assigned mass ratios
0.999999999999999; volume ratio 1.0000000000000004.
All levels and reference extrema match.

| Slice | Cells | Area (cm^2) | Area ratio |
|---|---:|---:|---:|
| x=0 | 139264 | 9.521406133653507e46 | 1.0000000000000004 |
| y=0 | 139264 | 9.521406133653507e46 | 1.0000000000000004 |
| z=0 | 139264 | 9.521406133653507e46 | 1.0000000000000004 |
| y=5 kpc | 53248 | 9.521406133653512e46 | 1.0000000000000009 |

The independent audit recomputed gates from the returned JSON, checked
the JSON against the qualification log, verified the regression summary,
and visually inspected the regenerated XZ density/temperature plot.
The raw 1.1 GB snapshot was not transferred or re-read locally.
Original failing evidence remains separate. Corrected evidence is in
evidence_m11_1/corrected_workstation with SHA256 manifest.
No production source changes from the corrected candidate at acceptance.
Global leaf non-overlap/ID uniqueness, native restart SMR/AMR ingestion,
conservative multiresolution projection and CIE synthesis remain later
M11 qualifications. v0.5.0 is frozen within the accepted reader scope.
