# M11.2 — v0.5.1 unified SMR/AMR cell model and native Athena readers

**Status: ACCEPTED (available real inputs and synthetic refined fixtures) (2026-12-11).** Baseline: accepted v0.5.0 M11.1.
No changes to atomic data, CIE plasma/composition, emission line physics,
projection, spectra, region selection, or FITS/WCS algorithms.

## Implementation

- Shared `synth.MeshInfo` attached to `HydroCells.mesh` and public aligned
  properties `refinement_level`, `grid_id`, `local_cell_id`. Record
  domain bounds in cm, root dimensions when known, identity provenance,
  leaf-selection policy and local ID convention. Existing core physical
  arrays, units and positional arguments are retained.
- Native Athena++ ATHDF and AthenaPK PHDF use yt leaf-selection fields for
  levels and block indices; local indices use the native block geometry
  (x-fastest). Native primitive-bearing RHDF with compatible Parthenon
  headers can dispatch to AthenaPK; BHW members exports remain distinct.
  Conserved-only restart decoding and ghost-inclusive Parthenon output
  are not supported.
- AthenaK legacy VTK returns one *exported* grid, level zero; it cannot
  recover the source SMR/AMR hierarchy. New native binary version 1.1
  reader retains full active Cartesian blocks, level and block ordinal.
  Supports 4/8-byte native-endian locations and variables. Newtonian
  primitive density, velocities and pressure/internal energy only.
  Full single-file outputs only; slices, coarsening, rank fragments
  and ghosts are rejected by coordinate, index and aggregate-volume
  checks. No relativistic interpretation.
- BlackHoleWeather keeps original source IDs as views of the raw member
  table, not reference voxel IDs. No dense reconstruction or extra
  full-size mesh ID copies are needed. Existing chunk iteration works.
- Native readers are eager; streaming native blocks and optimization
  are later milestones. Snapshot-local block indices are not permanent
  IDs across timesteps. The root mesh of BHW is not inferred from the
  reference voxel grid.

## Local qualification

The three original superwind files were extracted from the user-supplied
archives and tested using yt 4.4.4 (ATHDF and PHDF), and the existing VTK
parser. Results in evidence_m11_2/real_superwind.json.

| Format | Cells | Blocks/grid | Volume ratio | Max raw field error / peak |
|---|---:|---:|---:|---:|
| Athena++ ATHDF | 2097152 | 512 | 1.0 | 2.40e-16 |
| AthenaK VTK | 2097152 | 1 (export) | 1.0 | 2.40e-16 |
| AthenaPK PHDF | 2097152 | 512 | 1.0 | 2.40e-16 |

All retained ID pairs are unique in these files. HDF fields and geometry
were compared directly to the original array using the returned block
and within-block indices; VTK fields compared to the independent M10.1
raw parser. All three contain only level zero. These are genuine
simulation outputs, but not a native mixed-refinement validation.

Actual-format synthetic native HDF5 and binary fixtures: 15 meshblocks,
120 active cells (56 at level 0, 64 at level 1) in a 2-by-2-by-2 domain,
with asymmetric sentinel fields and tracer. Expected total cell volume
8 and mass 8086 in test units. Verified IDs, geometry, levels, field
alignment (zero error), passive scalars and volume. Tested PHDF and a
primitive-bearing RHDF-format fixture. For binary, independent read with
upstream AthenaK bin_convert.read_binary agrees exactly with the new
adapter for all six fields and levels. This is a synthetic fixture, not a
native AthenaK simulation run. Malformed/truncated, ghost and partial
snapshot tests reject. Synthetic BHW has 15 cells, 2 levels, volume ratio
1 and mass ratio 1 to roundoff. Full production BHW file is not available
locally in this turn; v0.5.0 real acceptance is preserved as prior evidence.

Python 3.12.16 local full regression: 492 passed, 8 skipped, 0 failed
(500 collected); see local_pytest_v0.5.1.log. One pre-existing third-party
pytest deprecation warning. No installation of chianti-tools required.

## Workstation qualification

Use the original superwind files and the full BHW export already on your
computer. From the extracted v0.5.1 directory:

```bash
export PYTHONPATH="$PWD/src"
SNAP=/path/to/snapshot_high_turb_02080.rhdf
python -c "import chianti_tools as ct; print(ct.__version__)"
set -o pipefail
python qualification/synth/qualify_mesh_readers.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --blackholeweather "$SNAP" \
  --out mesh_qualification.json 2>&1 | tee mesh_qualification.log
python -m pytest -v -o faulthandler_timeout=60 2>&1 | tee pytest-v0.5.1.log
tar czf artifacts-v0.5.1.tar.gz mesh_qualification.json \
  mesh_qualification.log pytest-v0.5.1.log
```

The BHW reader is streamed and does not use the code-unit overrides.
Expected BHW levels 0--10, 20447232 source cells, total mass
4.054700551486728e44 g, and domain volume 1e6 kpc^3. Aggregate volume gate
1e-6 and BHW source mass gate 1e-10. For Athena readers, unit defaults
match the superwind; use --length-cm, --time-s, --mass-g for other
simulations. If a native mixed-level AthenaK binary is available, also
run --athenak-bin on that file; native mixed ATHDF and PHDF can be checked
with the same --athenapp and --athenapk arguments, using their correct
units. Do not redistribute the raw shared BHW data.

## Milestone boundary

Volume agreement and unique snapshot-local ID pairs are necessary but
not sufficient to prove that AMR leaves are disjoint and exactly cover
the domain. M11.3 will qualify global geometry (including overlap/gaps,
duplicate physical leaves and refinement consistency); M11.4 will
implement/qualify conservative multiresolution projection. M10 uniform
grid projection and spectral methods are not yet scientifically validated
for the full 11-level BHW hierarchy. High-temperature atomic coverage,
relativistic velocity treatment, streaming synthesis and performance
qualification remain distinct work. The current release is a reader
candidate, not a claim of production CIE synthesis for the AGN simulation.

## Workstation acceptance (2026-12-11)

All four real inputs PASS. 492 passed, 8 skipped in 14.39 s.
BHW: 20,447,232 cells, levels 0–10, volume ratio 1.0000000000000004,
mass ratio 0.999999999999999, 16.85 s. Uniform Athena inputs all retain
2,097,152 cells and unit volume ratio. Evidence in evidence_m11_2/workstation.
Native refined Athena production data remain unavailable; synthetic
native-format coverage is accepted for this milestone, not production
qualification of every format.
