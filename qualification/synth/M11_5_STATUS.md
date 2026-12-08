# M11.5 — v0.5.4 Chunk-based and out-of-core processing

**Status: ACCEPTED (2026-12-11).** M11.4 accepted (all four real inputs,
16/16 cases, 532 passed and 8 skipped). Real BHW projection evidence
and image retained under M11.4.

## Implementation and limitations

- iter_snapshot: BHW reads bounded HDF5 member rows; Athena++ ATHDF and
  AthenaPK PHDF/native RHDF read each yt active-cell I/O meshblock;
  AthenaK v1.1 binary reads one native block and checks full-domain volume
  on exhaustion. Each emitted batch has at most chunk_size rows.
- Legacy AthenaK VTK still uses eager parsing, with explicit allow_eager=True.
  All native paths preserve IDs, widths, velocities and passive scalars.
  Underlying HDF5/meshblock I/O needs a native block plus mesh index;
  no claim that the absolute row bound applies to those buffers.
- iter_emissivity calls an evaluator once per batch. Existing CIE routines
  can be invoked for each batch; strict temperatures/atomic grids remain
  unchanged and chunk-local grids may differ numerically. This milestone
  does not independently qualify large-snapshot CIE atomic physics.
- write_emission_store / iter_emission_store: one self-contained intrinsic
  emissivity vector alongside native hydro, geometry, identity, scalars
  and full BHW raw rows (without storing a second copy of hydro fields).
  The HDF5 store retains user-supplied label/provenance, source metadata,
  mass, volume and total emitted power, chunk-level Fletcher32 checksums.
  Writes use a temporary sibling and atomic no-overwrite hard-link
  publication. A filesystem with hard-link support is required. Failures
  clean up the temporary file; no partial final file is published.
  A hard kill may leave an unpublished hidden temporary file.
- Replay uses independent batch sizes with no source file or atomic data
  required; project_amr accepts these aligned pairs directly. Map output is
  still in memory. Disk-backed PPV/IFU output, shared atomic coefficient
  grids, multiphase temperature policies and acceleration are future work.

## Local qualification

- Actual mixed-level Athena HDF5 and binary fixtures: exact native field
  parity by mesh identity, passive scalars, geometry audit and disk replay.
- Compressed BHW fixture: all original structured member fields retained,
  including optional NaN dispersion; changed write/read chunk boundaries
  produce the same map. Failed writes never publish; incomplete files and
  existing paths rejected.
- Three real uniform superwind files: stream/write/replay/direct map gates
  PASS (AthenaK VTK uses explicit eager reader fallback).
- Full 20,447,232-cell synthetic nested hierarchy: write/read/reproject,
  mass/volume/pointwise map conservation, bounded evaluator rows.
  Synthetic density proxy only; 106.1 MiB measured peak RSS, not a
  prediction of real BHW CIE memory. Synthetic compressed storage is
  about 231 MiB, whereas real BHW could require up to about 4.1 GB.

## Qualification commands

Use the same accepted snapshots/units as M11.3. Allow at least 5 GB
temporary free space in --work-dir for BHW; temporary test stores
are automatically removed on normal completion. The test quantity
is a mass-density proxy (1 erg/s/g), not CIE. No CHIANTI data required.

```bash
export PYTHONPATH="$PWD/src"
SNAP=../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf
set -o pipefail
python qualification/synth/qualify_stream.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --blackholeweather "$SNAP" \
  --reference-json qualification/synth/evidence_m11_3/workstation/leaf_qualification.json \
  --out stream_qualification.json 2>&1 | tee stream_qualification.log
python -m pytest -q -o addopts='' -o faulthandler_timeout=60 2>&1 | tee pytest-v0.5.4.log
tar czf artifacts-v0.5.4.tar.gz stream_qualification.json stream_qualification.log pytest-v0.5.4.log
```

Use the actual AthenaK VTK location (normally
../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk).
Example to persist a store and replay it into a 20 kpc map:

```bash
python examples/synth_stream.py "$SNAP" --store bhw_mass_proxy.h5 \
  --axis y --fov-kpc 20 --bins 512 --out bhw_stream_map
```

This optional example retains the store; don't run it unless there is
adequate disk space. Actual CIE option requires a valid atomic database,
explicit abundance file, ion/wavelength, and temperatures within table
support. See example --help. BHW covers temperatures outside CIE support;
M11.7 will add explicit policies rather than silently extrapolating.

Synthetic benchmark: python qualification/synth/benchmark_stream.py

Final local regression: 539 passed, 8 skipped, 1 existing third-party
warning in 17.81 s. Synthetic store/replay/direct check: 30.17 s
(end-to-end, concurrently with other local qualification processes),
241,729,083 compressed bytes, 111,259,648 peak RSS bytes,
normalized luminosity-map L1 2.52e-16 and volume-map L1 2.82e-16.

Workstation acceptance: all four inputs PASS, 539 passed / 8 skipped;
real BHW 20,447,232 cells, maximum chunk 65,536, store 1,796,432,084 bytes,
write 26.38 s, replay 13.71 s, direct/replay map L1 1.08e-17.
