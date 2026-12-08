# M11.3 — v0.5.2 AMR leaf-cell geometry and conservation

**Status: ACCEPTED (2026-12-11).** M11.2 accepted on all four real inputs
(492 passed, 8 skipped); workstation evidence retained under M11.2.
No changes to CIE, native readers, projection, spectra or FITS physics.

## Algorithm and acceptance gates

For a full 3-D Cartesian dyadic mesh, native width at level l is root
width / 2^l. Each center must lie on its own cell-center lattice
(within 1e-5 cell widths), and each width must agree to 1e-6 relative.
Per-cell native volume vs product of widths is checked to 1e-10.
Unknown root dimensions are inferred from domain extent, native widths
and level, never from the reference voxel grid.

Canonical nonnegative lattice indices are encoded with Morton
interleaving (up to 21 bits/axis). Sort per-level keys to detect
duplicates. Shift a finer key by three bits per level difference to
test whether a coarser ancestor exists. Count the exact union using
Python integers: a level-l cell contributes 8^(L-l) finest cell
equivalents at maximum level L, unless an ancestor already covers it.
The excess count is summed cell equivalents minus union; the gap
count is domain equivalents minus union. For acceptance, both must be
zero, and global (grid ID, local cell ID) pairs must be unique.
The sum of physical volumes must match domain volume to 1e-6 relative.
Optional independent mass and cell count gates compare prior accepted
references (mass tolerance 1e-10). BHW also compares both source and
assigned mass metadata in the qualification CLI.

No dense finest grid, no geometric repair, no projection change.
Streaming retains sparse O(N) keys and IDs, not all hydro fields.
Typical packed IDs and Morton keys each use eight bytes per cell with
temporary sorting buffers; wider IDs use a lossless structured sort.
Only full Cartesian dyadic grids with known/inferable root and valid
lattice coordinates are certified; stretched/non-dyadic, partial-domain
and >21-bit coordinate meshes are not certified. Physical tolerance
defines the canonical geometry, not arbitrary floating-point box union.

## Local qualification

- Actual Athena++, AthenaK VTK, AthenaPK superwind: each 2,097,152 cells,
  no duplicate IDs, no overlap, no gaps, physical volume unity; mass
  and cell counts agree with accepted M11.2 workstation reference.
- Native mixed-level HDF5 and binary tests: 120 cells each, exact coverage.
  Compressed BHW fixture: 15 leaves audited across chunks.
- Adversarial equal-volume duplicate/gap and parent-child/gap cases
  correctly fail, as do invalid widths, centers, volume or metadata.
  Independent brute-force occupancy oracle verifies sparse union/excess
  calculations on randomized small meshes.
- Synthetic 128^3 nested 11-level hierarchy: 20,447,232 cells, identical
  counts per level to BHW reference. Exact domain occupancy
  2,251,799,813,685,248 finest cell equivalents; no duplicate IDs,
  duplicate geometry, overlapping descendants, gaps or excess; mass
  ratio 1.0, volume ratio 0.9999999999999996. 7.63 s in local benchmark.
  This is **synthetic**, not the production BHW raw file.
- Full regression: **513 passed, 8 skipped, 0 failed**, 16.11 s.
  One existing third-party pytest warning.

## Workstation qualification

Run from the extracted v0.5.2 directory (no installation needed).
Update SNAP to point to the actual BHW snapshot.

```bash
export PYTHONPATH="$PWD/src"
SNAP=../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf
set -o pipefail
python qualification/synth/qualify_leaf_geometry.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --blackholeweather "$SNAP" \
  --reference-json qualification/synth/evidence_m11_2/workstation/mesh_qualification.json \
  --out leaf_qualification.json 2>&1 | tee leaf_qualification.log
python -m pytest -q -o faulthandler_timeout=60 2>&1 | tee pytest-v0.5.2.log
tar czf artifacts-v0.5.2.tar.gz leaf_qualification.json leaf_qualification.log pytest-v0.5.2.log
```

Reference JSON is for these same snapshots and units only. For a new
native snapshot omit --reference-json or supply its independent M11.2
reference; BHW source/assigned mass and count always checked via metadata.
For other native systems specify --length-cm, --time-s, --mass-g.

The BHW audit should infer root [128,128,128] and level 10 with each
overlap/gap/duplicate count zero if the source really is a complete
dyadic leaf partition. These are expectations, not a claim of actual
BHW M11.3 acceptance; the production file is on the user's workstation.
A passing geometry audit is prerequisite for M11.4 conservative
multiresolution projection.

## Workstation acceptance
All four actual inputs passed every gate. BHW: 20,447,232 leaves, maximum level 10,
zero overlaps, gaps and duplicate IDs; volume ratio 1.0, mass ratio
0.999999999999999, 19.81 s. Regression progress reached 100% with eight
skip markers and no failures (513 passes inferred from 521 collected).
