# M11.6 — v0.5.5 Multiresolution PV, PPV and IFU

**Status: ACCEPTED (2026-12-11).** All four actual snapshots, full and cropped (8/8 cases), passed final workstation qualification. Final workstation evidence: `evidence_m11_6/workstation/`. M11.5 also accepted.

## Scope and algorithm
- synth.ppv_amr: exact Cartesian leaf footprints and LOS depth clipping
  via shared accepted M11.4 overlap arithmetic, no center deposition.
  Axis x/y/z; positive LOS velocity is recession for los_sign=1.
- Positive channel power is epsilon times intersection volume times
  Gaussian CDF bin weight (or a delta bin). Thermal and instrumental
  Gaussian dispersions combine in quadrature. No spectral renormalization.
  Spatial loss is accumulated directly, spectral loss from retained
  spatial power only; total must close input luminosity.
- Accept resident intrinsic LineEmission, aligned vector, callable
  stream, or paired stream including M11.5 HDF5 replay. Explicit ion and
  matched rest wavelength for non-LineEmission input. Fractional region
  weights are not a geometric footprint; use depth and pixel edges.
- AMRPPVCube subclasses PPVCube: existing aperture profiles, axis-aligned
  or rotated sky slit PV, channel slicing, moments, instrument observation
  and FITS/WCS interfaces. Nonuniform sky pixels supported in the cube;
  existing linear celestial/physical FITS WCS requires uniform sky edges.
- Optional output_dir holds a float64 NPY memmap (velocity,vertical,horizontal)
  and metadata JSON; published only after successful calculation; rejects
  existing output path, checks free space. Read-only reopen with
  load_amr_ppv. No dense finest-level Cartesian grid or full RAM cube
  required when using disk output. OS can cache mapped pages. Existing
  FITS export, instrument convolutions and full cube intensity properties
  can materialize large arrays; they are not disk-backed operations.
- Broadening evaluates all requested channels for nonzero-width pairs.
  Large thermal runs may be expensive prior to M11.8/M11.9. Nonrelativistic
  LOS kinematics; no oblique AMR viewing, no relativistic jet transfer,
  no absorption or PSF in the native deposition. Rotated slit on the
  projected sky is supported via slit_pv. Subgrid dispersion not inferred.
  No new atomic physics; extreme-temperature CIE handling remains M11.7.

## Local qualification
- Independent mixed-cell 3D prism and Gaussian CDF oracle, all LOS axes,
  nonuniform pixels/bins, clipped depth, reversed LOS, bounded batches.
- Exact or roundoff-level uniform-grid parity with existing ppv, including
  thermal broadening, profile and PV. Disk replay, no-overwrite and failed
  publication, tiny spectral loss next to bright cells. FITS velocity,
  wavelength, energy and loss metadata checked in regression.
- Actual Athena++, AthenaK VTK, AthenaPK: full y-axis cube and cropped
  FOV/depth/velocity window; direct projection, independent weighted
  histogram, moment0, velocity-channel integral, full-width PV,
  luminosity accounting and disk replay. Full cube FITS data and WCS
  validated. Test quantity is unit-specific-power mass proxy, not CIE.
- Synthetic 20,447,232-cell nested hierarchy with spatially varying
  velocity field and disk-backed cube. Real BHW file on user's machine.

## Workstation qualification
Use accepted M11.3 snapshots/units. Test temporary cubes are removed.
No CHIANTI data required for these mass-weighted checks.
```bash
export PYTHONPATH="$PWD/src"
SNAP=../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf
set -o pipefail
python qualification/synth/qualify_amr_ppv.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --blackholeweather "$SNAP" \
  --reference-json qualification/synth/evidence_m11_3/workstation/leaf_qualification.json \
  --out amr_ppv_qualification.json 2>&1 | tee amr_ppv_qualification.log
python -m pytest -q -o addopts='' -o faulthandler_timeout=60 2>&1 | tee pytest-v0.5.5.log
tar czf artifacts-v0.5.5.tar.gz amr_ppv_qualification.json amr_ppv_qualification.log pytest-v0.5.5.log
```
Optional real BHW kinematics (mass proxy only):
```bash
MPLBACKEND=Agg python examples/synth_amr_ppv.py "$SNAP" --proxy \
  --axis y --fov-kpc 20 --bins 256 --vmax 1000 --channels 100 \
  --slit-width-kpc 1 --plot-vmax 500 --cmap inferno --out bhw_kinematics
```
Use --cmap gray_r for grayscale. Outputs PPV directory and two figures
(moment maps, PV/profiles and a nine-panel channel montage).
For actual line synthesis use --emission-store and --ion/--wavelength
with the matching M11.5 store; --thermal/--fwhm and --fits optional.
The real BHW CIE calculation remains subject to M11.7 temperature policies.
Synthetic benchmark: python qualification/synth/benchmark_amr_ppv.py

Local final results: 549 passed, 8 skipped (18.24 s); all six real
native Athena full/crop cases passed. Synthetic 20,447,232-leaf
benchmark: 4.77 s deposition, 90.68 MiB peak process RSS; map L1
relative to input 2.74e-14, independent profile L1 9.01e-13.
This benchmark is a mass proxy, not a CIE runtime measurement.
Real BlackHoleWeather workstation qualification PASS: all eight full/cropped cases, 549 passed, 8 skipped in 16.39 s. Evidence in evidence_m11_6/workstation.
