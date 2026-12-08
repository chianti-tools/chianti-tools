# M11.9 — v0.5.8 C++ and OpenMP synthesis acceleration

**Status: ACCEPTED (2026-12-11).** M11.8 is accepted (104 real-data gates,
580 passed/8 skipped/0 failed). Its workstation JSON, logs and original NPZ
science products, including the returned [O III] kinematics, are retained in
`evidence_m11_8/workstation/` with checksums. No original simulation is bundled.

## Native scientific implementation

- Optional `ct_synth_backend.cpp` and `make synth OPENMP=0|1` target, independent
  of the existing CEL/PIE/Fortran build and platform packaging. Python remains
  the default. Explicit `backend='cpp'` requires a compatible built library;
  `threads>1` requires OpenMP. Source archives contain no native binary.
- Native pair enumeration uses checked Python Cartesian footprint bounds and
  prefix offsets, computes the same positive cell/pixel intersection volumes,
  and writes disjoint pair ranges. The single-pixel fast path stays in NumPy.
  Pair batches retain original order. No dense hydro grid, no overlap repair,
  no fractional curved-region approximation and no duplicate cube per thread.
- Map accumulation parallelizes across independent line rows and the volume
  row. Delta-channel scatter is serial in input order; footprint generation
  may be parallel. Broadened PPV parallelizes across disjoint channel rows,
  with the same tail-stable Gaussian integral and no velocity-tail truncation.
  Budget accounting, bin membership, selection, thermal widths, independent
  spatial/spectral losses and disk-backed cube publication are unchanged.
- Native accumulation order per row is independent of requested thread count.
  C++ erfc and SciPy ndtr may differ at floating-point roundoff. No fast-math
  flags used; separate multiply/add rounding. Numerical parity is tested by
  normalized L1 rather than a relative error for infinitesimal Gaussian tails.
- New backend/threads controls on `project_amr`, `project_multiline`, `ppv_amr`;
  backend provenance in map and PPV products (compiler, ABI, library digest,
  requested threads). Old cube metadata is still readable; no inferred native
  provenance for earlier products. The native library remains manually built,
  not yet a newly qualified wheel/Conda binary. Linux GCC tested; other
  compilers/platforms require qualification. No native replacement of the
  accepted atomic solver or M11.8 CIE cache.

## Plotting changes

`plot_synth_multiline.py` and PPV examples use shared publication helpers:
300 dpi, rasterized QuadMesh image/colorbar layers and vector annotations;
PNG and tight PDF, compact EPS via optional `pdftops -eps -level3`. Verify
numeric bounding box before publishing EPS; no Ghostscript page-inference
conversion. If pdftops is unavailable, warn and use a larger rasterized direct
EPS, or request only PNG/PDF. `--dpi 600` is available; numerical NPZ unchanged.
Pretty labels by default: familiar optical forbidden transitions are bracketed,
other lines use spectroscopic stage and vacuum wavelength. `--ion-labels
internal` retains the old labels. `--moment-min-fraction 1e-3` defaults to a
0.1% peak Moment 0 **display-only** threshold; `--moment-min-power` combines
an absolute threshold in erg/s per pixel (g for mass proxy), with the larger
of the two thresholds used. Zero means zero calculated contribution, not
physical vacuum; unsupported total power is still unknown. `--zero-color`
(default black) and `--invalid-color` (default lightgray) distinguish zero
and nonfinite/invalid values in channel and logarithmic maps. Masked kinematic
pixels use invalid color. No numerical threshold on stored moments or PPV.
New PPV NPZ retains the exact integrated blue channel and its bounds; older
NPZ may omit it. `plot_synth_ppv.py` shows the central saved channel instead
of fabricating the missing blue channel. Existing raw NPZ data are untouched.

## Local qualification

Linux, Python 3.13.5, GCC 14.2.0, OpenMP 201511; optional native serial and
OpenMP builds both exercised. All 13 new focused tests pass in both builds.
Full local regression: 566 passed, 35 skipped, zero failures in 16.45 s
(archived v0.5.7 local: 553 passed, 35 skipped). Workstation expectation
with the new native library built and prior dependencies: 593 passed, 8
skipped; execute to confirm. Without the optional library, native-only tests
are skipped, not treated as passes. Existing six tarfile extraction
deprecation warnings remain. Synthetic 48^3 = 110,592 cells, five artificial
line powers, 192^2 maps and 96^2 x 50-channel PPV. 42/42 gates passed (1,2,4
threads); maps and delta cubes exact, thermal cube max normalized L1
7.99423e-17 and max materially emitting moment error 4.26326e-14 km/s.
Native hashes identical across thread counts. Single timed pipeline passes
(includes synthetic source creation, geometry, validation, and disk cube I/O):

| Backend | Maps (s) | Delta PPV (s) | Thermal+20 km/s FWHM (s) |
|---|---:|---:|---:|
| Python | 0.3164 | 0.1137 | 2.3064 |
| C++ 1 | 0.0926 | 0.0498 | 1.4607 |
| C++ 2 | 0.0948 | 0.0552 | 0.7656 |
| C++ 4 | 0.0907 | 0.0514 | 0.6236 |

Peak process RSS 193.29 MiB across entire qualification; not per-backend RSS
or strict memory bound. Timings depend on cache state, geometry and host;
no real BlackHoleWeather speedup is claimed. The Python cProfile report
identifies pair generation/searchsorted/accumulation as map hotspots. Native
thermal rows parallelize the channel work. Separate 15-leaf real-format HDF5
fixture store/replay, reference NPZ, phase budgets, delta/thermal PPV and
thread hashes passed 48/48 gates. Optional raw snapshot/atomic profiling passed
3/3 fixture gates with the existing small atomic-data fixture; not actual BHW
or CHIANTI 11.0.2. All three publication figures were regenerated from the
returned actual BlackHoleWeather NPZ arrays, not proxy data. Map EPS ~243 KiB,
page ~916 x 573 pt versus reported 256 MB original; EPS and PDF rendered and
inspected. Historical PPV replot uses its retained central channel; future NPZ
retains exact blue map. See local evidence directory for JSON/logs and figures.

## Workstation build, qualification and regression

From the extracted source root, with the existing environment (no install):

```bash
export PYTHONPATH="$PWD/src"
make -C src/chianti_tools/cpp synth OPENMP=1
python -c 'import chianti_tools as ct; from chianti_tools import synth; print(ct.__version__); print(synth.native_synth_status())'
set -o pipefail
python qualification/synth/qualify_native_synth.py \
  --store bhw_multiline_emission.h5 \
  --reference-npz qualification/synth/evidence_m11_8/workstation/bhw_multiline_xz.npz \
  --threads 1 2 4 8 --bins 512 --ppv-bins 128 --channels 50 \
  --profile --out native_synth_qualification.json \
  2>&1 | tee native_synth_qualification.log
python -m pytest -q -o addopts='' -o faulthandler_timeout=60 \
  2>&1 | tee pytest-v0.5.8.log
tar czf artifacts-v0.5.8.tar.gz native_synth_qualification.json \
  native_synth_qualification.log pytest-v0.5.8.log
```

Use the actual path of your M11.8 shared emission store; it is not in the
archive. If necessary regenerate with the M11.8 command. Reference map grid:
LOS y, full LOS depth, centered 20 kpc square, 512 pixels, five accepted
lines. The qualifier compares actual stored contributions and phase budgets,
accepted NPZ, Python reference and C++ backends with different thread counts;
PPV uses selected line 0 by default, 128^2 sky grid, 50 bins over ±500 km/s,
both delta and thermal+20 km/s FWHM. No new atomic solve required. Runtime
may be substantial; repeated passes and profiling are deliberate. Adjust
thread list for available cores; use `--scratch` for temporary cube directory
on suitable disk. Local synthetic qualification without `--store` does not
substitute for real-data acceptance. Profile read/validation separately;
I/O/cache order and process RSS must not be mistaken for isolated kernel speed.

Optional raw-snapshot profile (compares cold/warm Python and warm selected
native projection with original MultiLineCIE solver):

```bash
SNAP=../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf
CHI=./chianti
IONEQ="$CHI/ioneq/chianti.ioneq"
ABUND="$CHI/abundance/sun_photospheric_2021_asplund.abund"
python qualification/synth/profile_synth_pipeline.py \
  --snapshot "$SNAP" --root "$CHI" --ioneq "$IONEQ" --abund-file "$ABUND" \
  --allow-composition-mismatch --backend cpp --threads 4 \
  --out native_pipeline_profile.json 2>&1 | tee native_pipeline_profile.log
```

This is an optional additional timing profile, not necessary for store-replay
parity. Add its JSON/log to the artifacts if run. CIE evaluation remains on
NumPy here; measure raw reading/validation, atomic cache evaluation, and
remaining projection/summary time separately. No speed claim from timing only.

## Remaining limitations

Full BHW native replay not run locally. Numerical support is not physical
CIE validity; relativistic effects, PIE/NEI, selected-store FITS provenance,
clipped-cell thermal PPV, oblique AMR and instrument calibration remain
unqualified. M11.10 is a separate milestone after workstation acceptance.

## Workstation closure

Returned artifacts in `evidence_m11_9/workstation/` verify 61/61 native gates, 3/3 raw pipeline gates, 593 passed/8 skipped/0 failed (16.96 s). Actual OpenMP probes 1,2,4,8; exact map and delta PPV parity; max thermal cube L1 7.802e-17; max moment error 1.137e-13 km/s; native hashes identical across thread counts. Peak RSS 257.77 MiB. Thermal PPV Python 65.88 s vs native 1 thread 127.33 s and 8 threads 33.56 s. Warm full pipeline 39.29 s vs 36.16 s (native 8 threads). Initial serial build rejected a multi-thread sweep correctly; explicit OPENMP=1 resolved it. Native source retained in M11.10. Original local limitations above describe the pre-workstation candidate.
