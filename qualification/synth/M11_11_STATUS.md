# M11.11 — v0.5.10 BlackHoleWeather scientific validation

**ACCEPTED — 121/121 workstation scientific gates passed; 614 passed, 8 skipped, zero failures (19.11 s).** The actual full closure took 2007.676 s with peak RSS 545.004 MiB. Fresh CIE cell and map L1 errors are zero for all five lines. All six FITS/WCS products pass. Original artifacts and checksums are retained in `evidence_m11_11/workstation/` (private local evidence; not in public distributions). Cross-platform distribution qualification is separate from scientific acceptance.

M11.10 is accepted: all 56 actual BHW gates, 605 passed and 8 skipped in 18.71 s. Original M11.10 archives, extracted reference arrays and SHA-256 checksums are in `evidence_m11_10/workstation/`. No atomic, plasma, coefficient-cache, native projection or PPV solver algorithm was changed. The native C++ source is byte-identical to v0.5.9. The only new package scientific-output API is optional checksummed FITS provenance for PPV/observations, not new plasma physics.

## Scientific closure scope

One known BHW exported schema-v2 snapshot at 88.82 Myr, 20,447,232 leaf cells, 100 kpc cube, levels 0–10; CHIANTI 11.0.2; Asplund 2021; original explicit composition mismatch (export X_H=0.62, chosen X_H=0.743817); mask unsupported temperatures, 3.052 pc center-selected sink exclusion. This is selected optically thin CIE line power, not a claim of total physical power or a validation against observations. No calibrated real-instrument response, dust/absorption, relativistic spectroscopy, PIE, NEI, or arbitrary oblique AMR support. No uniform finest-resolution 3D cube.

## Local evidence

32,768-cell artificial fixture, all 101 non-FITS gates passed using native four-thread footprints/PPV. Test atomic fixture fresh replay and mixed-level HDF5 closure also passed. Local regression 586 passed, 36 skipped, 0 failed; eight new tests passed, one Astropy-dependent test skipped. Six historical tarfile warnings. Expected workstation regression 614 passed, 8 skipped with all historical dependencies and compiled native library. Real FITS/WCS and full source CIE parity are mandatory before acceptance. Local evidence is in `evidence_m11_11/local/`.

## Final real-data commands

Use a fresh output directory and output JSON. Original store and snapshot are read-only. Allow several GB of temporary/output disk space; `--scratch` may point to an existing disk directory. Native thermal PPV requires repeated streaming passes; timing is informational, not a speed gate.

```bash
export PYTHONPATH="$PWD/src"
make -C src/chianti_tools/cpp synth OPENMP=1
export OMP_NUM_THREADS=8
export OMP_DYNAMIC=FALSE
STORE=../chianti-tools-v0.5.8/bhw_multiline_emission.h5
SNAP=../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf
CHI=./chianti
IONEQ="$CHI/ioneq/chianti.ioneq"
ABUND="$CHI/abundance/sun_photospheric_2021_asplund.abund"
set -o pipefail
python qualification/synth/qualify_blackholeweather_science.py \
  --store "$STORE" --snapshot "$SNAP" --root "$CHI" \
  --ioneq "$IONEQ" --abund-file "$ABUND" --allow-composition-mismatch \
  --reference-npz qualification/synth/evidence_m11_8/workstation/bhw_multiline_xz.npz \
  --reference-kinematics qualification/synth/evidence_m11_10/workstation/bhw_phase_kinematics.npz \
  --backend cpp --threads 8 --products bhw_science_products \
  --out blackholeweather_science_qualification.json \
  2>&1 | tee blackholeweather_science_qualification.log
python -m pytest -q -o addopts='' -o faulthandler_timeout=60 \
  2>&1 | tee pytest-v0.5.10.log
MPLBACKEND=Agg python examples/plot_synth_science_validation.py \
  bhw_science_products/science_diagnostics.npz --out bhw_science_publication \
  --formats png pdf eps --dpi 300
tar czf artifacts-v0.5.10.tar.gz blackholeweather_science_qualification.json \
  blackholeweather_science_qualification.log pytest-v0.5.10.log \
  bhw_science_products/science_diagnostics.npz
tar czf artifact-extra-v0.5.10.tar.gz bhw_science_products bhw_science_publication_*
```

The main archive is required for review; the extra archive is optional but useful for the M11 report (six compressed FITS cubes, ten multi-line maps, scientific figures). The original 1.1 GB snapshot and shared 2.89 GiB store do not need to be uploaded again. `PASS` with all gates and the expected regression is full closure. `--replay-only` and `--fixture` explicitly produce partial/non-real status, never final acceptance. `--skip-fits` is permitted only for such partial validation.

### Canonical convergence tests

The five-line central 20 kpc y-view is generated independently at 128², 256², 512². [O III] thermal PPV at 50 channels also uses all three spatial grids. Compare exact grouped pixel/channel sums with normalized L1 <= 1e-10, not interpolated surface-brightness images. All three Cartesian directions at identical 20 and 100 kpc full-depth fields, and centered 2 kpc/0.2 kpc finite-depth cubes, are checked against an independent rectangular overlap integral. Representative O III, O VI, O VII thermal cubes at 128² use 50/100/200 channels over ±1000 km/s and same finest channel width for ±500/±2000 km/s. Gaussian truncation moments and half-bin error bounds separate finite-window loss from bin-center approximation. This is numerical observation-grid consistency, not a convergence test of the underlying hydro calculation. No arbitrary demand that finite-window moments equal infinite-window moments.

Direct prebin thermal+20 km/s LSF moments are compared with the independent finite-window Gaussian integral; an idealized PSF/LSF response is checked for additivity/separability and duplicate LSF rejection. FITS round trips (intrinsic and observed, velocity/wavelength/energy) check exact cube order, flux-density integration <=1e-12, spectral centers, illustrative celestial WCS pixel roundtrip <=1e-5, moments, FITS checksums and JSON provenance SHA. Real instrument calibration is not implied by synthetic sky placement at 10 Mpc.
