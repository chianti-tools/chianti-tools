# M10.7 — v0.4.6 accepted: Instrumental response

Base: accepted v0.4.5. New instrument.py only; previous science modules
unchanged except version and exports. SciPy optional synthesis dependency
already exists. Gaussian response integrates uniform input-bin density
over each output bin; no center-only approximation or tail normalization.
Separable aligned Gaussian PSF (pc/arcsec) and LSF (km/s or c/R);
exact overlap rebinning with zero widths. Angular conversion uses
small-angle Euclidean distance. Response losses refer to input PPV.
Pre-applied instrumental broadening cannot be accidentally repeated;
explicit override supports additional convolution. Output nominal FWHM
is quadrature metadata, not a measured linewidth.

Ideal detector counts: flux, constant collecting area/throughput,
exposure, rest-wavelength photon energy, background per voxel, optional
seeded Poisson and Gaussian read noise. No instrument calibration files,
noise covariance, saturation, cosmology or FITS/WCS. No spatially
varying/rotated PSF, wavelength-dependent LSF or spectral throughput.

## Local qualification
58 synthesis tests passed (11 new). Gaussian transfer compared with
independent SciPy numerical quadrature; exact overlap, PSF/LSF,
cropped budgets, angular/flux units and deterministic detector noise
verified. Full pytest unavailable locally.
Actual accepted real CHIANTI O III oblique 200x175x215 cube was used
for response qualification with an explicitly allowed additional
25 km/s LSF (input already 20 km/s). Joint response reference L1
1.02e-15; flux budget error zero; see local_instrument_results.json.
Example also tested on this cube without adding a second LSF.
Markdown and LaTeX sources updated; PDF compile not verified.

## Workstation qualification
Nine line/snapshot pairs, each with z-axis and 45-degree inclined
thermal-only input PPV (18 cases). Compare PSF/LSF/rebin to independent
normal-CDF antiderivative plus matrix contractions, normalized L1
and budget <1e-12; verify identity, deliberate cropping losses, flux
and detector expectations. Expected 411 passed, 8 skipped, 0 failed.

```bash
PYTHONPATH="$PWD/src" python qualification/synth/qualify_instrument.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --maps-dir instrument_products --out instrument_qualification.json
PYTHONPATH="$PWD/src" python -m pytest -v 2>&1 | tee pytest-v0.4.6.log
```

Outputs compact moment-0 and profile/expected-count maps. The example
synth_instrument.py exports full observed PPV and optional detector counts.

## Workstation acceptance — 2026-12-10

**ACCEPTED.** CHIANTI 11.0.2: all nine line/snapshot pairs and 18
instrument-response configurations passed. Full regression: 411 passed,
8 skipped, 0 failed (7.55 s). Maximum independent response normalized
L1 1.1718e-14; maximum flux budget error 2.3954e-16.
Independent audit of the 18 stored NPZ files verified shape, finite
nonnegative luminosities and detector expectations, profile and moment-0
integrals, angular conversion, count-map proportionality, and source
luminosity against corresponding accepted M10.6 views. Maximum stored
consistency 4.0722e-15, maximum count-map proportionality error 3.6362e-16,
and maximum M10.6 luminosity discrepancy 2.4531e-16. Maximum reported
fractional full-window loss 3.6796e-16; deliberately cropped fractions
0.1189847–0.1285275. Evidence in evidence_m10_7 and SHA-256 inventory.
No production source changes at acceptance. LaTeX PDF compile remains
unverified. The instrumental response is idealized Gaussian with constant
throughput, not a calibrated instrument-specific simulator.
