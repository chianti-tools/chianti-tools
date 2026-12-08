# M10.5 — v0.4.4 accepted: velocity-resolved synthetic observations

Base: M10.4 accepted v0.4.3. Reader, plasma, line emissivity and projection
implementations unchanged. New spectra module uses accepted geometry and
cell luminosities. The optional synth dependency includes SciPy; the
unbroadened path uses only NumPy.

## Public API

- synth.ppv(line, velocity_edges_kms, axis="z", los_sign=1, thermal=False,
  instrumental_fwhm_kms=0): PPVCube, shape (velocity, vertical, horizontal).
- cube.profile() / synth.line_profile(cube): integrated line profile.
- cube.pv(along="x", slit_center_pc=0, slit_width_pc=2) / synth.pv(cube,...):
  finite or full-width long-slit position–velocity spectrum.
- Units are integrated luminosity per channel (erg/s), with intensity and
  per-km/s accessors for PPV and profile. Positive LOS denotes recession
  for observer on negative axis; sign reversal is explicit.
- Gaussian Doppler and instrumental dispersion summed in quadrature;
  channel fractions integrated analytically via normal CDF. Finite
  velocity-window losses are reported, not renormalized.
- Aligned uniform Cartesian geometry only; no AMR, rotation, PSF,
  radiative transfer, FITS WCS, or wavelength-space rebinning.
- Cube allocation defaults to 512 MiB maximum (working arrays extra).

## Local results

37 synthesis tests passed, including 8 new analytical tests (SciPy
installed). Full pytest unavailable in local environment. Actual supplied
128^3 AthenaK snapshot geometry and velocity, with synthetic emissivity
rho^2*1e12 in 1.5e4<T<2e6 K and zero elsewhere, passed every axis:
unbroadened normalized PPV L1 = 0; max broadened profile L1 = 2.00e-15;
max broadened map L1 = 1.76e-16. See local_velocity_results.json.
These are not real CHIANTI line calculations.

The requested superwind comparison figure was regenerated directly
from M10.4 retained NPZ files with examples/synth_superwind_maps.py.
Markdown, Sphinx Markdown, API reference and LaTeX source updated.
Local LaTeX PDF build remains unverified (previous environment lacked
pdflatex.fmt).

## Workstation qualification gate

All nine real CHIANTI line/snapshot cases, all 27 axes must pass:
unbroadened full PPV against independent NumPy histogramdd (normalized
L1 <1e-12); integrated map and luminosity against M10.4;
full-width and 2 pc central PV against independent sums; broadened
(thermal and 20 km/s instrumental FWHM) profile against independent
erf-based cumulative integration and map conservation (<1e-12).
Velocity window +/-1000 km/s in 100 channels, appropriate for supplied
superwind snapshots. General velocity windows may truncate flux; not
all choices need to conserve all input luminosity.

Expected full pytest: 390 passed, 8 skipped, 0 failed with the workstation
dependencies including SciPy. Run without installation:

```bash
PYTHONPATH="$PWD/src" python qualification/synth/qualify_velocity.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --maps-dir velocity_products --out velocity_qualification.json
PYTHONPATH="$PWD/src" python -m pytest -v 2>&1 | tee pytest-v0.4.4.log
```

The compact qualification outputs contain PV and profile arrays, not the
full large PPV cubes. examples/synth_velocity.py exports full PPV cubes.

## Workstation acceptance — 2026-12-10

All nine line/snapshot cases, 27 axes passed on CHIANTI 11.0.2; SciPy
1.18.0. Regression: 390 passed, 8 skipped, 0 failed (7.52 seconds).
Maximum normalized L1: unbroadened PPV 0, broadened profile 2.91e-15,
broadened map 2.53e-16. Independent stored NPZ consistency 2.40e-16;
maximum reported fractional lost luminosity 1.23e-16 (roundoff).
Full [O III] example cube (200,128,128) integrated to 7.936811863734193e37
erg/s; map vs M10.4 normalized L1 2.02e-16. Evidence in evidence_m10_5.
Production source unchanged; only example plotting and documentation
improved after workstation qualification. Both revised display styles
were smoke-tested using the supplied example NPZ. LaTeX PDF compilation
remains unverified. M10.5 accepted.
