# M10.11 — v0.4.10 region-aware scientific validation (accepted)

Base: accepted v0.4.9. This milestone closes the CIE synthesis development
sequence after workstation qualification. No change to the CIE atomic
calculation, selection weights, projection or instrument algorithms.

## Independent references and gates

- Analytical Cartesian box overlap, per-cell independent product of overlap
  lengths divided by cell widths; volume and complement conservation.
- Sphere volume at 1, 2, 4 and 8 subdivisions per axis; fine volume error
  at most 1%; independent midpoint counts on sampled boundary and other
  cells; exact discrete complement on the same quadrature.
- Fix partial-cell diagnostic: ignore endpoint roundoff within 1e-12;
  weights and selected-cell counts are unchanged.
- For each reader and each of O III 5008.24, O VI 1031.93 and O VII
  21.602 A, compare sum of intrinsic emissivity times cell volume times
  geometry/physical weights, with geometric and physical complements.
- Test map, axis PPV, thermal oblique PPV at (45,30,0) degrees, channels,
  profile, rotated slit and noise-free PSF/LSF linearity, including
  separate spatial/spectral loss accounting.
- Export selected intrinsic emissivity SCI, REGWEIGHT, EFFEMIS, FILTMASK,
  GEOWEIGHT; independently recover the per-cell arrays and luminosity.
- Export response-convolved nonempty in-region IFU in velocity, vacuum
  wavelength and energy; check flux integral, WCS, moments, checksums,
  standalone PV, profile and channel. Empty selected phase retains its
  zero luminosity; the physical complement is exported instead.
- Conservation gate is normalized L1 <= 1e-10 (relative to parent power
  for partitions), with the existing FITS round-trip gates retained.
  Differences between independently evolved reader snapshots are
  reported, not mistaken for violations of conservation.

## Local results

Real supplied 128^3 snapshots: all three geometry checks PASS; 13,256
true partial box cells in each format. Fine sphere volume error is
approximately 1.08423e-5 (0.00108423%); independently sampled midpoint
weights and complements agree exactly. See local_region_science.json.
The 5 new automated regression tests include synthetic end-to-end
region/physical/filter/PPV/response/FITS checks and empty selection.
Full regression: 453 passed, 8 skipped (461 collected); see local_pytest_v0.4.10.log.

Full CHIANTI atomic-data qualification is NOT RUN locally: the complete
database is not available in this environment. The accepted previous
workstation evidence remains bundled unchanged. Workstation qualification below resolves this local limitation.

## Workstation qualification (from source, no install)

```bash
PYTHONPATH="$PWD/src" python qualification/synth/qualify_region_science.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --out region_science_qualification.json 2>&1 | tee region_science_qualification.log
PYTHONPATH="$PWD/src" python -m pytest -v -o faulthandler_timeout=60 \
  2>&1 | tee pytest-v0.4.10.log
MPLBACKEND=Agg python examples/plot_region_validation.py \
  region_science_qualification.json --out region_convergence.png
```

Optional --products-dir PATH retains FITS products (potentially large);
otherwise FITS round trips are performed in temporary storage.
--geometry-only is a diagnostic gate and does not qualify CIE emission.

## Workstation acceptance — 2026-12-11

**ACCEPTED.** CHIANTI 11.0.2; Python 3.14.6, pytest 9.2.0, Linux.
All three geometry cases and nine full CIE configurations passed; all
27 IFU spectral axis records (velocity, wavelength, energy) passed.
All selected phases were nonempty. Regression: 453 passed, 8 skipped,
0 failed in 12.70 s (461 collected).

Maxima across all nine cases: volume partition 1.540112589372006e-14,
independent geometric luminosity 8.394581744310828e-16,
independent physical luminosity 7.359261989955182e-16,
oblique filter partition 3.4214021039362758e-16,
slit partition 1.9735817477678736e-17,
response partition 2.245411970011242e-16,
emissivity FITS luminosity 7.359261989955739e-16.
Maxima across 27 IFU records: flux density recovery 2.59422635356719e-16,
pixel round trip 2.568043555584154e-10 pixel. All checksum flags true.
Sphere fine error <=1.084229371e-5; sampled midpoint and complement
errors zero. Corrected partial-box count 13256 in all formats.
The returned JSON and logs independently checked against all numerical
gates; final raw FITS arrays were not included in the returned archive
and have not been independently re-read outside the qualifier.
The workstation evidence, checksums and transcript are retained in
evidence_m10_11. No production source changes at acceptance.
v0.4.10 is the frozen CIE synthesis baseline within the qualified scope.
