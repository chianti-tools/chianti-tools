# M10.8 — v0.4.7 accepted: FITS/WCS and scientific validation

Base: accepted v0.4.6 (M10.7). Prior reader, plasma, emissivity,
projection, velocity, viewing geometry and response science modules are
unchanged. FITS export introduces an optional Astropy dependency.

Cube SCI = selected physical quantity; LUMINOSITY, AXES, SPECTRUM,
MOMENT0/1/2, optional WCS-TAB and detector extensions. Spectral coordinates
are optical velocity, vacuum wavelength, or photon energy. Increasing
energy requires reversing the native velocity order. Native nonuniform
energy WCS uses ENER-TAB; exact bin edges are separately authoritative.
Optional nonuniform-to-uniform rebin is conservative for piecewise
constant native velocity-bin density; detector rebin is not allowed.
Cartesian physical WCS or user-defined ICRS tangent-plane coordinates,
with explicit orientation and no invented observer velocity frame.
Standalone emissivity, map, PV, channel and spectrum FITS supported.

## Local validation

Full regression suite: 425 passed, 8 skipped (Python 3.12, Astropy 8.0.3).

14 new tests, including analytical expanding shell, bipolar outflow,
rotation, flux density conservation, detector order, checksums and
WCS round trips. A real O III 5008.24 A cube from the accepted M10.6
oblique simulation was passed through instrumental spatial response
(no added LSF) and written in all three spectral coordinates. All
three recovered 7.936789625058346e37 erg/s with zero relative flux
density integration error and maximum WCS pixel round-trip error
4.37e-11 pixels. See local_fits_results.json. The demo pointing and
distance are illustrative, not actual observations.

External viewer interoperability (e.g. DS9), LaTeX compilation and
real snapshot/CHIANTI end-to-end qualification remain unverified locally.

## Workstation qualification

Run qualify_fits.py on the three real snapshots; nine line/snapshot
pairs, 27 spectral-axis variants, checksums, WCS, density integration,
moment maps, detector preservation, PV, channel, profile, emission map
and intrinsic emissivity. Relative flux integration gate 1e-12,
pixel round-trip gate 1e-5. Run the full pytest suite. Save logs and
JSON; FITS output directory optional. Workstation acceptance recorded below.

## Workstation acceptance — 2026-12-11

**ACCEPTED.** CHIANTI 11.0.2: all 27 spectral-axis configurations passed
across Athena++, AthenaK and AthenaPK. Maximum relative flux integration
error 2.3953994718334976e-16; maximum WCS pixel round-trip error
4.3662851112458156e-11. Checksums passed in every configuration.
Full regression: 425 passed, 8 skipped, 0 failed in 10.67 s
(Python 3.13.2, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, pytest 9.2.0).
An earlier full-run stall in the unchanged PIE solver was not reproducible
in the isolated test (2 passed in 2.39 s) or after dependency updates.
Exact cause not established. Python 3.14 installation was unsuccessful
and is not part of the accepted environment. The O III NPZ-to-FITS
example completed on the workstation; the original FITS archive and NPZ
are retained as evidence. External viewer and LaTeX compilation remain
unqualified. No production source changes at acceptance.
