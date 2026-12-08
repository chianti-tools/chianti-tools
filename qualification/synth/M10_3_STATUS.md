# M10.3 — v0.4.2 ACCEPTED: CIE 3D emission-line emissivity

Base: accepted v0.4.1 M10.2. Reader, composition, CIE fraction, emissivity and
native solver implementations from the accepted baseline are unchanged.
The new wrapper is synth/emission.py.

## Science and numerical convention

For a single radiative transition u -> l, the all-solid-angle optically thin
volume emissivity is epsilon = n_ion p_u A_ul hc/lambda (erg cm^-3 s^-1).
The existing scalar emissivity coefficient is p_u A_ul hc/(lambda ne);
synthesis multiplies by ne*n_ion exactly once. Ion density is the accepted
CIE plasma-state n_H A_Z f_Z,q. No 4*pi factor, recombination cascades or
continuum. Electron impact statistical equilibrium and radiative decay
follow the existing solver. This is not a complete spectrum.

Wavelength matching uses existing positive-wavelength CHIANTI transition
selection with explicit maximum separation in Angstrom (default 1 A).
The resolved wavelength and lower/upper levels are returned. User-specified
level truncation is reported; independent convergence in atomic level count
and full atomic-physics/model accuracy are outside this numerical test.

Direct mode calculates a coefficient for each emitting cell. Grid mode uses
a bounded log10 T and log10 ne grid spanning active cells, with default steps
0.0125 and 0.125 dex. It uses bilinear log-coefficient interpolation for positive
corners and linear coefficients at zeros. Original local ion fractions and
densities are multiplied without interpolation. Cells with zero ne or ion
density remain zero. Validating the cell-aligned emissivity using sampled direct
populations does not imply every unsampled cell has the same error. For a new
line or extreme domain, refine grid and compare directly. No extrapolation
of the coefficient grid within the active domain. Existing collision-strength
interpolation and CIE temperature-range policies still apply.

## Evidence and gate

Local: 21/21 synthesis unit tests pass (eight new line-emission tests,
nine M10.2 tests, four M10.1 tests). Tests use the existing CHIANTI-format
atomic fixture, including direct population photon power, grid/direct
agreement, zero abundance/charge, single-node axes, density-dependent
emission, wavelength and grid guards, and CIE state requirement.

The actual AthenaK 128^3 snapshot was processed through the full new
synthesis path using synthetic CIE and atomic fixture data, NOT scientific
CHIANTI data: 2097152 positive cells, grid 206x19, 323 independent direct
population samples. Sampled volume-weighted normalized L1 = 2.225435e-5;
max absolute error/sample peak = 4.576110e-5. These are numerical checks.
Real CHIANTI, yt, h5py and complete pytest were unavailable locally; subsequent workstation acceptance is recorded below.

Workstation qualification uses three lines per snapshot:
O III 5008.24 A vacuum ([O III] 5006.84 A air; 5 levels), O VI 1031.93 A (5 levels), and O VII 21.602 A
(10 levels). These are explicitly reduced atomic models; qualification is
of synthesis and coefficient interpolation, not level convergence.
For each line the script compares at up to 324 unique samples, including
the brightest cells, uniform index coverage, and active extrema, against
direct population photon power with identical atomic data. Both sampled
volume-weighted normalized L1 and sampled max absolute error/reference peak
must be <= 1%. Require positive finite emission, exact zero in nonemitting
cells, all nine cases pass, and full regression passes (expected 374 passed,
8 skipped on the same environment). No claims for skipped tests.
No nonuniform AMR, projection, luminosity, PV/PPV or broadening implementation.

Run without installation, using the same existing CHIANTI database:

```bash
PYTHONPATH="$PWD/src" python qualification/synth/qualify_emission.py \
  --athenapp /path/to/superwind.out1.00020.athdf \
  --athenak /path/to/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk /path/to/parthenon.vars.final.phdf \
  --out emission_qualification.json
PYTHONPATH="$PWD/src" python -m pytest -v
```

Optional --root, --ioneq and --abund-file select explicit data. Default
qualification uses the accepted H/He/O mixture from M10.2.

## Acceptance — December 10, 2026 (user local date)

All nine real CHIANTI 11.0.2 cases passed for the supplied uniform Cartesian snapshots and reduced atomic models. Initial optical failure was an air/vacuum mismatch: 5006.84 A air vs 5008.239 A in the installed CHIANTI data. The qualification target was changed to 5008.24 A vacuum, and transition 4 -> 3 explicitly checked. Production code and regression tests unchanged. The user supplied a pyEQUIB README example that also uses 5008.24 A.

| Simulation | Line | Matched wavelength A | Sampled normalized L1 | Sampled max error/peak |
|---|---|---:|---:|---:|
| athenapp | O III 5008.24 | 5008.239 | 2.455227951e-05 | 3.426224708e-05 |
| athenapp | O VI 1031.93 | 1031.912 | 2.041665645e-05 | 3.421322358e-05 |
| athenapp | O VII 21.602 | 21.6015 | 1.728052589e-04 | 2.135726464e-04 |
| athenak | O III 5008.24 | 5008.239 | 2.903045640e-05 | 3.514189321e-05 |
| athenak | O VI 1031.93 | 1031.912 | 5.057734035e-05 | 5.194658543e-05 |
| athenak | O VII 21.602 | 21.6015 | 2.189797786e-04 | 2.493929810e-04 |
| athenapk | O III 5008.24 | 5008.239 | 2.898105019e-05 | 3.530244347e-05 |
| athenapk | O VI 1031.93 | 1031.912 | 5.026225068e-05 | 5.194661454e-05 |
| athenapk | O VII 21.602 | 21.6015 | 2.190421015e-04 | 2.493927854e-04 |

Regression: 374 passed, 8 skipped, 0 failed in 7.01 s. Both the initial and corrected qualification reports are archived in evidence_m10_3, with the regression log. No level-count convergence, unsampled pointwise error bound, full atomic-physics validation, skipped test qualification or nonuniform AMR claim. M10.4 projection and luminosity are next.
