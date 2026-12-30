# Scientific scope and external data

## Current numerical capabilities

- CEL/RL diagnostics and CIE synthesis retain the established public APIs.
- Fixed-temperature coupled ionization and thermal pathways are opt-in; the modern provider uses explicit atomic provenance, masks and validity policy. GF2012 and modern CHIANTI cooling are physically different approximations.
- Radial transfer is spherical and direct. Keep photon and energy ledgers, primary and Auger budgets, known fluorescence, secondary channels and signed unresolved energy separate. No diffuse 3D transfer is implied.
- The optically thin BlackHoleWeather reference combines fixed-temperature unattenuated warm PIE (259,244 solved of 262,144 coarse rows) and native hot CIE (304,575 cells). The residual H/He inventory (105,334 cells) is diagnostic. The 33 selected lines and 99 line/axis products have Newtonian and finite-window limits. Strict support, approximate ceilings and residual budgets must remain separate. Differential electron-ion free-free is not a complete spectrum. Grid-aligned selections and ideal Gaussian instrumental response are not a calibrated observing pipeline.

## Data and release boundaries

The private numerical qualification is not a new public package-wide or five-platform release qualification. Raw reference checkpoints, private workstation artifacts, qualification scripts are excluded. The maintainer-supplied supplementary atomic files are restored in this source candidate. The public source includes the numerical kernels and reusable public tests; certain research paths need external input data acquired under appropriate terms. Unavailable data must be reported as missing, not treated as zero. Do not infer physical agreement with Cloudy/XSTAR or complete optical/X-ray coverage from numerical accounting.

CHIANTI and recombination data are obtained separately. See the atomic-data inventory (`atomic/README.md` in the source tree). The original KM93 fluorescence, FS10, charge-exchange, GF2012 cooling, XSTAR-derived Compton and high-temperature fit/capture files are restored in atomic/. The high-temperature manifest is unchanged; its model remains explicit opt-in, and its rights status remains unchanged. No automatic substitution or new third-party licensing determination is implied. Redistribution clearance is still required before public publication of this candidate.

No unrestricted production-scale shielding, adaptive 3D transfer, complete absorption spectrum, scattering, radiation pressure, or thermal/hydrodynamic activation is certified; the later explicitly scoped milestones below extend the earlier baseline.

The optional Cloudy C25.00 selected-file downloader uses the pinned Zenodo release and verifies the accepted source-file byte identities. It does not bundle the files, regenerate coefficients, or qualify additional physics. See the user guide for installation and discovery.


## M12.9.7 workstation acceptance and v0.6.9 scoped integrated freeze (2026-12-25)

**ACCEPTED — bounded full-33 BHW integration.** Workstation audit PASS, six
focused tests PASS; two source hashes and common snapshot/SED/input receipts
verified; no historical campaigns replayed. Uniform64: 262144 leaves,
207.914 s; adaptive 32/64: 131069 leaves, 171.306 s (1.214× speedup, 17.61%
elapsed reduction). Both share 8³ shielding, 486 actual threshold-aligned
groups and 64³ observer grids. All 33 intrinsic luminosities agree within
0.782%; known geometric coverage 99.996948% on both (same nuclear source
exclusion). All 99 directional profile power budgets close within 2.88e-15;
max normalized profile TV 0.593%, binned centroid shift 0.641 km/s and
binned dispersion difference 1.227%. Original workstation PV/moment audit
PASS; independent pixel-level arrays not included in compact receipt.
Representative figures confirm recovered jet regions for S XV z and Fe XXVI
Lyα1. Exact original hashes and compact numerical receipts frozen in
frozen-references/v0.6.9-M12.9.7 and separate private workstation bundle.
Uniform64 remains baseline; adaptive recommended for this bounded workload,
not proven native convergence. Si XIV/S XVI Lyα recovery dominated;
Fe XXVI Lyα ≈1.85% recovery. Previous v0.6.8 and M12.9.1–6 references
untouched; superwind identity limitation retained. No native-level
all-element RT, diffuse scattering coupling or absolute atomic validation
claimed. Public distribution qualification remains separate.

## v0.6.10 integrated RT freeze

Scoped direct-frequency ten-element shielding and full-33 adaptive/uniform post-processing are accepted. No global spatial convergence, complete atomic support, full native-scale self-consistent PIE, diffuse transport or resonant redistribution claim. Superwind prefixes are different radial extents. See the integrated RT guide.

## v0.6.11 / M12.11.8 scoped freeze

M12.11.1–7 retain their demonstrated scope. M12.11.7 reported workstation tests and actual controlled native 512–4096-leaf performance and restart gates pass; independent compact workstation receipt audit passed. Rank-local geometry/state and direct fixed-temperature PIE are established within those subdomains, not full global AGN shielding. Existing approximate atomic support, incomplete native emission convergence, diffuse radiation, resonant redistribution, thermal/hydro feedback and the superwind provenance limitation remain explicit. No prior campaigns repeated. Public build and rights clearance are separate.


## M12.13.1 private candidate

Opt-in coherent level populations and direct moving Voigt profiles. Local manufactured qualification only; external pinned CHIANTI selected-ion gate pending. No resonant redistribution, force, pumping, or radiation feedback. See [technical record](M12.13.1-Technical-Development-Record.md).

## v0.6.15 / M12.15.2 independent scientific scope review (2026-12-30)

The accepted evidence review retained 44 receipts and 50 checks, including
all previous nonpassing and deferred gates. This verifies the recorded
scopes, not complete atomic accuracy or a new production campaign.
Distinguish spherical direct RT, independent static diffuse slab columns,
and 3D direct rays with scoped fixed-temperature PIE. General 3D diffuse
PIE, time-dependent NEI integration, and hydro backreaction remain outside
the accepted capabilities. The second Superwind pair, larger native BHW
domains, incomplete atomic support and external XSTAR memory exception
remain explicitly bounded or deferred. Publication and final release
require maintainer approval; numerical acceptance is not a license review.

M12.15.3 adds reproducible manufactured examples and documents the physical
input requirements, scopes, units, and limitations. It does not alter the
accepted physics or expand these claims.
