# M12.12.3 — Velocity-dependent line synthesis, absorption, continuum and blending (v0.6.12)

**Accepted: 12/12 focused tests and physical workstation window gate PASS.**
M12.12.2 is accepted and frozen without rerunning M12.12.1/2. Its original
compact receipt is preserved with exact report and manifest identities.
The 12 workstation tests, 64/512 cell results (six directions each), 36
channels, zero missing volume in the qualified scope and maximum
relative energy closure 9.2172e-16 / 5.2398e-16 were independently
checked at report level. The original raw map hashes were audited on
the workstation; the compact receipt does not contain those raw maps.
The manifest matches the supplied candidate (1667 entries), not an
independent workstation source scan.

## Velocity-resolved sources and common paths

For fixed atom/ion identity with rest energy E0 and bulk velocity v, use
the first-order Doppler center E_c = E0(1 + v dot n / c), where n points
toward the observer, so positive projection blueshifts. The Gaussian
Doppler b is sqrt(2 k_B T/m + b_turb^2), with turbulent b a 1/e width,
not one-dimensional RMS (b_turb = sqrt(2) sigma_turb). The energy
standard deviation is E0 b/(sqrt(2)c). The integrated power in any
finite bin is the Gaussian CDF difference times the exclusive
M12.12.1 line power; no renormalization. Below/above-window tails and
known intrinsic power with unresolved placement are separate ledgers.
Unsupported velocity or width is not silently replaced by a static
profile. The nonrelativistic domain is |v|, b <= 0.01 c. The normalized
energy profile conserves the supplied angle-integrated energy; no
Doppler boosting or relativistic emissivity transformation is claimed.

Each emission line and independent continuum source is a separate
tracer on the *same* energy boundaries, direction, mesh and ordered
observer segments. Coefficients are repeated across tracers, not
summed repeatedly: every tracer sees the same total extinction.
The combined spectrum is the sum of the individually transported
tracers; this treats overlapping line emission and absorption without
serially applying overlapping emission profiles. The boundary spectrum
is inserted once, not once per line. Exact grid/direction identity is
validated by SpectralExtinction. Mechanism-separated energy ledgers
reuse the M12.12.2 formal integration. Unknown opacity retains its
conservative bound; strict completeness propagates independently.
Memory is bounded by a four-million cell/tracer/group entry cap and
existing projected subray/output budgets. No new native spectral march.

## Continuum and opacity

Free-free sources use the same pinned Sutherland Gaunt table and
nonrelativistic e-ion model as M12.12.1, integrated independently over
the actual energy groups (no grey band redistribution). Known partial
contributions remain partial. Charge is derived from the immutable
local population, T above 1e8 K is unavailable in this branch, and
no free-bound, two-photon, relativistic or other continuum is fabricated.

BB opacity uses explicit noninverted lower/upper populations, ion
density bounds, pinned transition identities and Voigt broadening.
The code validates duplicate transitions and resolves Gaussian cores
with a bounded refinement grid. Midpoint opacity is a group
approximation; saturated cores, Voigt wings, and within-bin emitted
profile/opacity covariance require further frequency-convergence
qualification. V95 BF is evaluated at threshold-aligned stationary
group nodes. In this milestone continuum BF/FF are stationary-frame
approximations; only line positions and widths use bulk velocity.
Scattering-out is not thermal absorption, BB removal has no resonant
redistribution, and no BB-induced population update is asserted.

Finite-window EW uses sum[(1 - I/I_cont) dE], or the corresponding
positive wavelength interval HC(1/E_lo - 1/E_hi). The continuum
control must be on exactly the same window, path/footprints and
observer direction; it excludes BB and line emissivity. Absorption
is positive, emission negative. Unavailable or zero continuum is
explicitly undefined; no extrapolated EW or tails.

## Scoped physical workstation pilot

Original legacy64 retained box has **no velocities**; use explicit static
control. Original native512 stage retains raw AthenaPK-derived
BlackHoleWeather member velocities in km/s, authenticated by the exact
stage receipt and shard SHA, row IDs and coordinates. No default
invented velocity or rescan. Explicit turbulent b defaults to zero;
no implicit use of uncertain subgrid dispersion.

Three finite windows, two signed x directions per model:
S II doublet (1.80–1.90 eV), O VIII 18.97 A (635–675 eV), and Fe K six
qualified selected Fe XXV/XXVI lines (6500–7100 eV). The O VIII window
includes a pinned positive ground-level CHIANTI transition with the
explicit all-ion ground-level population approximation; other windows
are BF only. Other discrete lines are not included; this is a selected
window pilot, not a complete 33-line observed spectrum. All 33 line
identities are checked in a manufactured independent-tracer regression.
There is no incident physical background in these runs; local FF is
the continuum control. Actual foreground/incident use is exercised in
manufactured tests. The physical driver authenticates both frozen
milestone identities, then uses retained intrinsic powers and local ionic
state without re-solving or rebuilding the accepted emissivity tables.
A partial physical result must be recorded as such, never promoted
silently to a complete qualification.

## Qualification

| Focused gate | Status |
|---|---|
| Exact Gaussian source bin/tail and thermal/turbulent b | PASS |
| Moving sign, line identity, all 33 distinct tracers | PASS |
| Common-path blending and boundary inserted once | PASS |
| Ordered emission, foreground and extinction partition | PASS |
| Explicit moving Voigt/Gaussian BB and ion-density bounds | PASS |
| Core-grid refinement, finite-window EW and selected fixture convergence | PASS |
| Unknown velocity/source/opacity and strict versus known support | PASS |
| Reintegrated constant-Gaunt fixture, temperature-cap support and hash | PASS |
| Native velocity stage provenance and tamper rejection; native window adapter with pinned BF, manufactured FF/BB and reference/native geometry parity | PASS |
| Actual legacy static and native velocity-dependent finite windows | PASS — workstation |

M12.12.4 remains separate: PPV/PV, analytic moments, angular/aperture
sampling, instrument response, independent spatial and frequency
convergence. No full native simulation, globally coupled diffuse PIE,
scattering redistribution, or modified thermal/ionic populations.

## Accepted workstation record

All 12 windows complete; 1668/1696 groups, zero tails/unresolved, maximum direct closure 7.446674216402627e-16 / 1.0907808363793659e-15. Frozen compact report and manifest identities in `frozen-references/v0.6.12-M12.12.3/`. Raw windows audited on workstation.
