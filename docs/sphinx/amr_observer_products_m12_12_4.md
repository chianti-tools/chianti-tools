# M12.12.4 — PPV/PV, analytic moments, spectra, angular/aperture sampling and conservative response

**v0.6.12 scoped freeze: 13/13 focused tests, 3/3 centroid regression tests, both physical runs and corrected workstation audit PASS.**

M12.12.3 is accepted and frozen. The original workstation compact receipt,
manifest and two report byte identities are preserved under
`frozen-references/v0.6.12-M12.12.3/`. All 1,685 source entries matched.
Twelve selected physical windows were complete (1,668/1,696 groups in
legacy64/native512), with maximum direct energy closure 7.45e-16/1.09e-15
and zero reported unresolved or outside-window line power. The compact
reports were independently checked; raw NPZ products were checked on the
workstation. No M12.12.1, M12.12.2 or M12.12.3 qualification is rerun.

## Product convention

Reuse the fixed-state, direction-dependent spectral sources and exact
ordered observer segments from M12.12.3. The two sky dimensions are
vertical, horizontal in ascending transverse Cartesian axes; the third
axis of a single line product is recession velocity in km/s:

$$
v_{\rm rec}=c(1-E/E_0).
$$

Positive recession velocity redshifts. Values are bin- and pixel-integrated
directional energy (erg/s/sr), not surface brightness or isotropic
luminosity. Reverse the energy bins for each identified line to retain
ascending velocity. A PPV is the **individual local emission tracer**,
not continuum-subtracted blended flux or resonant redistribution. PV
cuts are exact integrated spatial marginals (not per-width densities).
The field-integrated profile equals either PV marginal, and its velocity
integral equals the spatial moment-0 sum. Continuum and the boundary
source are combined exactly once for energy spectra; optional far-field
flux is directional power divided by distance squared. Unknown spectra
retain the nonnegative known lower contribution and an independent
completeness mask, not imputed zero or renormalized profiles.

## Analytic and grouped moments

For each line and exact clipped axial pixel, let P_i be the accepted
angle-integrated local power in the pixel divided by 4pi, u_i the
recession velocity, and sigma_i=b_i/sqrt(2). Accumulate additive intrinsic
moments separately:

$$
L=\sum_i P_i,\quad M=\sum_i P_i u_i,\quad
Q=\sum_i P_i u_i^2,\quad S=\sum_i P_i\sigma_i^2.
$$

The full intrinsic centroid is M/L and the full dispersion is the
square root of (Q+S)/L - (M/L)^2 (computed locally with a stable
centered variance). A complete zero-power centroid/dispersion is
undefined. Full moments are not the moments after attenuation.
The Gaussian integral in each finite selected energy bin, the two
out-of-window tails, and known unresolved power remain separate,
with full power conservation. Validate the supplied velocity, thermal
width and rest-line identities against the actual grouped source, not
merely total power.

For attenuated finite grouped PPV, compute moments of the explicitly
piecewise-uniform distribution within each velocity channel: first
moment uses bin center, second includes width squared / 12. The model
is not an exact sub-bin reconstruction and cannot extrapolate
unobserved spectral tails. Full intrinsic analytic versus grouped
intrinsic moment parity is tested in broad windows with zero
representable tails; differences in centroid and standard deviation
are bounded by the maximum velocity bin width. For partial support
centroid and dispersion are undefined, not lower bounds.

## Independent spatial, frequency and directional sampling

* Axial observer footprints: exact clipped subrays, no pre-averaging
  of opacity. Compare 2x2 and 4x4 at the SAME energy boundaries, sum
  the fine pixels into the coarse pixels. Compare a rectangular
  aperture aligned with a subset of the 4x4 grid against a separately
  retraced exact clipped aperture. Fractional pixel overlap on
  post-processed maps assumes uniform brightness in each pixel; use
  retracing for exact non-aligned pre-response apertures.
* Frequency: fix the 4x4 observer grid, insert midpoints in the base
  threshold- and BB-core-aligned grid, recompute source and extinction,
  and conservatively regroup to precisely the original boundaries.
  Measure component-wise relative L1 spectral error both on the field-integrated spectrum and on the entire spatial/spectral cube
  sum(abs(fine_regrouped-coarse))/sum(abs(coarse)), with zero/zero
  defined as zero. Tolerance 0.5% for the scoped pair; a larger
  difference reports PARTIAL rather than adjusting the tolerance.
  Pair agreement is not global frequency convergence.
* Angular: six axial directions (equal 4pi/6 solid-angle weights) are
  explicit coarse quadrature diagnostics. Two antipodal oblique
  directions +/- (1,2,3)/sqrt(14) use centered orthographic projected
  bounds, ordered rays, and bounded 2x/4x subpixel midpoint quadrature
  on a 4x4 map. Keep the actual sampled volume, signed volume error,
  directional powers and change under footprint refinement; no
  volume rescaling. Oblique estimates are not added to the six
  directions with ad-hoc weights. Report weighted luminosity estimate,
  directional min/max and angular completeness; no demonstrated
  angular convergence of the physical integral.

## Conservative idealized response

Use nonnegative Gaussian bin-transfer probabilities integrated over a
uniform input bin. Zero width uses exact overlap. Apply energy LSF,
horizontal PSF, then vertical PSF to pixel/bin-integrated powers; no
periodic wrapping or renormalization. The two low/high energy losses
are computed first, then horizontal losses from retained energy, then
vertical losses from retained energy AND horizontal field. These
losses are disjoint, so retained + all six side losses equals original
power independently for each component. Retain strict mask propagation
through any numerically positive transfer coefficient. The final
rectangular aperture is measured after response; its complement is
separate from off-grid losses. This is idealized energy redistribution,
not a calibrated effective area, photon response or Poisson count
model. Physical pilot uses PSF sigma 0.3 fine pixel width and LSF sigma
one base energy group width, not an instrument-specific choice.

## Focused qualification

| Gate | Status |
|---|---|
| PPV/PV identity, marginals, moments and absolute flux conventions | PASS |
| Exact full intrinsic moments, finite-window tails, mismatched velocity rejection | PASS |
| Thin intrinsic grouped moment convergence | PASS |
| Strict unknown support and zero-power moment semantics | PASS |
| Axial nested maps, retraced aperture parity | PASS |
| Nonuniform rebin, response disjoint losses, aperture and mask checks | PASS |
| Oblique finite footprint refinement without renormalization | PASS |
| Angular weights and incomplete sample handling | PASS |
| Native/reference axial and oblique product parity | PASS |
| Native manufactured window integration with pinned BF and synthetic Gaunt table; independent manufactured raw-product audit | PASS |
| Actual legacy64 and native512 three-window products with separate spatial/frequency checks, O VIII angular diagnostics | PASS workstation |

Physical workstation uses the original authenticated intrinsic and
native velocity stage. Legacy64 is explicit static control. Selected
S II doublet, O VIII and Fe K windows retain the same fixed-state
model and O VIII ground-level BB approximation as M12.12.3. Both
input identities and old original-line powers are checked. One +x view
per window gets full PPV, 2x2/4x4 spatial refinement, independent
nested frequency pair, response and aperture. O VIII adds six axial
and two oblique direction diagnostics. All raw output files remain
on workstation; a new audit verifies raw hashes and independently
recomputes marginals, moments, grouped convergence and response
ledgers. The compact review contains source scan, test log, physical
reports and angular JSON, not raw arrays.

This adds new observables, not a new ionization/thermal solution, native
spectral march, all-line physical opacity, diffuse scattering or
broadband angular/frequency convergence. M12.12.5 remains bounded
manufactured diffuse/source-term feasibility; M12.12.6 is scalability
and scoped release.

## Final workstation acceptance


**Accepted and frozen (2026-12-27).** Original physical 64/512-cell reports and angular
receipts are byte-identical in both submissions. Original source scan
1,704 entries and corrected 1,706-entry manifest match. Thirteen focused
tests, three centroid regression tests and the corrected independent
raw-product workstation audit PASS.

The correction uses abs(sum(P v)/sum(P) - stored centroid) <= 2e-12
times sum(P abs(v))/sum(P); zero-power centroids remain undefined.
Power, dispersion, spatial, frequency, and response gates are unchanged.
No physical runs were repeated. Both compact receipts are preserved,
including the initial audit failure for provenance.

| Metric | legacy64 | strong8 |
|---|---:|---:|
| Cells | 64 | 512 |
| Windows | 3 | 3 |
| Max relative spatial L1 | 2.6133357664e-17 | 1.0161838549e-16 |
| Max relative frequency L1 | 5.9427714225e-06 | 2.6348857375e-05 |
| Max audited response closure | 4.2024428612e-16 | 4.9842921600e-16 |
| Max scaled centroid difference | 1.9121457054e-16 | 1.0248785184e-15 |

Actual raw NPZ files are retained on workstation, not this compact receipt.
Six axial directions and two antipodal oblique directions are diagnostic
sampling only, not a demonstrated converged angular quadrature. The
instrument operator is idealized. No new local PIE, diffuse feedback or
resonant redistribution claims are made.
