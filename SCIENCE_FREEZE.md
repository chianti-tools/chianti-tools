# Scientific scope

See [scientific scope](docs/scientific_scope.md) and [development history](docs/development_history.md). The private numerical baseline is preserved separately; a public release does not constitute broader physical or distribution qualification.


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

## M12.10.9 / v0.6.10

Scoped integrated scientific acceptance, 110 focused release tests PASS locally. See docs/M12.10.9-Technical-Development-Record.md. No global spatial/angular convergence or native-scale PIE, diffuse radiation, or resonant redistribution acceptance. Preserve all historical evidence; workstation documentation/build confirmation pending.

Documentation-only closeout: M12.9/M12.10 mathematical methods, public/private qualification boundary and roadmap through v0.6.15. Scientific runtime/data and frozen references are unchanged.

## v0.6.11 / M12.11.8 scoped freeze

M12.11.1–7 retain their demonstrated scope. M12.11.7 reported workstation tests and actual controlled native 512–4096-leaf performance and restart gates pass; independent compact workstation receipt audit passed. Rank-local geometry/state and direct fixed-temperature PIE are established within those subdomains, not full global AGN shielding. Existing approximate atomic support, incomplete native emission convergence, diffuse radiation, resonant redistribution, thermal/hydro feedback and the superwind provenance limitation remain explicit. No prior campaigns repeated. Public build and rights clearance are separate.

## v0.6.12 / M12.12.1 candidate

The final v0.6.11 baseline is immutable. Local focused and archived 33-line accounting gates pass; physical intrinsic-source reevaluation is pending. See docs/M12.12.1-Technical-Development-Record.md. No new scientific freeze or observer transfer is claimed.


## M12.12.1 scoped intrinsic-emission freeze (v0.6.12, 2026-12-27)

Accepted compact workstation evidence: seven focused tests, legacy64 exact
33-line power/path/volume regression, native512 physical source terms and
512 independent mass rows. Source manifest matches the 1,647-file Zenodo
candidate. Raw NPZ output not included in compact evidence, but pinned hashes
are retained for read-only replay. No prior numerical campaign rerun.
M12.12.2 adds local manufactured observer gates; physical observer acceptance
is pending. No global 3D radiation field, resonant redistribution or thermal
balance is asserted.

## M12.12.2 scoped direct observer freeze (v0.6.12, 2026-12-27)

Accepted 12 focused workstation tests, 64/512 physical six-direction observer runs and audited direct ledgers. Exact compact report and candidate manifest identities frozen under frozen-references/v0.6.12-M12.12.2. Raw maps remain on the workstation. M12.12.3 local moving spectral candidate passes focused fixtures; physical windows pending, with no prior campaign repeated.

## M12.12.3 scoped velocity-resolved window freeze (v0.6.12, 2026-12-27)

Accepted 12 focused tests and 12 selected physical windows, original frozen source identities, all 1685 candidate entries, zero reported intrinsic tails/unresolved, direct closure 7.45e-16 / 1.09e-15. Exact compact evidence stored under frozen-references/v0.6.12-M12.12.3; original raw NPZ files audited on workstation. M12.12.4 new local product gates pass, physical product gate pending.

## M12.12.4 scoped observer-product freeze (v0.6.12, 2026-12-27)


**Accepted and frozen.** Original physical 64/512-cell reports and angular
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

## M12.12.5 manufactured diffuse source candidate (2026-12-28)

M12.12.4 remains frozen. Ten focused tests and five manufactured checks pass locally. The optional six-axis finite elastic-source expansion keeps true absorption, escaping and pending power separate. Workstation manufactured checks pending; no change to direct observer/PIE pathways or global diffuse qualification.
