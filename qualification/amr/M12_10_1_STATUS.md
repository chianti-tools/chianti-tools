# M12.10.1 status — 2026-12-25

- Baseline: exact private v0.6.9 M12.9.7 final source; historical manifests and frozen references unchanged.
- New geometry/observer/convergence code and driver; no previous atomic physics or RT kernel changed.
- Local 18 focused tests PASS on Python 3.12 and 3.13; two-rank MPI cyclic line gather PASS. Manufactured observer products and convergence comparisons PASS (one synthetic emissivity field reused under 33 identities; not actual CHIANTI physics).
- Actual BHW snapshot and CHIANTI workstation five-resolution comparison pending; no workstation runtime or physical convergence claims.
- See docs/sphinx/amr_emission_refinement_m12_10_1.md for commands, engineering limits, common source-mask difference and qualification scope.

## Scoped workstation acceptance — 2026-12-25

Maintainer accepted the demonstrated adaptive-reference scope. Original
full spatial convergence NOT_MET remains immutable. A64/U64 and A128/U128
meet every predeclared tolerance; U64/U128 does not. A128 147.015 s versus
U128 1006.720 s (6.85×). All 18 workstation tests and 495 directional
ledgers pass. See frozen-references/v0.6.10-M12.10.1/ACCEPTANCE.json and
exact original archive digest. No physical/native/asymptotic convergence
claim. M12.10.2 authorized on fixed A128 emission.
