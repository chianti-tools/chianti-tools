# M12.10.2 — candidate (2026-12-25)

M12.10.1 scoped adaptive-reference freeze accepted by maintainer. Original
full spatial convergence NOT_MET unchanged. See frozen-references/v0.6.10-M12.10.1.

New independent adaptive shielding, optical/ionic neighbor indicators,
conservative lattice-traversal and axial sky-tile integration, shield-only
and endpoint-render driver, fixed-probe audit, serial/MPI/restart fixture.
18 new focused tests PASS in Python 3.12 and 3.13. New mixed-level H/He/O
fixture on restored data PASS on 1 and 2 ranks including restart and
independent center-ray parity. Actual BlackHoleWeather run and numerical
convergence pending. Original RT and atomic kernels unchanged.
Manufactured diagnostic writer and audit PASS_CONSERVATION/PASS for constant
opacity, and targeted clump fixture demonstrates reduced ray-column error
with fewer leaves than the full fine mesh. These are not actual BHW results.
Manufactured renderer smoke also PASS for analytically integrated cross-shield
sky tiles and velocity-energy ledgers. No actual CHIANTI emission on the
workstation snapshot was executed locally.

## Scoped workstation freeze (2026-12-25)

Maintainer accepted conservation/transmission scope; original adaptive-split gate NOT_MET preserved. See frozen-references/v0.6.10-M12.10.2/ACCEPTANCE.md.
