# M12.9.5 — scoped local PASS, workstation pending

M12.9.4 accepted on workstation Python 3.15.3; 23 tests, actual CHIANTI CEL
and free-free integration PASS, all report source and output hashes verified,
independent archived energy ledger closure 2.751e-16 and local–workstation
NPZ parity (rtol 3e-12). Exact uploaded archive and acceptance receipt retained.

M12.9.5 new focused local PASS: 22 tests. The actual PG1211 SED and accepted
Verner continuum through manufactured static H plasma with Thomson scattering
closes energy at 8.507e-13 relative and local momentum at 3.636e-16 relative;
manufactured damped resonance closes energy at 1.234e-15 and momentum at
2.132e-16. Two-stream 64-layer transmission error 5.665e-5 absolute;
32-ordinate angular absorption integral error 2.260e-4 absolute. Both
are documented numerical resolution errors, not machine precision scientific
equivalence. Actual external CHIANTI Ly-alpha Voigt smoke NOT_REQUESTED
locally; required for workstation review. No old atomic-physics campaigns
rerun; only new transfer integration tests.

Scope: AMR direct beam (first-interaction pure absorption / zero first moment
scattering force); static infinite plane-parallel multiple-scattering column
with unpolarized elastic phase functions, same-group energy transfer,
supplied line damping/albedo and isotropic local emissivity. Thomson validity
gate; no automatic ionization or thermal updates. No 3D diffuse transfer,
Compton/recoil or thermal/resonance frequency redistribution, polarization,
moving scattering or production line driving. M12.9.6 applications must
use only explicitly qualified pathways; global diffuse coupling remains open.
