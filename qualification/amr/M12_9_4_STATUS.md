# M12.9.4 — scoped local PASS, workstation pending

M12.9.3 accepted on Python 3.15.3: 21 focused tests; serial, MPI2 and MPI4
cross-rank restart result NPZ arrays are exactly equal; coupled 54 iterations
and reaction residual 6.740e-11. Four-rank shielding 30/36 cross-owner rays,
exact serial parity. Actual CHIANTI provider smoke PASS. Every reported source
hash matches M12.9.3 candidate. Archive and file hashes in frozen acceptance.

M12.9.4 local qualification: 23 focused tests; volume error 2.22e-16,
optically thin profile relative max error 1.21e-11, directional energy
closure 2.19e-16, response energy closure 1.11e-16. Manufactured adaptive
fixture attenuated line/intrinsic power ratio 0.2750325180712519. Real
packaged Verner continuum opacity and M12.9.2 line opacity integration pass;
actual external CHIANTI CEL/free-free emission smoke NOT_REQUESTED locally.
No new atomic-physics campaign, no modification to accepted scientific kernels.

Scope: bounded serial axial finite-pixel observer transfer, fixed ionic
populations, pure absorption, supplied intrinsic powers, energy-group output,
foreground, isolated-line PV and finite-window bin-center moments. Separate
support masks and lower bounds. No exact photon-emission moment closure,
global volume deposition, arbitrary-inclination image quadrature, diffuse
feedback, scattering or production adaptive rendering qualification. Free-bound
and fluorescence inputs are explicit supplied coefficients, not newly
implemented generators. M12.9.5 remains planned pending workstation review.
