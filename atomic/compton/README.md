# XSTAR Compton table (preserved, not yet evaluated)

Original `ionization/coheat.dat` from the supplied Athena++ superwind atomic
archive, copied byte-for-byte. The accompanying superwind.cpp reader
`ReadXstarComptonTable` reads six columns: one-based temperature index, one-based
photon energy index, theta=k_B T_e/(m_e c^2), inverse theta, epsilon=E/(m_e c^2),
and signed energy-exchange kernel. Both dimensionless axes span 1e-7 to 100;
101 nodes per axis and 10,201 records. The original table does not identify an
XSTAR release in its contents; the exact generating release is unverified.
The XSTAR source/routine and normalization will be audited in M12.5c.
M12.5a checks only grid structure and SHA-256 provenance, not physical kernel
accuracy, sign convention in a heating equation, scattering or extrapolation.
See XSTAR documentation https://heasarc.gsfc.nasa.gov/docs/software/xstar/xstar.html .
Original numerical file is restored; redistribution review remains pending.

## M12.5c evaluation

`rt.XstarComptonKernel` evaluates the original signed kernel on logarithmic
coordinates, interpolating values linearly (never log-interpolating signed
values). Its low-energy limit is `4*theta - epsilon`: positive means gas
cooling. With `W = integral 4*pi*J_E dE` in erg cm^-2 s^-1, the gas power is
`-n_e*sigma_T*sum(W*K)`. The normalization is supported by the supplied
superwind routines (source SHA-256
`ee98f2c6742b4a293188aad94f49a005f3ea2b909afcaa57667def97d34b8816`),
Thomson limit, and independent stationary-electron Klein-Nishina integration.
See the XSTAR Manual, Thermal Equilibrium:
https://heasarc.gsfc.nasa.gov/docs/software/xstar/docs/sphinx/xstardoc/docs/build/html/physics.html#thermal-equilibrium
(Ross 1979; Shestakov et al. 1988, JQSRT 40, 577, as cited there).
Exact generating XSTAR release and full executable parity remain unverified.

Strict bounds are the default. `outside="clip"` explicitly reproduces the
historical coordinate clipping, and the result reports the affected fraction
of incident energy. This is not a physical extrapolation. The complete
represented SED, not just its ionizing band, is relevant; a selected band
reports the excluded luminosity fraction. No photon redistribution, scattering
transport, or relativistic plasma equilibrium is asserted. The table is
unchanged (SHA-256
`899c3289e47a11e875caf41a44bb42e9685d1ed2ca78fc585c920520585949f2`)
and is restored for maintainer use. Do not redistribute until permission is established.

## Inventory preservation (D5e.5d)

Original numerical and source files, descriptions, and historical qualifications remain unchanged. This documentation update does not expand the data validity or resolve redistribution permissions.

## Direct-file SHA-256 inventory

```text
899c3289e47a11e875caf41a44bb42e9685d1ed2ca78fc585c920520585949f2  coheat.dat
```
