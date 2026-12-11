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
Original numerical file is private pending redistribution review.
