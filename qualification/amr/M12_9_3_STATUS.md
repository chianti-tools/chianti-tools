# M12.9.3 — scoped local qualification candidate

M12.9.2 accepted on workstation (Python 3.15.3, 30 focused tests, actual
CHIANTI H I Ly-alpha, six recorded source hashes, photon/energy archived
NPZ closure). Its exact workstation archive is preserved separately.

M12.9.3 accepted locally only in the following scope:
- 21 focused integration tests; actual legacy H/He/O electron rates,
  Verner, Auger, FS10 and CHXDAT, with declared historical/missing-fit
  approximation policies and manufactured plasma; no previous campaign
  was repeated.
- 1/2/4 ranks on Open MPI 5.0.7 and existing OpenMP radial ABI; 54
  coupled iterations, max fraction change 8.113e-8 and normalized
  reaction residual 6.740e-11. Per-ray energy/photon errors 2.22e-16;
  weighted six-direction escape errors 3.33e-16.
- MPI2 uninterrupted and MPI4 restarted from serial after 3 iterations:
  recorded fields, fractions, history and angular escape match exactly.
  Initial batch-wide nonlinear feedback grouping caused rank differences;
  fixed by solving secondary/CX cell-local, and reran the focused gates.
- 36-cell cross-owner shielding: 30/36 rays cross owner boundaries,
  exact serial/MPI4 fractions, optical depths and photon flux.
- Radial front refinement 16/32/64 cells: maximum fraction errors
  0.02165/0.005401/0.001386, final relative half-ionization front
  displacement 8.084e-4 versus accepted spherical shell solver.
- Frequency refinement 16/64/256 vs 1024 nominal groups:
  maximum H fraction errors 6.243e-4/3.843e-5/2.259e-6.
- Actual PG1211 input and exported legacy rate-table CLI smoke passed.
- Local Python 3.13.5; workstation Python 3.15 and optional real CHIANTI
  electron-provider smoke pending. No production BHW snapshot run.
- Explicit limitations: center-ray approximation, not a globally
  photon-conservative volume deposition scheme; replicated mesh/state
  and final spectra, no domain-decomposed distributed tree/scaling.
  Angular quadrature has six manufactured directions only. Hydro
  temperatures are fixed; thermal roots, diffuse field, scattering
  and emergent emissivity coupling are not implemented here.

See the documentation and driver for exact commands. No public release
or final scientific freeze claimed.
