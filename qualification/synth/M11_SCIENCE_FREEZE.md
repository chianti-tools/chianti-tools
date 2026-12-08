# M11 scientific freeze — accepted (v0.5.10)

M10 uniform-grid v0.4.10 and M11.1–M11.10 through v0.5.9 remain accepted within their respective documented scopes. M11.11 is **accepted**. **ACCEPTED — 121/121 workstation scientific gates passed; 614 passed, 8 skipped, zero failures (19.11 s).** The actual full closure took 2007.676 s with peak RSS 545.004 MiB. Fresh CIE cell and map L1 errors are zero for all five lines. All six FITS/WCS products pass. Original artifacts and checksums are retained in `evidence_m11_11/workstation/` (private local evidence; not in public distributions). Cross-platform distribution qualification is separate from scientific acceptance. `M11_11_STATUS.md` gives reproducible workstation commands. Local `PASS_FIXTURE` or real `PASS_REPLAY_ONLY` is not a substitute for full closure.

## Scientific invariants

- Native non-overlapping leaf cells and actual cell volumes. No parent/child double counting, uniform finest-resolution reconstruction or artificial normalization of lost power.
- Explicit composition and temperature bounds; unsupported and excluded line power unknown. Original thermodynamic fields are unchanged. Sink selection remains cell-center based.
- Five qualified vacuum-wavelength CEL transitions and their atomic file hashes; same CIE model and population cache as v0.5.7. Actual M11.8 map and M11.10 kinematic reference NPZ identities pinned; fresh replay independently reads the original rows and compares cell-level status, model temperature, native identities, emissivities and map/phase totals.
- Nested spatial and velocity bins, separate spatial/spectral/instrument losses, continuous versus bin-center moments, bulk versus thermal velocity width. Infinite-velocity-window moments are not assumed to equal finite-window moments.
- Python remains scientific reference; native C++/OpenMP implementation unchanged. No speed gate. Record real measurements rather than extrapolating synthetic timings.
- Preserve source arrays, evidence, original archives, atomic provenance, and optional FITS UTF-8 JSON provenance. A hash detects content changes; it is not an authentication signature.

## Limitations

The real qualification is for the supplied BHW snapshot and accepted M10 reference simulations, not all possible AMR hierarchies, all CHIANTI ions, or an entire time series. The selected CIE model does not establish the physical validity of equilibrium for rapidly cooling or photoionized gas. No relativistic radiation, absorption, scattering, external radiative transfer, subgrid turbulence, calibrated instruments, photoionization balance, NEI evolution, MPI/GPU, or billion-cell benchmark is implied. Actual atomic data and original large snapshot/store are not distributed here. The accepted scientific scope is frozen; the M12 PIE and M13 NEI series remain future work. Release-maintenance edits to documentation, qualification tooling and packaging do not alter the qualified scientific kernels.
