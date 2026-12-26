# M12.10.4 — Ten-element bound-free opacity and shielding feedback

Candidate, 2026-12-25. M12.10.3 accepted and frozen in its fixed A128/U8 scope. All four workstation conservation/spectral/emergent/integrated gates passed, including the 33-line audit. Earlier M12.10.1/2 scoped gates remain unchanged.

## Frozen M12.10.3 evidence

64/128/256/512/1024 requested groups produced 486/550/678/934/1446 actual groups; adaptive 559. Fine 512/1024 maximum photo stage L1 = 5.922e-5, local modeled heat volume L1 = 4.072e-5, angular absorbed photon spectral L1 about 0.7%, and maximum intrinsic/emergent luminosity difference = 1.193e-4 (O III 4363). Max velocity centroid and dispersion RMS 0.000426 and 0.000531 km/s. All 33 have matched moment support. Workstation spectral runs 1.26–3.40 s (excluding emission), full render endpoints separately. Actual BHW weak absorption does not qualify global thermal or volume absorption balance.

## Scientific scope and algorithm

Use exactly the ten priority elements H, He, C, N, O, Ne, Mg, Si, S, Fe (112 packed ionic stages). All stages contribute according to abundances and fractions, including bare nuclei with physically zero bound-free cross section. No opacity floor and no omission of metal ions. All cross sections are the existing restored Verner subshell data and existing Auger branching (explicit missing-shell single-ionization approximation).

For every group midpoint, local bound-free opacity is the sum of nH times abundance per H times ionic fraction times ion cross section. Direct long-characteristic optical depth is the path integral, evaluated from exact segment lengths and cell states. Positive additive element optical depths sum to the full optical depth. Both photon and energy moments use the same attenuation exp(-tau); absorption uses -expm1(-tau). No proportional species-absorbed energy attribution is asserted: the species ledger is optical depth, and a separate metal removal counterfactual evaluates the difference in absorbed fractions with unchanged ionic populations.

Keep the accepted A128 emission geometry, U8 shielding (512 cells), PG1211 SED and g512 spectral grid (934 groups). At the same hydro temperature and density as the M12.10.3 control:
1. Reuse the archived H/He/O center field; solve a one-way all-element state using its actual attenuated radiation.
2. Evaluate fixed-state all-element absorption and independent probe/boundary ray optical depths.
3. Iterate all ten ionic charge chains with the previous AMR direct-source solver (damped fixed point) and electron charge closure until final-state residual and fractional iteration change <= 1e-7, or fail after 512 iterations.
4. Audit 4096 interior and 48 boundary probes, all center rays, element/charge conservation, and photon/energy closure. Compare control/fixed, control/coupled, fixed/coupled using the exact same energy edges.
5. Render full-33 once from the converged all-element shielding and line-center opacity, retaining existing one-way warm emitter and residual CIE. Compare old g512 products without requiring small changes from adding physical opacity.

Rate policy: H/He/O retains exact previous temperature-specific extended rates. Metals reuse frozen 801-node table in its domain. Outside this domain, use explicitly counted approximate endpoint **coefficients** (not endpoint temperature or populations); complete D5e6e chains use previous DI/RR/HDR bridge above 1e8 K and D5e6e continuation above seam, capped at the previous limit. Incomplete chains (e.g. Fe when missing links) retain endpoint coefficients, not invented rates. Report per-element counts of table/endpoint/analytical/capped/bridge. No claim of qualified hot relativistic total rates. Primary-only branch preparation intentionally avoids FS10 deposition grids so exact g512 spectral edges remain matched. No secondaries, CX, diffuse field, thermal update, bound-bound, scattering or force changes. Full native self-consistent PIE is a v0.6.11 objective.

## Qualification

11 focused tests PASS on Python 3.12 and 3.13. Manufactured metal-enhanced thick fixture with actual restored Verner/Auger and numerical positive electron-rate stress coefficients (not astrophysical metal-rate validation) PASS serial and MPI2. 205 iterations, maximum optical depth 305.29, max metal contribution 37.60, chemical relative error 2.22e-15, electron-charge error 4.65e-16, per-ray moment closure 1.11e-16, residual 4.98e-8. Outputs of both ranks checked against serial. Actual BHW feedback and full-33 sensitivity pending.

Workstation gate: complete state/element inventories, chemical and charge relative error <= 2e-10, stationarity and iterate change <= 1e-7, per-ray moment closure <= 2e-12, independent center optical depth consistency <= 2e-10, conserved full-33 product ledgers. Differences from H/He/O are reported as new-model sensitivity, not convergence failure; no arbitrary cap on physical metal effect. The compact archive cannot independently recompute full maps/columns, so full local diagnostics and prior checkpoint must be retained.
