# M12.10.3 — Frequency-group refinement and spectral convergence

**v0.6.10 candidate, 2026-12-25.** M12.10.2 is accepted in its demonstrated scope by the maintainer. Its original adaptive-split gate remains NOT_MET: both adaptive configurations retained 512 leaves. The actual U8 reference report and checksums are frozen. No prior campaign is repeated.

## Numerical design

Hold fixed A32/64/128 emission (131,069 leaves, maps at Uniform64) and Uniform8 shielding (512 leaves). The 64-group run reuses the frozen U8 state. Other grids independently solve fixed-temperature H/He/O PIE with existing direct attenuation and branch kernels. The all-element warm emitter consumes the local attenuated field one-way. All-element opacity feedback is M12.10.4, not this milestone.

The logarithmic PG1211 grids cover 13.6–13,600 eV. Retain full warm-layout subshell thresholds, H/He/O FS10 boundaries and all baseline edges.

| Requested | Actual |
|---:|---:|
| 64 | 486 |
| 128 | 550 |
| 256 | 678 |
| 512 | 934 |
| 1024 | 1446 |

Adaptive refinement inserts represented SED knots, then bisects intervals geometrically using 64 fixed interior pilot probes, 48 boundary directions and zero-column control. The indicator is the maximum normalized coarse-versus-two-half difference of transmitted/absorbed photon/energy contributions, ionic photoionization and primary electron kinetic excess rates. Normalize by each channel total, not tiny per-bin values. Choose largest indicators above tolerance, subject to added-group budget. Budget/tolerance stopping is reported, not a global accuracy guarantee.

For each group, exact integrals of the declared SED interpolant give Qg = integral L_E/(E eV_erg) dE and Lg = integral L_E dE. Existing midpoint opacity gives tau_g = sum_i N_i sigma_i(midpoint). Transmission and absorption are Qg exp(-tau_g) and Qg[-expm1(-tau_g)], with the same identity for Lg. Primary excess rates use shell thresholds and integrated photon and energy moments. Local FS10 modeled heat is bounded by primary kinetic power. This is not a global deposited-energy ledger, thermal equilibrium or applied secondary feedback.

The auditor reintegrates the same SED over the union of each pair of energy grids; attenuation is constant within each original interval. Report source-normalized transmitted spectral L1, maximum ray error, absorption-relative L1, absorbed fraction and closure. Also compare final local photo/adjacent/jump and primary excess rates stage-by-stage, modeled heat and primary power by volume, and H/He/O fractions. Exact-zero channels are recorded separately. Small absolute transmission error can coexist with large relative absorbed error.

## Predeclared workstation gates

- Source and per-ray photon/energy closure; center-ray consistency; coupled residual <= 1e-7.
- Pairwise comparisons 256/512, 512/1024 and adaptive/1024: transmitted spectral L1 and worst ray <= 1% of incident, absorption-relative L1 <= 5%, rate channel and volume heat/primary-power L1 <= 3%, stage mean fraction absolute error <= 0.01; adaptive must perform real splits.
- Full-33 emission render pair 512/1024: intrinsic and directional emergent luminosity differences <= 5%; profile TV <= 2%; voxel, LOS and PV TV <= 5%; coverage difference and volume L1 <= 0.001; shared-support velocity centroid and dispersion RMS <= 20 km/s in all axes.
- Numerical conservation, bounded spectral and emergent convergence status reported separately. If configurations are omitted or a gate is not met, do not claim acceptance. Do not relax limits post hoc.

## Local qualification

14 new tests PASS under Python 3.12 and 3.13. Independent 16-point Gauss–Legendre integration of restored H/He/O Verner kernels over 2048 log intervals plus exact thresholds and SED knots for three fixed ionic columns from 1e17 to 1e21 cm^-2 H I; shaped SED with sharp feature. Coarse 140, fixed fine 639, adaptive 207 groups. Adaptive improves all five aggregate quadrature errors in tighter-budget fixture; smaller budgets need not improve all signed integrals. Serial and two-rank local FS10 parity PASS. Actual PG1211 threshold counts checked. Manufactured fixed-column results, not coupled actual BHW convergence.

## Workstation

See companion M12_10_3_WORKSTATION.md. Keep full prior A128 and U8 directories; compact review is not a restart checkpoint. New outputs independent. No Uniform128 emission sweep or prior qualification replay.
