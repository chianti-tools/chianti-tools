# M12.9.7 — integrated bounded workstation accepted
Status: **ACCEPTED_SCOPED** — actual Uniform64 and adaptive workstation qualification PASS, six focused tests PASS.
- M12.9.6 actual BHW8 and superwind32 accepted within reported scope; exact superwind uploaded-benchmark snapshot parity unresolved (see scoped freeze).
- M12.9.7 uses qualified/restored components, no new atomic development or repeated earlier scientific qualification.
- Uniform64 and adaptive 32/64 emission meshes, fixed hydro phase moments, adaptive default cap 131072 leaves.
- Separate coupled H/He/O shielding mesh side 8 (default), full ten-element one-way branch-only warm PIE, restored residual CIE and approximate emission recovery, existing 33 line identifiers and coefficients. Observer H/He/O continuum line-center absorption, no resonance scattering/feedback; no native-scale transfer or claim of full-resolution all-element convergence.
- Local focused conservation/kinematic and plotting fixtures; real raw BHW snapshot and CHIANTI not available here. Workstation full integration and timings have been reviewed from archived compact artifacts.
- Acceptance uses numerical output checks and descriptive reference comparisons, not equality to the older native-hot, optically-thin calculation.

Local evidence: six focused tests PASS; actual restored Verner/Auger threshold-aligned grouping (486 groups, 144 upward jumps) and coupled coarse shielding/full-layout contraction with manufactured electron coefficients PASS (coarse residual 3.4006054e-08, full-layout charge error 7.35689e-13). The isolated legacy-only rate provider cannot replace the restored workstation 801-node full-layout input (missing recombination links); no such substitution is made in the application. Synthetic adaptive S XV z map/PPV smoke and independent persisted-output checks PASS, not an actual BHW emission calculation.


## M12.9.7 workstation acceptance and v0.6.9 scoped integrated freeze (2026-12-25)

**ACCEPTED — bounded full-33 BHW integration.** Workstation audit PASS, six
focused tests PASS; two source hashes and common snapshot/SED/input receipts
verified; no historical campaigns replayed. Uniform64: 262144 leaves,
207.914 s; adaptive 32/64: 131069 leaves, 171.306 s (1.214× speedup, 17.61%
elapsed reduction). Both share 8³ shielding, 486 actual threshold-aligned
groups and 64³ observer grids. All 33 intrinsic luminosities agree within
0.782%; known geometric coverage 99.996948% on both (same nuclear source
exclusion). All 99 directional profile power budgets close within 2.88e-15;
max normalized profile TV 0.593%, binned centroid shift 0.641 km/s and
binned dispersion difference 1.227%. Original workstation PV/moment audit
PASS; independent pixel-level arrays not included in compact receipt.
Representative figures confirm recovered jet regions for S XV z and Fe XXVI
Lyα1. Exact original hashes and compact numerical receipts frozen in
frozen-references/v0.6.9-M12.9.7 and separate private workstation bundle.
Uniform64 remains baseline; adaptive recommended for this bounded workload,
not proven native convergence. Si XIV/S XVI Lyα recovery dominated;
Fe XXVI Lyα ≈1.85% recovery. Previous v0.6.8 and M12.9.1–6 references
untouched; superwind identity limitation retained. No native-level
all-element RT, diffuse scattering coupling or absolute atomic validation
claimed. Public distribution qualification remains separate.
