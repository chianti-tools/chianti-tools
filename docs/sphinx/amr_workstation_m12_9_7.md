# M12.9.7 bounded BlackHoleWeather full-33 application

This bounded integration is scientifically accepted and frozen on actual workstation evidence. The accepted v0.6.8 full-33 reference and M12.9.1–6 source-scoped evidence remain immutable.

## Workstation scope and algorithm

Stream the original native snapshot once into 64³ Cartesian bins with disjoint cold (<10⁴ K), warm (10⁴–10⁸ K), and hot (>10⁸ K) extensive volume, mass, mass-temperature and momentum. Recover phase temperatures and velocities from the conserved moments. For adaptive emission, begin with 32³ cells and split source-intersecting cells first, then mixed-phase/high octant mass contrast cells up to a requested leaf budget (default 131072; actual leaf count is a multiple of seven above the base 32768). Finest adaptive leaves are 64³ scale; this is not native-level refinement. Uniform and adaptive observer grids both use 64³, with conservative volume/area redistribution. Both use the same shielding mesh, not independently refined shielding.

The default 8³ shielding mesh uses the M12.9.6 extended H/He/O coupled direct PIE solving at original coarse hydro temperature; 64 requested photon groups plus aligned thresholds, not 64 actual groups. At emission leaf center, use the containing coarse-cell optical depth as an approximation, with geometric dilution at the actual leaf center. Warm phase full-layout branch-only fixed-temperature equilibrium uses the original 801-node rate table and Auger transition kernels, without CX or FS10 secondary feedback. Cold/hot phases use the accepted D5e6e/f residual CIE integration (including documented endpoint approximations). Reuse all 33 existing line coefficients, source-domain recovery, and nearest-node fallbacks only for missing line support. Exclude source-intersecting emission leaves, preserve missing support and distinguish calculated zero, and never fill unknown data with fabricated zeros. High-density or source exclusions can still leave gray/partial coverage. No temperature clipping is applied to hydro states.

For an observer at the positive coordinate axis, each emitter uses a piecewise constant coarse H/He/O bound-free coefficient at the line center. The slab attenuation factor is exp(-tau_fore)*(1-exp(-tau_cell))/tau_cell, with exact unit limit at zero optical depth. This is not Doppler-dependent line opacity or diffuse/resonant scattering. Intrinsic slices and emergent LOS maps therefore measure different quantities; report intrinsic and directional isotropic-equivalent power. The PPV bins integrate Gaussian thermal broadening at fixed temperatures, with exact tails, analytic moments, and explicitly unprofiled kinematic power above 0.05c. PPV velocities use recession convention (-velocity along +axis). Unprofiled power remains in the projected intensity and selected-line spectrum, not kinematic moments.

## Workstation commands

Use previously generated full-33 direct inputs (bhw-uniform64-full33-inputs), original snapshot, restored atomic and CHIANTI roots and ordinary radial RT library. No old H4 input regeneration needed. Set single-thread BLAS/OpenMP and PYTHONPATH as before. Use separate fresh output directories. First run compact PPV (PV, moments, profiles and tails without large full cubes), then optionally rerun without --compact-ppv for sparse thermal cubes. Measured end-to-end workstation times are 207.914 s (Uniform64) and 171.306 s (adaptive). 8³ vs 64³ shielding reduces coupled target count by 512, not a claimed total runtime speedup.

    make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
    python -m pytest -v tests/test_m12_9_7.py
    SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
    INPUTS="$PWD/bhw-uniform64-full33-inputs"
    LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
    REF="$PWD/bhw-uniform64-full33-mpi8-integrated/extended_selected_line_spectrum.csv"
    COMMON=(--snapshot "$SNAP" --inputs "$INPUTS" --atomic-root "$PWD/atomic" --chianti-root "$PWD/chianti" --library "$LIB" --shield-side 8 --groups 64 --compact-ppv --formats png pdf)
    mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_9_7.py "${COMMON[@]}" --geometry uniform --reference-spectrum "$REF" --out-dir m12_9_7-bhw64-uniform
    mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_9_7.py "${COMMON[@]}" --geometry adaptive --max-leaves 131072 --reference-spectrum m12_9_7-bhw64-uniform/selected_line_spectrum.csv --out-dir m12_9_7-bhw64-adaptive
    python qualification/amr/qualify_m12_9_7.py --uniform m12_9_7-bhw64-uniform --adaptive m12_9_7-bhw64-adaptive --out m12_9_7-workstation-audit.json

Omit --reference-spectrum if the old CSV is unavailable. The comparison is descriptive; different phase averaging, coarse shielding and ionic physics scope preclude exact parity. The MPI output audit checks conservation, 33-line identity, PV and profile/moment marginals, common inputs and geometry budget. Review morphology, coverage, reported wall time and approximate components before freezing. Native-scale all-element coupled RT and spatial convergence are future qualification steps, not required workstation gates here.

## Local integration evidence

Six new focused tests pass. Actual restored Verner/Auger data yield 486 aligned groups and 144 upward jumps with 64 requested groups. A small manufactured full-layout electron-rate fixture using those kernels and coarse H/He/O shielding passes, not an actual full-33 run. A synthetic adaptive S XV z power field produces mapped attenuation, both PV orientations, moments, sparse PPV and explicit unprofiled power with verified closure. No new atomic rate fits or atomic qualification.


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
