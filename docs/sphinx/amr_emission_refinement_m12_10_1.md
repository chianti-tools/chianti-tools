# M12.10.1 — Adaptive emission refinement and spatial convergence

**Version:** 0.6.10 candidate • **Status:** local manufactured fixtures PASS; actual workstation convergence pending (2026-12-25).

The accepted v0.6.9 full-33 result remains immutable. The new driver separates the emission partition (Uniform32/64/128 or Adaptive32/64/128) from the original 8³ H/He/O shielding calculation and common 64³ observer grid. It streams native phase-separated extensive moments; all resolution choices retain volume, mass, mass-weighted temperature numerator and momentum. Dyadic leaves form a disjoint complete partition. The source exclusion is fixed to the eight central Uniform32 cells for the five-way comparison (the earlier reference excluded the smaller Uniform64 cells). Accordingly, comparisons to the frozen result are descriptive, not isolated resolution differences. A Uniform64/128-only comparison can instead use mask side 64.

The selected-parent refinement priority combines weighted logarithmic density/temperature contrasts, phase-fraction contrasts and optional gradients of actual matched Uniform64 reference emissivity maps. The default weights are 1, 1, 1, 0. The proposed workstation sweep enables all four; [O III] 5007, S XV z and Fe XXVI Lyα1 drive the emissivity term by default; change the line subset with `--refine-lines`. The Uniform64 field is used as a guide, not as a replacement for independently recalculated emission. Refinement is budgeted, stable, and distributed across levels; this is an engineering strategy, not an error-controlled adaptive RT solver. Observer redistribution uses exact aligned overlap and conserves integrated power. Fine comparisons measure convergence on the fixed 64³ observer grid, not convergence of arbitrary viewing angles or subpixel detail.

All existing rate, line, and transfer pathways are retained: coarse directly coupled H/He/O shielding, one-way full-layout warm branch-only PIE, extended residual cold/hot CIE, approximate line recovery, and continuum line-center absorption. This does not establish production optically thick all-element PIE+CIE, resonance scattering, diffuse radiation or native-grid convergence. Kinematic exclusions remain explicit. Native-scale processing is not requested.

## Workstation procedure

Extract the candidate in a new directory; retain the entire v0.6.9 folder and workstation outputs. Supply the exact accepted prepared inputs (adjust the path if kept in v0.6.8 instead). Use the original atomic and CHIANTI data roots; do not regenerate the coefficients or replay the accepted campaigns.

```bash
export PYTHONPATH="$PWD/src" CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
set -o pipefail
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
INPUTS="$PWD/../chianti-tools-v0.6.9/bhw-uniform64-full33-inputs"
REF="$PWD/../chianti-tools-v0.6.9/m12_9_7-bhw64-uniform"
test -f "$SNAP" && test -f "$INPUTS/prepared.json" && test -f "$REF/REPORT.json"
python -m pytest -v tests/test_m12_10_1.py 2>&1 | tee m12_10_1-focused.log
```

Run the following sequentially, stopping if any run fails. The output directories must not exist. Uniform64 must complete before emissivity-guided adaptive runs. PNG only and compact PV/moments avoid writing sparse PPV cubes; omit `--compact-ppv` if the full cubes are needed, or use `--formats png pdf` for both formats.

```bash
COMMON=(--snapshot "$SNAP" --inputs "$INPUTS"
        --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic"
        --library "$LIB" --shield-side 8 --groups 64
        --source-mask-side 32 --compact-ppv --formats png
        --reference-spectrum "$REF/selected_line_spectrum.csv")
run_emission() {
    local label="$1"; shift
    mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_10_1.py \
        "${COMMON[@]}" "$@" --out-dir "m12_10_1-$label" \
        2>&1 | tee "m12_10_1-$label.log"
}
run_emission u64 --geometry uniform --finest 64 &&
run_emission u32 --geometry uniform --finest 32 &&
run_emission a64 --geometry adaptive --base 32 --finest 64 \
    --max-leaves 131072 --refine-weights 1 1 1 1 \
    --emissivity-reference-run "$PWD/m12_10_1-u64" &&
run_emission a128 --geometry adaptive --base 32 --finest 128 \
    --max-leaves 131072 --refine-weights 1 1 1 1 \
    --emissivity-reference-run "$PWD/m12_10_1-u64"
```

Uniform128 (2,097,152 emission cells) is a separate heavy reference run, not a prerequisite for the four-run exploratory comparison. Check available RAM and runtime first: dense phase moments, replicated geometry/thermal fields and per-line observer calculations can substantially exceed Uniform64. Adaptive128 also constructs a dense finest-level moment table on rank zero, so similar leaf count alone does not promise a speedup.

```bash
run_emission u128 --geometry uniform --finest 128
```

Audit the completed five runs; if Uniform128 is deferred, omit its argument (use a different fresh audit directory for the later five-run comparison).

```bash
python -u qualification/amr/qualify_m12_10_1.py \
    --uniform32 m12_10_1-u32 --uniform64 m12_10_1-u64 \
    --adaptive64 m12_10_1-a64 --adaptive128 m12_10_1-a128 \
    --uniform128 m12_10_1-u128 --frozen-uniform64 "$REF" \
    --out-dir m12_10_1-audit 2>&1 | tee m12_10_1-audit.log
```

The audit independently validates the saved shielding state hashes, partition, native extensive totals, per-line coverage, energy and all 99 directional velocity ledgers. It compares all 33 lines, intrinsic and emergent luminosity, three LOS maps, normalized voxel power, two PV orientations per LOS, profiles (including tails/unprofiled), and full centroid and dispersion moments. The full frozen reference directory enables spatial comparisons against v0.6.9 too; missing frozen map or PPV data are left blank in the CSV and counted in the report. Only matched new runs enter the fine-resolution gate.

Proposed internal acceptance limits (configurable, not scientific accuracy claims): 5% symmetric luminosity relative difference; 2% profile total variation; 5% voxel/LOS/PV total variation; 0.001 coverage absolute or normalized volume difference; 20 km/s common-power-weighted centroid/dispersion RMS. Both U64–U128 and A128–U128 must qualify, with every line and moment axis supported. The audit writes `NOT_MET` and exits 2 if the fine pair limits fail; a four-run audit records `NOT_EVALUATED_NO_UNIFORM128`. A failed limit is useful evidence, not a reason to relax the limit after seeing results. No formal order-of-convergence claim is made.

## Compact review upload

Retain all full run directories locally. Collect the new audit, logs, per-run reports, spectra and selected figures:

```bash
files=(m12_10_1-audit m12_10_1-*.log)
for d in m12_10_1-{u32,u64,a64,a128,u128}; do
    if [[ -f "$d/REPORT.json" ]]; then
        files+=("$d/REPORT.json" "$d/selected_line_spectrum.csv"
                "$d/velocity_profiles.npz"
                "$d/figures/SXV_z.png" "$d/figures/FeXXVI_Lyalpha1.png"
                "$d/figures/SXV_z_kinematics.png" "$d/figures/FeXXVI_Lyalpha1_kinematics.png")
    fi
done
tar -czf m12_10_1-workstation-review.tar.gz "${files[@]}"
du -h m12_10_1-workstation-review.tar.gz
```

Review the full all-line CSV and report before any freeze or M12.10.2 work. No previous atomic-physics qualification is rerun.
