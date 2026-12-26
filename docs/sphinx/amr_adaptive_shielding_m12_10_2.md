# M12.10.2 — Independent adaptive shielding and conservative ray traversal

**Version 0.6.10 candidate.** M12.10.1 accepted only within its demonstrated
adaptive-reference scope. The original full convergence gate remains NOT_MET.
Adaptive 32/64/128 reproduces Uniform128 within all previous tolerances; the
Uniform64 versus Uniform128 convergence failure remains recorded. The original
review archive is retained separately and authenticated in
`frozen-references/v0.6.10-M12.10.1/ACCEPTANCE.json`. Full historical run
directories are not included in the source package.

## Implementation and scope

The emission partition is loaded from the actual accepted A128 workstation run:
131,069 leaves, native extensive moments, exact source exclusion, 33 transitions.
It is never reselected. Its REPORT.json must match the frozen bytes; geometry
and shielding file hashes are recorded and the original shielding state digest,
phase totals, leaf inventory, mask and volume are checked. The compact freeze
did not include geometry.npz, so its original byte identity cannot be checked
against that archive; retain the original workstation file.

Independent shielding moments are streamed from native cells to the historical
Uniform64 hydro moment table and restricted to the requested finest shield
scale (at most 64). This retains exact legacy Uniform8 seed order and conserves
phase volumes, mass, mass-weighted temperature numerator and momentum. Uniform8
reuses its converged state; no old PIE iteration or Uniform128 emission rerun.

At each refinement stage a local estimate of the photon-weighted absorbed
fraction is evaluated from the converged non-grey opacity, cell width and
maximum prospective child/parent density ratio. The second indicator is the
maximum absolute ionic-stage fraction jump across neighboring leaf faces.
A leaf is eligible if either indicator reaches its configured threshold.
Budgeted stable priority selects eligible splits, with a shared budget reserved
for subsequent levels; no artificial refinement of transparent regions.
Recompute the existing fixed-temperature H/He/O coupled solution after each
actual split stage. No child ionization is imputed as a final solution from
the parent. The default thresholds 0.02 and 0.05 are engineering indicators,
not guaranteed error estimators. A no-split result is explicitly reported.

For the source-to-emitter radiation, an integer finest-lattice owner map
(at most 64³ int32 entries) indexes the actual adaptive shielding leaves.
Trace each straight characteristic by sorted lattice-plane intersections
and integrate the ionic column over each interval. Coincident zero-length
intervals carry no material. This is an exact cellwise-constant column
integration for aligned dyadic leaves, not a new dense radiation solve.
An independent check compares the new traversal to the existing BVH center
rays for every shielding leaf. Spectral optical depth is
`tau = column @ sigma`; photon and energy group moments use the same
attenuation. A fixed set of 4096 source-to-target probes and 48 equal-weight
angular directions are retained in the diagnostic arrays. Discrete angular
absorption plus escape closes, but this is **not global volume-deposition
conservation**. The existing solver uses MPI cyclic target ownership, with
replicated states and spectra at final gathering. Completed adaptive stages
are checksummed and can be resumed; unfinished iterations within a stage
are recomputed. The new MPI fixture independently tests the existing
iteration-checkpoint pathway on the new mixed-level mesh.

The optional full-33 renderer uses exact source rays to each warm emitter,
rather than inheriting the shielding center attenuation. For the observer,
integrate the mixed-emitter attenuation analytically over longitudinal
shielding intervals for each aligned sky tile; this supports emitters spanning
several shielding cells. Three axial viewing directions, fixed 64³ observer
resolution, velocity tails and unprofiled power are retained. This changes
the previous emitter-center approximation even at Uniform8; render U8
with the new traversal once if comparing against adaptive shielding. No new
atomic rates, CX, secondary-ionization feedback, resonance/diffuse transfer,
thermal update or global volume coupling are implemented.

## Workstation procedure

Run from the candidate root. Keep the original M12.10.1 A128 directory (with
REPORT.json, geometry.npz and shielding.npz) and the exact prepared inputs.
Adjust paths below to your actual location. Use a fresh output directory.
Uniform32 shielding-only can be more expensive (replicated spectral arrays,
many center rays); no Uniform128 emission run is requested.

```bash
export PYTHONPATH="$PWD/src" CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
set -o pipefail
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
INPUTS="$PWD/../chianti-tools-v0.6.9/bhw-uniform64-full33-inputs"
EMIT="$PWD/m12_10_1-a128"  # or previous candidate directory
test -f "$EMIT/geometry.npz" && test -f "$EMIT/shielding.npz"
python -m pytest -v tests/test_m12_10_2.py 2>&1 | tee m12_10_2-focused.log
python -u qualification/amr/qualify_m12_10_2_mpi.py \
    --library "$LIB" --atomic-root "$PWD/atomic" \
    --out-dir m12_10_2-fixture-serial 2>&1 | tee m12_10_2-fixture-serial.log
mpiexec -n 2 python -u qualification/amr/qualify_m12_10_2_mpi.py \
    --mpi --restart --reference m12_10_2-fixture-serial/result.npz \
    --library "$LIB" --atomic-root "$PWD/atomic" \
    --out-dir m12_10_2-fixture-mpi2 2>&1 | tee m12_10_2-fixture-mpi2.log
```

### Shielding-only (no line emission or plots)

```bash
COMMON=(--snapshot "$SNAP" --inputs "$INPUTS" --emission-reference "$EMIT"
        --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic" --library "$LIB")
run_shield() {
    local label="$1"; shift
    mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_10_2.py \
        "${COMMON[@]}" "$@" --out-dir "m12_10_2-$label" \
        2>&1 | tee "m12_10_2-$label.log"
}
run_shield u8 --shield-geometry uniform --shield-finest 8 &&
run_shield u16 --shield-geometry uniform --shield-finest 16 &&
run_shield a32 --shield-geometry adaptive --shield-finest 32 \
    --shield-max-leaves 8192 --tau-threshold 0.02 --front-threshold 0.05
```

If interrupted after a completed adaptive stage, rerun that same command with
`--resume` and identical controls and MPI size. If the original directory
already has a final REPORT.json, it is complete; do not resume it.

The bounded Uniform32 **shielding-only** reference is necessary for the
predeclared fine-mesh application convergence gate. It does not generate
emission, PV or moments. Run it after reviewing costs of the first three:

```bash
run_shield u32 --shield-geometry uniform --shield-finest 32
```

Optional higher adaptive shielding, not needed for the primary gate:

```bash
run_shield a64 --shield-geometry adaptive --shield-finest 64 \
    --shield-max-leaves 16384 --tau-threshold 0.02 --front-threshold 0.05
```

### Convergence audit

```bash
python -u qualification/amr/qualify_m12_10_2.py \
    --uniform8 m12_10_2-u8 --uniform16 m12_10_2-u16 \
    --adaptive32 m12_10_2-a32 --uniform32 m12_10_2-u32 \
    --out-dir m12_10_2-audit 2>&1 | tee m12_10_2-audit.log
```

Omit Uniform32 if deferred; the gate becomes NOT_EVALUATED_NO_UNIFORM32.
Without a higher reference, no claim of application shielding convergence.
Optional `--adaptive64` adds a descriptive comparison. Proposed limits:
5% mean absolute transmission fraction difference (photon and energy
weighted; common probes and discrete directions), 0.1 weighted mean absolute
log(1+tau) difference, 0.05 maximum-stage volume-mean fraction difference and
0.05 HII front volume disagreement at threshold 0.5. The A32 result must
meet these limits vs Uniform32 and be nonworse than Uniform8 at each gated
metric, with a genuinely refined leaf partition smaller than Uniform32.
These numerical limits are declared before the run; do not relax them
after seeing results. If the source is nearly transparent and no cells
qualify, report no refinement needed for the chosen thresholds; this is
not a demonstration of adaptive improvement on this snapshot. Record
NOT_MET if the actual gate fails, without discarding useful diagnostics.
A zero or tiny transmitted/absorbed difference is not proof of independent
physical accuracy. Local maximum fraction differences are descriptive.

### Selected full-33 endpoint rendering (only after reviewing shield results)

```bash
run_shield render-u8 --render-from "$PWD/m12_10_2-u8" --formats png &&
run_shield render-a32 --render-from "$PWD/m12_10_2-a32" --formats png
```

These two new renders use the same fixed A128 geometry and segment radiation
sampling, so the comparison isolates shielding. Optional `--save-ppv` keeps
sparse PPV cubes; the compact default retains PV, profiles and analytic
moments. Use a new audit output directory and add
`--render-uniform8 m12_10_2-render-u8 --render-adaptive32 m12_10_2-render-a32`
to the audit command, producing the all-line descriptive emission comparison.
Do not demand identical emission when shielding is deliberately changed.

### Compact review

```bash
files=(m12_10_2-*.log)
for d in m12_10_2-{fixture-serial,fixture-mpi2,u8,u16,a32,u32,a64,render-u8,render-a32,audit,audit-render}; do
    if [[ -f "$d/REPORT.json" ]]; then
        files+=("$d/REPORT.json")
        for f in comparison.csv emission_comparison.csv selected_line_spectrum.csv velocity_profiles.npz; do
            [[ ! -f "$d/$f" ]] || files+=("$d/$f")
        done
        for f in SXV_z.png FeXXVI_Lyalpha1.png OIII_5007.png SXV_z_kinematics.png; do
            [[ ! -f "$d/figures/$f" ]] || files+=("$d/figures/$f")
        done
    fi
done
tar -czf m12_10_2-workstation-review.tar.gz "${files[@]}"
du -h m12_10_2-workstation-review.tar.gz
```

Keep diagnostics.npz, actual final/state.npz, stage checkpoints and full
emission arrays on the workstation; they are intentionally not in the compact
archive. Actual workstation qualification is pending. No previous accepted
campaign is replayed.
