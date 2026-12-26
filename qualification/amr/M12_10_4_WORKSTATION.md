# chianti-tools v0.6.10 — M12.10.4 workstation

M12.10.3 accepted: all predeclared workstation gates PASS. Freeze included. M12.10.4 uses fixed A128 emission, U8 shielding, g512 (934 actual groups). Ten priority elements H, He, C, N, O, Ne, Mg, Si, S, Fe. No Uniform128 emission or native-scale PIE. No previous scientific campaign replay. New metal rate approximations outside frozen temperature domain recorded explicitly.

## 1. Apply overlay and run focused qualification

From existing M12.10.3 tree, unpack overlay or unpack complete candidate separately. Retain existing CHIANTI, atomic and prepared inputs and full M12.10.1 / M12.10.3 outputs.

    export PYTHONPATH="$PWD/src"
    export CHIANTI_TOOLS_NO_PROMPT=1
    export MPLBACKEND=Agg
    export OMP_NUM_THREADS=1
    export OMP_DYNAMIC=FALSE
    export OPENBLAS_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export BLIS_NUM_THREADS=1
    export VECLIB_MAXIMUM_THREADS=1
    set -o pipefail

    make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
    LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
    python -m pytest -v tests/test_m12_10_4.py 2>&1 | tee m12_10_4-focused.log

    python -u qualification/amr/qualify_m12_10_4_fixture.py \
        --library "$LIB" --out-dir m12_10_4-fixture-serial \
        2>&1 | tee m12_10_4-fixture-serial.log
    mpiexec -n 2 python -u qualification/amr/qualify_m12_10_4_fixture.py \
        --mpi --library "$LIB" --reference m12_10_4-fixture-serial/result.npz \
        --out-dir m12_10_4-fixture-mpi2 2>&1 | tee m12_10_4-fixture-mpi2.log

Expect 11 tests and both fixtures PASS. Stop if any command fails.

## 2. Fixed-state and self-consistent ten-element shielding

The full M12.10.3 g512 checkpoint and diagnostics, plus A128 emission geometry, must be retained locally; compact archive is insufficient. Adjust paths if previous outputs are in another candidate directory.

    SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
    INPUTS="$PWD/../chianti-tools-v0.6.9/bhw-uniform64-full33-inputs"
    EMIT="$PWD/m12_10_1-a128"
    FREQ="$PWD/m12_10_3-g512"
    REFRENDER="$PWD/m12_10_3-render-g512"

    ls -lh "$SNAP" "$INPUTS/prepared.json" "$EMIT/geometry.npz" \
        "$EMIT/shielding.npz" "$FREQ/final/state.npz" "$FREQ/diagnostics.npz"

    COMMON=(--snapshot "$SNAP" --inputs "$INPUTS" \
        --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic" \
        --library "$LIB" --emission-reference "$EMIT" --frequency-reference "$FREQ")

    mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_10_4.py \
        "${COMMON[@]}" --out-dir m12_10_4-ten-element \
        2>&1 | tee m12_10_4-ten-element.log

One-way all-element fixed opacity is followed by bounded feedback on exactly the same grid. No new spatial or spectral sweep. Expect PASS_BOUND_FREE report. If it fails, retain logs and send them; do not bypass residual constraints or substitute transparency.

    python -u qualification/amr/qualify_m12_10_4.py \
        --run-dir m12_10_4-ten-element --frequency-reference "$FREQ" \
        --out-dir m12_10_4-audit-shield 2>&1 | tee m12_10_4-audit-shield.log

Expect PASS_CONSERVATION PASS NOT_EVALUATED NOT_EVALUATED_NO_RENDER. Inspect rate-policy counts and elemental optical depth before rendering. No arbitrary requirement that metal feedback be small or reduce opacity.

## 3. One full-33 emission render (no new solve)

    mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_10_4.py \
        "${COMMON[@]}" --render-from m12_10_4-ten-element \
        --out-dir m12_10_4-render --formats png \
        2>&1 | tee m12_10_4-render.log

    python -u qualification/amr/qualify_m12_10_4.py \
        --run-dir m12_10_4-ten-element --frequency-reference "$FREQ" \
        --render m12_10_4-render --reference-render "$REFRENDER" \
        --out-dir m12_10_4-audit 2>&1 | tee m12_10_4-audit.log

Expect PASS_CONSERVATION PASS PASS_PRODUCT_CLOSURE PASS. The sensitivity of all 33 lines is recorded, not forced to match the H/He/O model. PV, moments, spatial coverage and comparison metrics are supported. Add PDF to --formats if desired. No full PPV cube needed unless explicitly chosen.

## 4. Compact review archive

Keep the full outputs locally; upload report/logs, all line comparison rows, profiles and selected figures only.

    python - <<'PY'
    from pathlib import Path
    import tarfile
    root=Path.cwd()
    dirs=[root/("m12_10_4-"+n) for n in (
        "fixture-serial","fixture-mpi2","ten-element","audit-shield","render","audit")]
    with tarfile.open("m12_10_4-workstation-review.tar.gz","w:gz") as tar:
        for f in sorted(root.glob("m12_10_4-*.log")):
            tar.add(f,arcname=f.name)
        for d in dirs:
            if not d.is_dir():continue
            for name in ("REPORT.json","RUN.json","emission_comparison.csv",
                         "selected_line_spectrum.csv","velocity_profiles.npz","result.npz","final/REPORT.json"):
                f=d/name
                if f.is_file():tar.add(f,arcname=str(f.relative_to(root)))
            for line in ("SXV_z","FeXXVI_Lyalpha1","OIII_5007"):
                for f in sorted((d/"figures").glob(line+"*.png")):
                    tar.add(f,arcname=str(f.relative_to(root)))
    PY
    du -h m12_10_4-workstation-review.tar.gz

M12.10.5 follows acceptance. Full native self-consistent PIE is a v0.6.11 objective.
