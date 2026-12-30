# chianti-tools v0.6.10 — M12.10.3 workstation

M12.10.2 scoped acceptance frozen, original NOT_MET adaptive-split gate preserved. Isolate frequency resolution on A128 emission and U8 shielding. No Uniform128 emission, native AMR or new shielding refinement. Full BHW convergence pending.

## 1. Apply candidate and run focused fixture

Apply overlay from root of M12.10.2 tree, or unpack full candidate. Retain existing CHIANTI, atomic data, scientific inputs and prior full output directories.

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

    python -m pytest -v tests/test_m12_10_3.py 2>&1 | tee m12_10_3-focused.log

    python -u qualification/amr/qualify_m12_10_3_fixture.py \
        --library "$LIB" --out-dir m12_10_3-fixture-serial \
        2>&1 | tee m12_10_3-fixture-serial.log
    mpiexec -n 2 python -u qualification/amr/qualify_m12_10_3_fixture.py \
        --mpi --library "$LIB" --reference m12_10_3-fixture-serial/result.npz \
        --out-dir m12_10_3-fixture-mpi2 2>&1 | tee m12_10_3-fixture-mpi2.log

Expect 14 tests and both fixtures PASS. Stop if any command fails.

## 2. Fixed geometry, spectral sweep only

Adjust paths to your actual full outputs if needed. Input manifest and U8 report/state checksums must match. The 64 case reuses the accepted state; others independently solve coupled fixed-temperature PIE.

    SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
    INPUTS="$PWD/../chianti-tools-v0.6.9/bhw-uniform64-full33-inputs"
    EMIT="$PWD/m12_10_1-a128"
    SHIELD="$PWD/m12_10_2-u8"

    ls -lh "$SNAP" "$INPUTS/prepared.json" "$EMIT/geometry.npz" \
        "$EMIT/shielding.npz" "$SHIELD/final/state.npz"

    COMMON=(--snapshot "$SNAP" --inputs "$INPUTS" \
        --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic" \
        --library "$LIB" --emission-reference "$EMIT" --shield-reference "$SHIELD")

    run_frequency() {
        local label="$1"
        shift
        mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_10_3.py \
            "${COMMON[@]}" --out-dir "$PWD/m12_10_3-$label" "$@" \
            2>&1 | tee "m12_10_3-$label.log"
    }

    run_frequency g64 --groups 64
    run_frequency g128 --groups 128
    run_frequency g256 --groups 256
    run_frequency g512 --groups 512
    run_frequency adaptive --groups 64 --adaptive --adaptive-extra 256 --adaptive-tolerance 1e-5
    run_frequency g1024 --groups 1024

Actual fixed groups 486, 550, 678, 934, 1446. Adaptive count depends on indicators. H/He/O shielding only; no new atomic physics or net thermal balance. Shield-only runs intended to be much shorter than full emission; no actual timing guarantee.

## 3. Audit spectral convergence before rendering

    AUDIT=(--g64 m12_10_3-g64 --g128 m12_10_3-g128 \
        --g256 m12_10_3-g256 --g512 m12_10_3-g512 \
        --g1024 m12_10_3-g1024 --adaptive m12_10_3-adaptive)
    python -u qualification/amr/qualify_m12_10_3.py "${AUDIT[@]}" \
        --out-dir m12_10_3-audit-spectral 2>&1 | tee m12_10_3-audit-spectral.log

Read REPORT.json. PASS_CONSERVATION is not acceptance. If bounded_spectral_gate is NOT_MET, send compact evidence before costly renders. If PASS, run only the two fine full-33 endpoints, PNG for speed (add PDF if wanted). No new shielding solve; maps, PV, moments and profiles archived.

    run_frequency render-g512 --render-from "$PWD/m12_10_3-g512" --formats png
    run_frequency render-g1024 --render-from "$PWD/m12_10_3-g1024" --formats png

    python -u qualification/amr/qualify_m12_10_3.py "${AUDIT[@]}" \
        --render-mid m12_10_3-render-g512 --render-fine m12_10_3-render-g1024 \
        --out-dir m12_10_3-audit 2>&1 | tee m12_10_3-audit.log

Full acceptance requires bounded_spectral_gate PASS, emergent_gate PASS and integrated_gate PASS with predeclared limits. If the 1024 run is exceptionally expensive, stop at 512 and share partial audit (omit --g1024; NOT_EVALUATED, not full acceptance).

## 4. Compact workstation review archive

No cube, snapshot or atomic data needed for first review. Keep full runs locally.

    python - <<'PY'
    from pathlib import Path
    import tarfile
    root=Path.cwd()
    dirs=[root/("m12_10_3-"+n) for n in (
        "fixture-serial","fixture-mpi2","g64","g128","g256","g512",
        "g1024","adaptive","audit-spectral","audit","render-g512","render-g1024")]
    with tarfile.open("m12_10_3-workstation-review.tar.gz","w:gz") as tar:
        for f in sorted(root.glob("m12_10_3-*.log")):
            tar.add(f,arcname=f.name)
        for d in dirs:
            if not d.is_dir():continue
            for name in ("REPORT.json","RUN.json","comparison.csv","emission_comparison.csv",
                         "selected_line_spectrum.csv","velocity_profiles.npz","result.npz","final/REPORT.json"):
                f=d/name
                if f.is_file():tar.add(f,arcname=str(f.relative_to(root)))
            for line in ("SXV_z","FeXXVI_Lyalpha1","OIII_5007"):
                for f in sorted((d/"figures").glob(line+"*.png")):
                    tar.add(f,arcname=str(f.relative_to(root)))
    PY
    du -h m12_10_3-workstation-review.tar.gz

M12.10.4 begins after review and scoped/full acceptance. Existing frozen references unchanged.
