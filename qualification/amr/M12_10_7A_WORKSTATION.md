# M12.10.7a — focused workstation qualification

Run from the v0.6.10 root after applying the M12.10.7a source overlay on the hybrid-corrected M12.10.7 installation. Keep current input/output directories. All output names below must be fresh. Do not repeat the earlier scientific campaigns. The actual full-33 run uses one OpenMP thread per rank, matching the earlier reference.

```bash
export PYTHONPATH="$PWD/src"
export CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
set -o pipefail
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
export CHIANTI_M12107_LIBRARY="$LIB"
python -m pytest -v tests/test_m12_10_7a.py 2>&1 | tee m12_10_7a-focused.log

INPUTS="$PWD/bhw-uniform64-full33-inputs"
EM="$PWD/m12_10_1-a128"
BF="$PWD/m12_10_4-ten-element"
B=qualification/amr/benchmark_m12_10_7a.py

# Fixture serial and hybrid; same 4096 rays, actual restored opacity.
python -u "$B" --library "$LIB" --rays 4096 --out-dir m12_10_7a-fixture-1x1
OMP_NUM_THREADS=2 mpiexec --bind-to none -n 2 python -u "$B" \
    --library "$LIB" --rays 4096 --threads 2 \
    --reference m12_10_7a-fixture-1x1/REPORT.json --out-dir m12_10_7a-fixture-2x2

# Actual BHW: 8192 identical rays per strong configuration (not the whole grid).
run_fused_benchmark() {
    local ranks="$1" threads="$2"; shift 2
    OMP_NUM_THREADS="$threads" mpiexec --bind-to none -n "$ranks" python -u "$B" \
      --workload bhw --library "$LIB" --atomic-root "$PWD/atomic" \
      --inputs "$INPUTS" --emission-reference "$EM" --bound-free-run "$BF" \
      --rays 8192 --threads "$threads" --repeat 3 \
      --out-dir "m12_10_7a-bhw-scaling/${ranks}x${threads}" "$@"
}
run_fused_benchmark 1 1
REF="$PWD/m12_10_7a-bhw-scaling/1x1/REPORT.json"
for cfg in 2:1 4:1 8:1 4:2 2:4 1:8; do
    run_fused_benchmark "${cfg%:*}" "${cfg#*:}" --reference "$REF" || break
done

Q=qualification/amr/qualify_m12_10_7a.py
python -u "$Q" --library "$LIB" --out-dir m12_10_7a-coupled
python -u "$Q" --library "$LIB" --checkpoint m12_10_7a-cp.npz \
    --stop-after 3 --out-dir m12_10_7a-stop
OMP_NUM_THREADS=2 mpiexec --bind-to none -n 2 python -u "$Q" --library "$LIB" \
    --threads 2 --checkpoint m12_10_7a-cp.npz --restart \
    --reference m12_10_7a-coupled/result.npz --out-dir m12_10_7a-restart

OUT="$PWD/m12_10_7a-bhw-fused"
mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_10_6.py \
    --inputs "$INPUTS" --emission-reference "$EM" --bound-free-run "$BF" \
    --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic" --library "$LIB" \
    --fused-rays --threads 1 --out-dir "$OUT" \
    2>&1 | tee m12_10_7a-bhw-fused.log

# Compact review bundle; does not contain large snapshots/coefficient inputs.
tar -czf m12_10_7a-workstation-review.tar.gz \
    m12_10_7a-focused.log m12_10_7a-fixture-1x1 m12_10_7a-fixture-2x2 \
    m12_10_7a-bhw-scaling m12_10_7a-coupled m12_10_7a-stop m12_10_7a-restart \
    m12_10_7a-bhw-fused.log \
    -C "$OUT" REPORT.json line_comparison.csv recovery_ledger.npz atomic_review.json
```

The benchmark supports `--mode weak` too; optional same rays per rank, fixed one thread, e.g. 2048 per rank at 1/2/4/8 ranks with distinct output paths and no strong reference digest. M12.10.7 previously demonstrated weak scaling, so weak repetition is optional here. `--bind-to none` is Open MPI syntax and avoids hybrid core binding; on a scheduled HPC allocation use site-specific launcher/binding. Full-33 regression reports intrinsic emission and disjoint coefficient/population ledgers, not a new PPV/observer application. Review timings separately from correctness; no hard wall-clock speedup gate based on another machine. If the new path fails a parity check, keep the frozen reference and report the failure rather than weakening the tolerances.
