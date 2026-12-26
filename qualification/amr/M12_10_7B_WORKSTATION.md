# M12.10.7b — workstation smoke
Apply the source overlay (or use the complete candidate source). Unlike a pure additive overlay, the five retired sources must be removed. For the overlay, after extracting it **into the package root**, run:
```bash
python qualification/amr/retire_m12_10_7b_sources.py
```
The migration refuses modified retired files; back up and manually merge local changes if it refuses. The complete source archive needs no migration. Existing run/atomic/CHIANTI directories must be preserved.

```bash
export PYTHONPATH="$PWD/src"
export CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
set -o pipefail
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
export CHIANTI_M12107_LIBRARY="$LIB"
python -m pytest -v tests/test_m12_10_7.py tests/test_m12_10_7a.py tests/test_m12_10_7b.py 2>&1 | tee m12_10_7b-focused.log
```

Optional static build: `make -C src/chianti_tools/cpp -f Makefile.radial rt-radial-static OPENMP=1`; the archive is recreated, not appended to an outdated one. On Linux `nm -D --defined-only "$LIB" | awk '{print $3}' | grep '^ct_rt_' | sort` lists the 49 previous exported CT symbols.

One actual compact BHW parity test suffices, preserving the old outputs:
```bash
INPUTS="$PWD/bhw-uniform64-full33-inputs"
EM="$PWD/m12_10_1-a128"
BF="$PWD/m12_10_4-ten-element"
OUT="$PWD/m12_10_7b-bhw-fused"
# use a fresh output path/log; no --overwrite
mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_10_6.py \
  --inputs "$INPUTS" --emission-reference "$EM" --bound-free-run "$BF" \
  --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic" --library "$LIB" \
  --fused-rays --threads 1 --out-dir "$OUT" 2>&1 | tee m12_10_7b-bhw-fused.log
tar czf m12_10_7b-workstation-review.tar.gz m12_10_7b-focused.log m12_10_7b-bhw-fused.log \
    -C "$OUT" REPORT.json line_comparison.csv recovery_ledger.npz atomic_review.json
```
The previous M12.10.7a full33 reference is frozen; compare the coefficient/population ledgers and coverage with it and existing frozen M12.10.6 gate. No timing speedup gate for a source-only refactor. Do not repeat atomic-physics, convergence or prior scaling campaigns.
