# chianti-tools v0.6.10 — M12.10.5 workstation qualification

M12.10.4 accepted and frozen; do not rerun previous scientific campaigns.
Install the candidate in a fresh source directory, or unzip the overlay
over the existing **M12.10.4** source root. Retain the original data and
workstation output folders. No rebuild of the 33-line inputs is needed.

## 1. Build and focused tests

```bash
export PYTHONPATH="$PWD/src"
export CHIANTI_TOOLS_NO_PROMPT=1
export MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

set -o pipefail
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
export CHIANTI_M12105_LIBRARY="$LIB"

python -m pytest -v tests/test_m12_10_5.py 2>&1 | tee m12_10_5-focused.log
```

## 2. Required actual-data qualification (serial, new output directory)

```bash
python -u qualification/amr/qualify_m12_10_5.py \
    --atomic-root "$PWD/atomic" \
    --chianti-root "$PWD/chianti" \
    --library "$LIB" \
    --out-dir m12_10_5-workstation \
    --formats png pdf \
    2>&1 | tee m12_10_5-qualification.log
```

Expected: eleven focused tests, five continuous-reference cases and actual
CHIANTI H I plus Fe XXVI smoke. Gate: each continuous EW error <0.002,
16-to-32-samples fine-pair EW change <0.005, and relative photon/energy
closure <2e-12. Actual lines must have complete direct paths, positive
finite equivalent widths, 16/32 fine-pair EW change <0.005, matching pinned
CHIANTI source identities and relative closure <2e-12.
Local smoke was NOT_REQUESTED because the external database is not installed;
workstation acceptance requires actual_chianti=PASS. No temperature ceiling
was added: the inherited nonrelativistic velocity and width scope remains.
Output includes group edges, incident, continuum, combined, removed spectra,
optical depths, coverage, EWs and PNG/PDF profiles. Figures show a restricted
velocity display; EWs integrate the entire explicit band.

## 3. Optional actual BHW preview (not required for M12.10.5 fixture gate)

Use the exact unchanged M12.10.4 ten-element run that was accepted. Only
two input manifests, ten-element state, and diagnostic file are read.
No PIE or emission calculations, no Uniform128 and no MPI requirement.
The default uses no extra turbulence, but it is configurable.

```bash
INPUTS="$PWD/bhw-uniform64-full33-inputs"
BF="$PWD/m12_10_4-ten-element"

python -u examples/bhw_uniform64/run_m12_10_5.py \
    --inputs "$INPUTS" \
    --bound-free-run "$BF" \
    --chianti-root "$PWD/chianti" \
    --atomic-root "$PWD/atomic" \
    --library "$LIB" \
    --rays 6 \
    --turbulent-b-km-s 0 \
    --out-dir m12_10_5-bhw-preview \
    --formats png pdf \
    2>&1 | tee m12_10_5-bhw-preview.log
```

If the input directory differs, point INPUTS at the identical M12.10.4
input directory. Source hashes and frozen report are checked; mismatches
must not be bypassed. Three strongest ground-component transitions
(O VII resonance, O VIII Ly alpha, Fe XXVI Ly alpha) are calculated for six
central-source rays on frozen U8. Per-line/ray frequency comparison uses
8,16,32 samples per Doppler width. Partial coverage/nonconvergence is
reported, not hidden. This astrophysical preview tests integration but
does not qualify native-scale velocities, absorption population equilibrium,
or the integrated full-33 workflow. M12.10.8 is the applications milestone.

## 4. Return compact evidence

```bash
tar -czf m12_10_5-workstation-review.tar.gz \
    m12_10_5-workstation \
    m12_10_5-focused.log m12_10_5-qualification.log
```

If optional step 3 is done, include its output folder and log in the archive.
No 2 GB emission cube or original snapshot is required.

## Local evidence

Python 3.12 and 3.13: 11/11 tests; five independent slab cases PASS.
Worst continuous EW relative error 5.296e-5, fine-pair change 1.083e-4,
closure 4.441e-16. Actual external CHIANTI smoke and BHW preview pending
workstation. No previous accepted campaigns repeated.
