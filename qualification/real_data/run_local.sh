#!/usr/bin/env bash
# Linux; use disposable source checkouts.
set -euo pipefail
if [ "$#" != 5 ]; then
  echo "Usage: $0 BASELINE_ROOT CHIANTI_ROOT RC_ROOT OBS_TABLE_DIRECTORY RESULTS_DIR" >&2; exit 2
fi
kit=$(cd "$(dirname "$0")" && pwd)
candidate=$(cd "$kit/../.." && pwd)
baseline=$(realpath "$1"); chianti=$(realpath "$2"); rc=$(realpath "$3"); obs=$(realpath "$4")
mkdir -p "$5"; out=$(realpath "$5")
test "$baseline" != "$candidate"
for n in 4 6 7 8 11 12 13; do test -s "$obs/table$n.dat"; done
test -s "$rc/rc_o_iii_SSB17/OIIlines_ABC"
for ion in o/o_3 n/n_2 s/s_2 ar/ar_4 cl/cl_3; do
  name=${ion#*/}; test -s "$chianti/$ion/$name.elvlc"; test -s "$chianti/$ion/$name.wgfa"
  test -s "$chianti/$ion/$name.scups" || test -s "$chianti/$ion/$name.splups"
done
export CHIANTI_TOOLS_NO_PROMPT=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg XUVTOP="$chianti"
NSAMPLE=${NSAMPLE:-1000}
{ python -V; python -c 'import numpy,pytest;print("numpy",numpy.__version__,"pytest",pytest.__version__)'; g++ --version; gfortran --version; uname -a; } > "$out/environment.txt"
for tag in baseline candidate; do
  tree=$baseline; if [ "$tag" = candidate ]; then tree=$candidate; fi
  (
    cd "$tree"; export PYTHONPATH="$tree/src"
    d="$out/$tag"; mkdir -p "$d"
    cp datapath "$d/datapath.before"
    trap 'cp "$d/datapath.before" datapath' EXIT
    make -C src/chianti_tools/cpp -j2 > "$d/cpp-build.log" 2>&1
    make -C src/chianti_tools/f90 -j2 > "$d/f90-build.log" 2>&1
    python -m pytest -o addopts='' -q -ra --junitxml="$d/pytest.xml" > "$d/pytest.log" 2>&1
    /usr/bin/time -v -o "$d/capture-time.txt" python "$kit/capture.py" --chianti "$chianti" --rc "$rc" --nsample "$NSAMPLE" --output "$d/capture.json" > "$d/capture.log" 2>&1
    run() {
      local script=$1; shift
      /usr/bin/time -v -o "$d/$script.time" python "examples/$script.py" "$@" > "$d/$script.log" 2>&1
    }
    for solver in cpp_fast f90_fast equib; do
      /usr/bin/time -v -o "$d/pb6_conditions_$solver.time" python examples/pb6_mcmc_physical_conditions.py "$obs/table4.dat" "$obs/table6.dat" --diag-solver "$solver" --nsample "$NSAMPLE" --seed 12345 --sample-distribution uniform --ci 90 > "$d/pb6_conditions_$solver.log" 2>&1
    done
    run pb6_mcmc_he_i_temperature "$obs/table4.dat" "$obs/table7.dat" --nsample "$NSAMPLE" --seed 12345 --sample-distribution uniform --ci 90
    run pb6_mcmc_cel_ionic_abundances "$obs/table4.dat" "$obs/table11.dat" "$obs/table6.dat" --nsample "$NSAMPLE" --seed 12345 --sample-distribution uniform --ci 90
    run pb6_mcmc_orl_ionic_abundances "$obs/table4.dat" "$obs/table12.dat" "$obs/table7.dat" "$obs/table8.dat" --nsample "$NSAMPLE" --seed 12345
    run pb6_mcmc_abundance_analysis "$obs/table4.dat" "$obs/table6.dat" "$obs/table11.dat" "$obs/table12.dat" "$obs/table13.dat" "$obs/table7.dat" "$obs/table8.dat" --nsample "$NSAMPLE" --seed 12345
    run orl_abundance_monte_carlo --nsample "$NSAMPLE" --seed 12345
    run benchmark_pie_hybrid_teff_all_apjs257 "$obs/table4.dat" "$obs/table6.dat" "$obs/table13.dat" --solver cpp
  )
done
python "$kit/compare.py" "$out/baseline/capture.json" "$out/candidate/capture.json" | tee "$out/comparison.json"
sha256sum "$obs"/table{4,6,7,8,11,12,13}.dat > "$out/observations-sha256.txt"
echo "Capture parity passed. Review all observational/example logs for skipped rows, NaNs, failures, and published-value comparisons before M0 ACCEPT."
