# M12.4 — v0.6.3 combined equilibrium candidate

Baseline: v0.6.2 with qualified-default Zenodo update, final workstation evidence 754 passed and 20/20 spectral gates. Default CHIANTI 11.0.2, full database preserved. Existing M11 frozen algorithms and M12.3 spectral kernels unchanged. ABI 1 extended additively; equilibrium extension version 1.

## Local results

- 22 focused tests pass (analytical H, upward jumps, synthetic CX, invalid inputs, interpolation, Auger branch conservation and diagnostic secondary energy conservation).
- 6/6 supplied-rate scientific gates pass with the actual 61-temperature workstation reference table (296 evaluated transitions, 18,056 coefficients).
- Dark CIE maximum per-element L1 discrepancy 2.419e-14 against independent log-ratio calculation. For 122 optically thin stellar and AGN states, maximum summed absolute fraction discrepancy versus dense stationary matrices 1.098e-13; maximum charge error 3.626e-12. Exact thread reproducibility at 1 and 8 threads. 78 frozen-source entries pass (76 identical, two previously approved exceptions).
- The supplied rate table is a numerical reference, NOT an independent atomic physics evaluation. Raw CHIANTI 11.0.2 files are unavailable locally; the independent DI/EA/RR/DR reader is provisional and may require corrections after actual-data tests. The raw comparison is a separate gate with 1% relative tolerance above 1e-80 cm3/s and a diagnostic CIE table comparison. Do not certify the raw provider yet. Reference temperatures 1e4–1e7 K; no extrapolation.
- Auger: 1090 tabulated probabilities, normalized tabulation rounding, 144 sparse upward jumps on priority layout. 225 unlisted active multi-electron shell cases explicitly assigned single ionization only for the diagnostic; strict default raises. Branches use Verner 1995 subshell cross sections, not hybrid total cross sections. No Auger kinetic energy yield model yet.
- CX: supplied two-body coefficients, stationary damped iteration, explicit nonconvergence. External CHXDAT v5.2.0 parser inspected on legacy archive (204 fit segments, 171 reaction keys); no redistribution of external file, no independent physical validation. Outside-range disabling is opt-in; stiff network performance unqualified.
- Secondary: opt-in high-energy H/He partition diagnostic and explicit supplied secondary rates. No self-consistent secondary feedback from full spectral energy deposition, no net heating or thermal solve. M12.4 remains candidate until these gaps are addressed.

## Workstation commands

```bash
export PYTHONPATH="$PWD/src"
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
make -C src/chianti_tools/cpp all synth rt OPENMP=1
make -C src/chianti_tools/f90
REF=qualification/private/m12_3/workstation/chianti_rate_comparison.json
SED=qualification/private/sed_reference
python -m pytest -v tests/test_m12_4_equilibrium.py
python examples/rt_equilibrium_example.py --rate-comparison "$REF" --sed "$SED/pg1211_spectrum.dat" --threads 8
python qualification/rt/qualify_m12_4.py --rate-comparison "$REF" --sed-dir "$SED" --threads 8 --out m12_4.json
python qualification/rt/qualify_m12_4_rates.py --chianti-root ./chianti --rate-comparison "$REF" --out m12_4_raw_rates.json
python -m pytest -q -o addopts='' -o faulthandler_timeout=60
```

Raw-fit gate failures should be returned with their diagnostic JSON rather than worked around. No BlackHoleWeather rerun necessary. No production acceptance implied by the supplied-rate gates. Sphinx/LaTeX compilation and cross-platform wheel qualification not performed.

Full local native-enabled regression: 748 passed, 28 skipped, 10 existing tarfile warnings in 39.96 s. Expected workstation total 776 with the same dependencies as the accepted 754-test baseline; not yet measured. All native libraries compiled. The example also ran successfully. Local qualification used the actual evaluated reference coefficients, not the original raw database.
