# PIE effective-temperature estimators from [O III]/Hβ and He II/Hβ

This note describes the line-ratio effective-temperature estimators used by
`examples/benchmark_pie_line_ratio_dm90_apjs257.py` and the associated PIE
helpers.  The goal is to estimate a blackbody-equivalent ionizing temperature
from the observed excitation-sensitive flux ratios

$$
R_{\mathrm{O3}} = I([\mathrm{O\,III}]\,5007)/I(\mathrm{H}\beta),
$$

and

$$
R_{\mathrm{He2}} = I(\mathrm{He\,II}\,4686)/I(\mathrm{H}\beta).
$$

The default benchmark estimator is a flux-proxy PIE estimator.  It uses only
`R_O3` and `R_He2` as estimator inputs.  It deliberately does not use table13
ionic abundances or ionic fractions in the default Teff estimate, because those
can depend on aperture, shell/knot geometry, ionization stratification, and
abundance assumptions.

## DM90 comparison temperature

For comparison, the benchmark also prints the Dopita--Meatheringham excitation
class temperature.  The empirical excitation class is

$$
EC = 0.45 R_{\rm O3}, \quad R_{\rm He2}=0,
$$

for objects without He II, and

$$
EC = 5.54\,(R_{\rm He2}+0.78), \quad R_{\rm He2}>0,
$$

for objects with He II.  The empirical temperature is then

$$
\log_{10} T_{\rm eff,DM90}
= 4.439 + 0.1174 EC - 0.00172 EC^2.
$$

This value is printed only as a comparison in the PIE-proxy benchmark.  It is
not used as the default PIE temperature.

## Flux-proxy PIE model

The default estimator approximates the line ratios as scaled PIE ion fractions:

$$
R_{\rm O3}^{\rm model}
= A_{\rm O3}\, f_{\rm PIE}(O^{++};T_{\rm eff},\log U),
$$

$$
R_{\rm He2}^{\rm model}
= A_{\rm He2}\, f_{\rm PIE}(He^{++};T_{\rm eff},\log U).
$$

The constants `A_O3` and `A_He2` absorb abundance, emissivity, aperture, and
geometry effects in this flux-ratio-only estimator.  They are calibrated from
the benchmark sample and printed by the benchmark script.  This is why the
estimator is called a calibrated flux-proxy PIE estimator rather than a fully
abundance-dependent photoionization solution.

The ionization parameter is closed using the monotonic O III flux-ratio relation

$$
\log U = a + b\log_{10} R_{\rm O3},
$$

with the default coefficients

$$
a=-3.6393,\qquad b=0.21334.
$$

Weak He II detections below the default threshold

$$
R_{\rm He2}<0.02
$$

are treated as O III-only rows.  This prevents marginal He II measurements from
dominating the temperature estimate.

## Joint one-zone Teff/logU

For rows with usable He II, the joint one-zone proxy temperature is found by
minimizing the log-ratio residuals

$$
\chi^2(T_{\rm eff}) =
\left[\log_{10} R_{\rm O3}^{\rm model}
      -\log_{10} R_{\rm O3}^{\rm obs}\right]^2
+
\left[\log_{10} R_{\rm He2}^{\rm model}
      -\log_{10} R_{\rm He2}^{\rm obs}\right]^2,
$$

at the flux-closure value of `logU`.  The benchmark reports this value as

```text
PIE_Teff  -> teff
logU      -> logu
```

in programmatic output.  The upper bound is controlled by `--proxy-teff-max`
and defaults to 300000 K.  If the best solution requires a hotter temperature,
the row is marked as no reliable physical solution below the cap rather than
reporting the cap as a physical Teff.

## Split-line diagnostics

For He II rows, the benchmark also reports two one-line diagnostics:

```text
Teff_O3    -> teff_o3
Teff_HeII  -> teff_heii
```

These are computed at the same flux-closure ionization parameter used for the
joint estimator.  In the current benchmark implementation,

$$
\log U_{\rm O3}=\log U_{\rm He2}=\log U
$$

unless an explicitly requested diagnostic mode changes the closure.  The
single-line temperatures are obtained by solving

$$
R_{\rm O3}^{\rm model}(T_{\rm eff,O3},\log U_{\rm O3}) = R_{\rm O3}^{\rm obs},
$$

and

$$
R_{\rm He2}^{\rm model}(T_{\rm eff,He2},\log U_{\rm He2}) = R_{\rm He2}^{\rm obs}.
$$

`Teff_O3` and `Teff_HeII` are diagnostics.  They should not overwrite the joint
`PIE_Teff`.  If the two split-line temperatures disagree strongly, the row is
flagged as having split-line tension; this means the one-zone proxy cannot make
both lines prefer the same temperature.

## O III-only rows

For rows with no usable He II, the estimator is O III-only.  The script solves

$$
R_{\rm O3}^{\rm model}(T_{\rm eff,O3},\log U_{\rm O3}) = R_{\rm O3}^{\rm obs}
$$

using the low-temperature branch of the PIE response.  The reported `PIE_Teff`
for O III-only rows is therefore the O III-only value.  No independent He II
constraint exists for those rows, so `Teff_HeII` is not
reported.

## Optional two-zone diagnostics

The default benchmark is a one-zone Teff/logU estimator.  Optional two-zone
fallbacks are diagnostic only and are not printed by default.  Use
`--show-twozone-details` to display `logU_high` and `weight_high` columns for
those diagnostic rows.

## Implementation note: evaluation cache

The benchmark implementation caches repeated PIE proxy evaluations of the form

```text
f_ion(Teff, logU; Te, ne)
```

for the O++ and He++ proxy fractions.  This cache is an implementation detail and does not change the mathematical estimator.  It avoids recomputing the same one-zone PIE fractions during scale calibration, joint Teff minimization, and split-line diagnostics.  The command-line option `--timing` reports wall time and cache statistics, while `--no-pie-eval-cache` disables the cache for validation.

### PIE Teff solver backend selection (v0.3.83)

The ApJS 257, 58 Teff benchmark accepts `--solver python`, `--solver cpp`, or `--solver auto` for the flux-proxy PIE Teff/logU evaluations.  The default `auto` option tries the optional C++ Teff-grid backend first and falls back to the reference Python/NumPy path if the library is unavailable. Use `--solver python` to force the reference Python implementation.  The `cpp` option requests the optional `libctpie.so` backend built from `src/chianti_tools/cpp/ct_pie_backend.cpp`; `auto` tries the C++ backend and falls back to Python if the library is unavailable.  Use `--pie-cpp-lib /path/to/libctpie.so` to select a specific shared library.

Example:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat --solver auto --timing
```

The timing report prints the requested backend, effective backend, C++ fallback count, scalar cache statistics, and Teff-grid cache statistics.  The C++ backend currently accelerates optional batched proxy-model arithmetic and the existing PIE adjacent-chain kernels; the high-level branch selection, weak-HeII handling, split-line diagnostics, and status labels remain in Python.


### PIE Teff benchmark profiling and local refinement (v0.3.84)

The ApJS 257, 58 PIE Teff benchmark now disables local scalar refinement by default for faster benchmark runs.  The default solver uses the cached coarse Teff grid; enable local polishing only when needed:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat \
    --proxy-local-refine
```

The benchmark also supports coarse profiling:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat \
    --solver auto --timing --profile-timing
```

The timing report lists elapsed wall time, cache/grid statistics, the requested and effective backend, C++ fallback counts, and phase-level timers such as table reading, proxy-scale calibration, Teff-grid construction, and local scalar refinement.  Local refinement is skipped automatically when the coarse-grid minimum is on a Teff bound, since these are usually capped/no-physical-solution cases.

### PIE Teff benchmark grouped grid cache and logU profiling (v0.3.85)

The ApJS 257, 58 PIE Teff benchmark now groups rows by the rounded `(Te, ne, logU)` grid key before solving rows.  This lets the joint one-zone proxy and the split-line `Teff_O3`/`Teff_HeII` diagnostics share the same cached coarse Teff grid.  The default `--pie-cache-digits` value is now `3`, which is usually sufficient for this benchmark estimator and avoids rebuilding nearly identical grids.

Use `--profile-by-logu` to print the rounded grid keys and see which `logU` values are responsible for cache misses:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat \
    --solver auto --timing --profile-timing --profile-by-logu
```

The C++ backend remains optional.  In v0.3.85 the benchmark explicitly reports the requested/effective solver and C++ fallback count; the Python code still owns branch selection and diagnostics, while the optional backend is used only where the available compiled kernels support the requested operation.

### PIE Teff single-object lazy grids (v0.3.86)

The PIE flux-proxy benchmark now builds Teff grids lazily by default.  This matches the API/single-object workflow: only the grid needed for the current `(Te, ne, logU)` is constructed, and split-line diagnostics reuse that same grid.  The previous benchmark-wide grouped prebuild is now available only with `--prebuild-pie-grids`, which is useful for profiling full benchmark grid reuse but can delay the first printed row.

Use `--solver python|cpp|auto` to select the backend, `--timing --profile-timing` to measure runtime, and `--profile-by-logu` to list the lazy grid keys that were actually built.

### PIE Teff C++ Teff-grid kernel (v0.3.88)

The flux-proxy Teff benchmark now uses an optional C++ backend for the actual
O/He Teff-grid adjacent-chain kernel when ``--solver cpp`` or ``--solver auto``
is selected.  Python still reads atomic data and evaluates the blackbody
photoionization rate arrays, but the full Teff grid of O++ and He++ PIE
fractions is normalized in one batched call to ``ctpie_eval_ohe_teff_grid_many``.
The pure-Python path remains available with ``--solver python`` and is the
fallback used when the optional ``libctpie.so`` is unavailable.

Use timing diagnostics to confirm the backend path::

    python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
        table4.dat table6.dat table13.dat --solver auto --timing --profile-timing

The timing report prints ``solver requested``, ``solver effective``, and C++
fallback counts, plus separate timing for the C++ and Python Teff-grid kernels.


### Faster interpolated PIE Teff grid (v0.3.89)

The PIE flux-proxy Teff solver now uses a coarser default Teff grid of 40 log-spaced points instead of 120.  Accuracy is maintained by sub-grid interpolation: `[O III]`-only and He II-only diagnostics find residual sign changes and interpolate the crossing in `log10(Teff)`, while the joint `[O III] + He II` proxy fit uses a three-point parabolic interpolation around the coarse-grid residual minimum.  Local scalar refinement remains available with `--proxy-local-refine`, but is disabled by default for faster single-object/API calculations.

Use a denser grid only when needed, for example:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py table4.dat table6.dat table13.dat \
    --proxy-grid-size 120 --proxy-local-refine
```

### PIE Teff row timing and strong-HeII early split shortcut (v0.3.90)

The ApJS PIE Teff benchmark now includes `--profile-row-timing`, which prints per-object wall times after the main timing report. This is useful when one difficult object appears to pause the row-by-row output.

For strong-HeII/modest-[O III] rows, such as M 3-30, the default benchmark first computes the split-line diagnostics `Teff_O3` and `Teff_HeII`. If the He II-only diagnostic reaches the configured Teff cap while the [O III]-only diagnostic is much cooler, the joint one-zone proxy fit is skipped because the two lines do not admit a common one-zone Teff below the cap. The controls are:

```bash
--profile-row-timing
--proxy-early-split-shortcut
--no-proxy-early-split-shortcut
--proxy-early-split-dex 0.50
```

This shortcut does not change ordinary OIII-only rows or HeII rows with compatible split-line diagnostics.

## Public single-object PIE Teff API

Version 0.3.91 moves the reusable flux-proxy Teff solver into `chianti_tools.pie` so user code no longer needs to copy logic from the ApJS benchmark script.  The benchmark now acts as a validation/example driver: it reads the CDS tables, computes the DM90 comparison values, calibrates the proxy scale factors for that sample, formats the table, and reports timing.

For a direct single-object estimate, call:

```python
from chianti_tools import pie

res = pie.solve_teff_logu_flux_proxy(
    oiii_hbeta=5.509,
    heii_hbeta=0.854,
    te=10610.0,
    ne=700.0,
    scale_o3=13.292,
    scale_he2=0.96269,
    solver="auto",
)

print(res.teff, res.logu)
print(res.teff_o3, res.teff_heii)
print(res.oiii_model, res.heii_model)
print(res.success, res.status)
```

The result object is `pie.PieTeffFluxProxyResult`.  Its main attributes are `teff`, `logu`, `teff_o3`, `teff_heii`, `oiii_model`, `heii_model`, `success`, and `status`.  The split-line diagnostics `teff_o3` and `teff_heii` are evaluated at the same flux-closure `logu` as the joint estimate.  They are diagnostic constraints and do not replace the joint `teff`.

The lower-level grid evaluators are also public:

```python
f_o2, f_he2, backend, fallback = pie.eval_ohe_teff_grid(
    teff_grid,
    te=10000.0,
    ne=1000.0,
    logu=-3.4,
    solver="auto",
)
```

Use `solver="auto"` to try the optional `ct_pie_backend` C++ Teff-grid kernel and fall back to Python when the library is unavailable.  Use `solver="python"` for the reference implementation and `solver="cpp"` to require the compiled backend.

The older inverse helpers have shorter diagnostic-style aliases:

```python
pie.calc_teff_emis(...)          # old solve_teff_logu_from_o3_he2_lines(...)
pie.calc_teff_ions(...)          # old solve_teff_logu_from_o_he(...)
pie.calc_teff_twozone_ions(...)  # old solve_teff_logu_twozone_from_o_he(...)
```

A unified dispatcher is available as `pie.calc_teff(...)` with `method="flux_proxy"`, `method="emis"`, `method="ions"`, or `method="twozone_ions"`.


### v0.3.92 benchmark/API separation

The default ApJS benchmark flux-proxy path now calls the public `pie.solve_teff_logu_flux_proxy(...)` API.  Reusable solver internals such as proxy scale application, log-Teff residual interpolation, parabolic grid-minimum interpolation, OIII-only solving, HeII-only solving, and joint flux-proxy solving live in `chianti_tools.pie`.  The benchmark script keeps only benchmark-specific tasks: reading the ApJS machine-readable tables, adopting table13 abundances for the older abundance-dependent diagnostic mode, calibrating the sample proxy scale factors, formatting rows, and reporting timing/profile information.

### Hybrid Teff diagnostic from ionic abundances

`pie.calc_teff_hybrid(...)` estimates a hybrid Teff/logU solution from ionic abundances. The same method is available through the unified dispatcher as `pie.calc_teff(..., method="hybrid")`. It first predicts `[O III] 5007/Hbeta` from `O++/H+`, `Te`, and `ne`, and predicts `He II 4686/Hbeta` as well when `He++/H+` is supplied. It then calls `pie.calc_teff_emis(...)`; without `He++`, this naturally becomes an OIII-only emission-proxy Teff estimate. If the one-zone flux-proxy estimate fails and `O+`, `O++`, `He+`, and `He++` are all available, the helper uses the two-zone O/He machinery used by `pie.calc_icfs(...)` to estimate `logU_low` and `logU_high`; these ionization parameters are used to compute constrained `Teff_O3_low` and `Teff_HeII_high` estimates.

When both `logU_low` and `logU_high` are available, the final hybrid Teff is the complete two-zone summary from `Teff_O3_low` and `Teff_HeII_high`. When the ionic fallback is incomplete, the final Teff falls back to the initial split-line summary from `Teff_O3` and `Teff_HeII`; the status is labeled `hybrid_twozone_ionic_logu_incomplete_split_summary`. This mode is intended for cases where the flux-proxy one-zone estimate is incomplete or fails, such as high-excitation objects with inconsistent [O III] and He II constraints.
