# Reproducible ionization and radiative transfer workflows

The v0.6.15 scientific baseline is a **post-processing** toolkit. Choose a model
and report its support separately from numerical convergence. All examples
below keep hydrodynamic density, temperature, and velocity fixed unless an
explicit local thermal equilibrium pathway is selected.

## Governing equations and units

For element $Z$, charge $q$ and abundance $A_Z=n_Z/n_H$, use ionic number
fractions $f_{Zq}$ (not mass fractions). Populations and electron density obey

$$
\sum_{q=0}^{Z}f_{Zq}=1,\qquad
n_e=n_H\sum_Z A_Z\sum_{q=0}^{Z}q f_{Zq}.
$$

At fixed temperature, stationary populations obey a rate network

$$
0=\sum_{p\ne q} f_{Zp}R_{p\to q}-f_{Zq}\sum_{p\ne q}R_{q\to p}.
$$

Adjacent ionization rates are $n_e C_q+\Gamma_q$ and recombination rates
$n_e\alpha_q$. CIE uses zero external photoionization; PIE includes a specified
radiation field and may also include collisional processes. The explicit
branch-aware network supports selected multielectron jumps and supplied
charge exchange/secondary terms. Do not count a multielectron jump as a
second absorbed photon. Prescribed NEI instead reads snapshot fractions;
it does **not** integrate this time-dependent network.

| Quantity | CGS unit |
|---|---|
| Temperature, density | K, cm$^{-3}$ |
| Collisional / recombination coefficients | cm$^3$ s$^{-1}$ |
| Ionization frequency | s$^{-1}$ |
| Length, cross section, opacity | cm, cm$^2$, cm$^{-1}$ |
| Photon rate, energy luminosity | photons s$^{-1}$, erg s$^{-1}$ |
| Volumetric heating / cooling, emissivity integrated over angles | erg cm$^{-3}$ s$^{-1}$ |
| Frequency, velocity | Hz, cm s$^{-1}$ |

The local photoionization frequency for cross section $\sigma_q$ and
angle-integrated photon field is

$$
\Gamma_q=\int_{\nu_q}^{\infty}\frac{4\pi J_\nu}{h\nu}\sigma_q(\nu)\,d\nu.
$$

Here $J_\nu$ is angle-averaged energy intensity, per steradian. Direct
radial photon luminosity $Q_g$ in group $g$ follows

$$
Q_{g,i+1}=Q_{g,i}\exp(-\tau_{g,i}),\qquad
\tau_{g,i}=\kappa_{g,i}\Delta r_i.
$$

For a spherical surface at positive radius, the direct flux is
$Q_g/(4\pi r^2)$; shell absorption is the luminosity difference, divided
by the shell volume for a volumetric rate. Per-group incident equals
escaped plus absorbed in the direct-only case. Carry the energy moment
separately: photon closure does not prove energy closure or atomic accuracy.

For a ray segment with constant coefficients, the formal intensity solution is

$$
I_{\rm out}=I_{\rm in}e^{-\tau}+j\,\Delta s\frac{1-e^{-\tau}}{\tau}.
$$

The zero-opacity limit is $I_{\rm in}+j\Delta s$. Here $j$ is an emission
coefficient in intensity units per cm, not automatically the angle-integrated
volume emissivity. Geometry, spectral and support masks are part of the result.
Thermal balance, when requested and within its supplied rate domain, solves
$\mathcal H-\mathcal C=0$ locally. This does not advance hydro or guarantee
a stable or unique equilibrium.

## Small runnable examples

From a source checkout with NumPy and Matplotlib installed:

```bash
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
export PYTHONPATH="$PWD/src"
export CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
python examples/scoped_rt_workflows.py --library "$LIB" --out-dir example-scoped
```

The script uses a manufactured hydrogen-only rate network and fixed
opacities, not a CHIANTI atomic-data validation or a hydrodynamic input.
It exercises the actual APIs: `IonLayout`, `solve_equilibrium` (CIE and
PIE), `PlasmaState` (prescribed NEI), `SphericalShellGrid` and
`transport_photons` (1D radial direct), and `LeafMesh`, `LeafIndex`,
`trace_ray`, `CellField`, `formal_transfer` (a direct ray in 3D).
It checks analytic stationary H fractions, charge, attenuation and budgets,
then writes JSON and EPS/PDF/PNG. No external atomic files are required.
For a database CIE example, see `examples/cie_ion_fraction.py`; obtain
CHIANTI data first and use the version appropriate to the comparison.

```{figure} ../generated/m12153-scoped-example.png
:width: 100%
:alt: Manufactured CIE PIE NEI fractions and radial and Cartesian direct attenuation.

Illustrative supplied-rate hydrogen fractions, radial photon transmission and
a Cartesian direct ray with two opacity groups. NEI is prescribed, not evolved.
```

## Simulation acquisition and production workflows

**BlackHoleWeather (BHW).** Obtain the original, authorized RHDF output
`high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf` from the
simulation owner/maintainer. No public download location is established
here. Do not replace it with an unrelated snapshot or redistribute it.
The expected SHA-256 is
`ba35219f3352d3ecfa1ca2b365a385f102a4110d21c9c79ccdb206a56dffda0a`.
Use the bundled shape `examples/sed/pg1211_spectrum.dat` with the
documented 1–1000 Ryd luminosity normalization, the original mixture, and
CHIANTI 11.0.2 for the historical reference. Follow
`examples/bhw_uniform64/README.md` and `reference_inputs.json` in that
directory for exact files, checksums, frozen full-33 lines, installation
and preflight. For example, inspect inputs before starting any computation:

```bash
export SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
export SED="$PWD/examples/sed/pg1211_spectrum.dat"
sha256sum "$SNAP" "$SED"
```

Retain known/approximate/unsupported emission and nuclear-source masks;
do not silently set missing support to zero. Reuse existing hydro and
authenticated stage files. Larger jobs require a fresh resource forecast
and prior authorization for many-hour runs. No full native snapshot RT
completion is implied by the 4096-leaf targeted pilot.

**Superwind.** Acquire the matched Athena++ PRIM/UOV outputs, original
Athena++ input, abundance table and stellar SED from the benchmark
maintainer. Use a single directory, e.g. `../superwind-1d-benchmark`.
For the accepted M12.14.2 case, the expected files and identity checks are:

```bash
export WORKSTATION="$PWD/../superwind-1d-benchmark"
D=runs/production/nei_pie_rt
sha256sum "$WORKSTATION/$D/superwind.prim.00020.athdf" \
  "$WORKSTATION/$D/superwind.uov.00020.athdf" \
  "$WORKSTATION/inputs/nei_pie_rt.in" \
  "$WORKSTATION/atomic/abundances.dat" \
  "$WORKSTATION/atomic/pie_rates/fixed_pie_sed_slice.spectrum1"
```

The accepted primary pair is identified by content, not directory name:
PRIM `9cdebc0ed2d92058a602c68165351e9f389b9f8920f373f56ffd9aa3b466c501`
and UOV `f36ed3a5b3596d0137e70a818a5b3eb6fcab3522f993da5a7343b3f256c112f0`.
The expected configuration, abundance and SED hashes are in
`chianti_tools.rt.application_integration.COMMON_INPUTS`.
The other known pair is distinct; never mix outputs. The second-pair
comparison is deferred. The matched reference used 128 shells over
1–16.5625 pc, ten-element prescribed NEI and H/He/O equilibrium comparisons
at fixed hydro temperature. No NEI evolution was performed.
Use the documented reader `chianti_tools.rt.superwind_state.read_superwind_state`
and explicit prescribed state or direct radial workflows. The private
M12.14.2 qualification is historical evidence, not a required example run.

## Display labels and observer products

Use `chianti_tools.synth.line_labels.format_line_label(identifier)` for
registered line display names and `format_line_text(text)` for labels in
plots or legends. Unknown IDs are unchanged. These helpers never modify
scientific wavelengths, file keys, powers or support masks. Keep line ratios
undefined when the denominator is zero or unsupported; report support
fractions, missing emission budgets and uncertainty separately. PV and
moment maps have finite velocity-window and geometric support limitations.

## Validity and nonpassing gates

The independent M12.15.2 scope review accepted the evidence chain, not
arbitrary parameter coverage. The following distinctions matter:

- **1D direct RT**: radial spherical attenuation plus scoped fixed-temperature
  coupled PIE; separately, manufactured static plane-parallel columns
  support selected diffuse/scattering processes. Independent columns are
  not a general multidimensional diffuse field.
- **3D direct RT**: ray geometry and direct frequency-dependent transfer,
  fixed-temperature PIE and observer diagnostics within qualified domains.
  General self-consistent multidimensional diffuse PIE/RT, radiation
  hydrodynamics and hydrodynamic backreaction are not implemented/qualified.
- Spatial, angular and spectral refinement results are case-specific.
  Earlier nonpassing global convergence gates remain nonpassing.
  A production-proxy speedup is not universal parallel scaling; resource
  envelopes and restart evidence apply only to their tested workload.
- Rate support, missing recombination links, approximate high-temperature
  continuations, limited line/cascade coverage and model-specific channels
  are not eliminated by arithmetic closure. Cloudy/XSTAR discrepancies
  and the external XSTAR RSS exception remain explicit; independent-code
  comparisons are not forced agreement.
- The Superwind second-pair comparison and larger BHW production runs are
  deferred. Publication of the bounded scientific methods is distinct
  from final maintainer approval, data rights and package release gates.

The private M12.15.2 acceptance inventory remains the authoritative
quantitative record. See the scientific scope page and the API reference
for additional context; no previously accepted numerical campaigns are
required to reproduce the manufactured example above.
