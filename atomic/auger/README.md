# Kaastra & Mewe (1993) Auger and fluorescence data

Kaastra, J. S., & Mewe, R. (1993), *X-ray emission from thin plasmas. I. Multiple Auger ionisation and fluorescence processes for Be to Zn*, A&AS **97**, 443–482. ADS bibcode `1993A&AS...97..443K`; CDS catalogue `J/A+AS/97/443` ([catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+AS/97/443)). The original CDS `ReadMe`, `table2` and `table3` supplied by the user are preserved unchanged. The supplementary inputs (`ReadMe`, `table3`) are restored from the maintainer archive; redistribution review remains pending. Table2 remains the existing frozen package input.

## Table 2 (electron distribution)

1090 records of 76 characters, with one-based inclusive byte positions:

| Bytes | Field | Meaning |
|---|---|---|
| 1–2 | Z | Atomic number |
| 3–5 | st | Initial ionization stage (neutral = 1) |
| 6–7 | s | Initial vacancy (1–7: K, L1, L2, L3, M1, M2, M3) |
| 8–14 | I | Lotz vacancy ionization energy (eV) |
| 15–21 | EA | Mean total kinetic energy of Auger electrons per vacancy (eV), excluding primary electron |
| 22–25 | epsilon | Signed discrepancy multiplied by 1000 |
| 27–76 | PrEj1–PrEj10 | Ten five-character integer probabilities multiplied by 10000; total electron count includes primary |

`rt.AugerProbabilities(path).rows[(Z,q,s)]` retains the original rounding-normalized probability arrays; `q=st-1`. New immutable `records[(Z,q,s)]` gives `AugerRecord` with threshold, mean Auger energy and signed discrepancy. Epsilon is dimensionless; retain `epsilon_milli` as printed. No change to charge branching or Verner cross sections. Original Lotz thresholds are not interchangeable with Verner thresholds.

The KM93 equations (5)–(7) specify ideal closure I = EA + Ephotons + Eion, discrepancy epsilon = (EA + Ephotons + Eion)/I - 1, and optional corrected EA = EA - epsilon*I. The correction is exposed as an **unclipped diagnostic only**; 29 actual records produce negative corrected energies. It is not used for heating or secondary electrons. KM93 notes discrepancies up to ~70% for some M-shell vacancies, and cautions that fluorescence energies may differ by several percent from higher-accuracy data. Mean total Auger energy cannot reconstruct individual electron energies for nonlinear FS10 deposition.

## Table 3 (fluorescence yields; M12.4i.2)

11732 records of 30 characters. Initial Z, st, s (three characters each), Delta (three; Auger electrons emitted before the photon), il (three; line identifier 1–22), photon energy (eight, eV), omega (seven; photons per vacancy, already normalized in the electronic CDS table). Do not divide the CDS decimal yields by 10000. The emitting stage is st+Delta+1, not necessarily the final charge. Use `rt.FluorescenceYields(path)`: immutable records indexed by (Z,q,s,Delta,il), grouped tuples by (Z,q,s). `mean_photon_number` and `mean_energy_eV` sum the original yields and yield-weighted energies. Missing vacancies raise KeyError. Actual coverage: 1440 vacancies, 1055 shared with table2, 385 fluorescence-only, 35 table2-only. 85 individual yields exceed one; do not normalize. No fluorescence transport or heating is computed. See original `ReadMe` for format.

## Reproducibility

In the private development archive, run `python qualification/rt/qualify_m12_4i1.py --out m12_4i1.json` with `PYTHONPATH=src` from package root. No CHIANTI data or native library required for this metadata audit. The SHA-256 manifest below records the supplied original bytes.
cc286e99e37f919b8096b74cae5cf5a4fb22f698c8efb37bcaae36765de64185  atomic/auger/ReadMe
80a7898f8e66c96434b21743ef9add26cc50c61d58e2b47d559ed3adfd8ed913  atomic/auger/table2
5cede26e567ea6434fb4a13a023c169654d31b3132394b7ede20c55a8410c3c2  atomic/auger/table3

In the private development archive, run `python qualification/rt/qualify_m12_4i2.py --out m12_4i2.json` for the nine-gate fluorescence audit.

## M12.4i.3 energy kernels

Use `rt.IonizationPotentials(chianti_root)` and `rt.RelaxationEnergyKernels.prepare(data, auger, fluorescence, potentials, layout, grid)`. The ionic energy comes from CHIANTI successive ground-state potentials and the existing charge-transition cross sections. The known fluorescence energy uses original table3 yields and the same 1:2 statistical fine-structure weights as the Auger branching. Explicit `missing_auger='single'` and `missing_fluorescence='partial'` allow diagnostic evaluation of incomplete datasets; the default is strict. Missing event masks and their union are returned. The signed residual after ionic potential and known fluorescence is not an Auger-electron or heat estimate. For neutral Fe K, the V95 threshold is 7124 eV, ionic potential 284.030003 eV and fluorescence 2252.43645 eV, leaving 4587.533547 eV before Auger kinetic energy. The original published 4661.6 eV Auger energy would overdraw that mixed-source budget by 74.066453 eV. Negative differences are not clipped; 69 complete mapping components show negative pre-Auger residuals in the H–Zn audit. The individual Auger-electron spectrum remains unavailable.


### M12.4i.4: Explicit Auger-energy prescriptions

`rt.AugerEnergyKernels.prepare(data, auger, relaxation, prescription="tabulated", invalid="raise")` selects mean kinetic energies per vacancy. The alternative `km93_corrected` uses the signed KM93 equation (7), while `energy_balance` uses the Verner threshold minus CHIANTI ionic potential and known KM93 fluorescence energies (a mixed-source approximation assuming no remaining excitation for Auger-producing vacancies). All require complete data and nonnegative candidate and residual energies. The mean multiplicity is the expectation of ejected electrons minus one. Positive energy with zero Auger multiplicity is rejected. For a one-electron ion, the candidate is zero. There is no clipping or automatic fallback; even small negative residuals are retained and rejected. `invalid="partial"` explicitly excludes rejected components from the accepted kinetic kernel, while retaining the per-vacancy signed diagnostics, rejected event rates and rejected binding power. Missing power is unknown rather than physical zero. `volume_rates` returns accepted Auger kinetic power, not heat; the residual is signed. No change to the established charge branching or FS10 deposition. Individual electron spectra and deposition remain pending.

```python
kinetic = rt.AugerEnergyKernels.prepare(
    data, auger, kernels,
    prescription="energy_balance", invalid="partial",
)
result = kinetic.volume_rates(state, field, threads=8)
print(result.auger_power, result.rejected_events)
```

M12.4i.5 evaluates the FS10 energy deposition for each accepted mean Auger electron energy (selected total kinetic energy divided by expected Auger multiplicity), multiplying by the same multiplicity and vacancy weight. This is an explicitly approximate spectral treatment, not an individual electron cascade. Rejected components do not contribute deposited kinetic power; their event and binding-energy diagnostics remain accessible. See the user guide and `rt.FS10AugerKernels`.

### M12.4i.6 — Line-resolved fluorescence

`rt.FluorescenceLineKernels` evaluates the original Table 3 expected photon yields with the accepted Verner95 group cross sections and the same KM93 statistical fine-structure mapping as the relaxation-energy ledger. The result preserves initial vacancy `(Z,q,s)`, Auger-before-emission count `delta`, transition ID and emitting charge `q+1+delta`. Approximate energies are retained, not replaced by modern line lists. Line photon emissivities and integrated energy emissivities are reported separately; no unknown vacancy emission is filled with zero. The explicit partial policy reports missing absorption events. Identical energies are merged only when depositing into spectral bins, with independent photon/energy budgets and explicit out-of-band losses. No data bytes, cascade probabilities, or redistribution policy have changed.

## Inventory preservation (D5e.5d)

Original numerical and source files, descriptions, and historical qualifications remain unchanged. This documentation update does not expand the data validity or resolve redistribution permissions.

## Direct-file SHA-256 inventory

```text
b7bfe01a69ed8e628fdbc2a1751698c15614bed1be29f2f1b8b1894b82fe888f  1993A&AS...97..443K.pdf
cc286e99e37f919b8096b74cae5cf5a4fb22f698c8efb37bcaae36765de64185  ReadMe
80a7898f8e66c96434b21743ef9add26cc50c61d58e2b47d559ed3adfd8ed913  table2
5cede26e567ea6434fb4a13a023c169654d31b3132394b7ede20c55a8410c3c2  table3
```
