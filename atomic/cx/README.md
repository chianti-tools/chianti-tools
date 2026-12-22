# Charge-exchange atomic data

This directory contains charge-transfer rate-coefficient fits for collisions of ions with neutral and singly ionized hydrogen and helium. These coefficients are used by `chianti_tools.rt.ChargeExchangeFits` for coupled ionization equilibrium (CIE+PIE) and are intended for future NEI applications.

## Data file and provenance

- `CHXDAT.txt`: MAPPINGS charge-transfer compilation, internal version **5.2.0** (`Charge Transfer Data v5.2.0`).
- Original MAPPINGS data location: `ionisation/CHXDAT.txt`.
- Local file SHA-256: `b239065f0d1d974471806fd0c2b22b9164df3b2aefd6bbbbe97e8ec3f18fd69b`.

The supplied file contains four active reaction sequences:

| Sequence | Fit segments |
| --- | ---: |
| H I charge-transfer recombination | 86 |
| He I charge-transfer recombination | 96 |
| H II charge-transfer ionization | 14 |
| He II charge-transfer ionization | 8 |
| Total | 204 |

There are 171 distinct reactions; some have multiple temperature segments. The disabled-reaction appendix is not an active data sequence. The file header records a correction to the sign of the Co V fit parameter `d` and the removal of a neutral-iron ionization coefficient following Cloudy 2013.

## References

- Kingdon, J. B., & Ferland, G. J. (1996), *Astrophysical Journal Supplement Series*, **106**, 205, “Rate Coefficients for Charge Transfer between Hydrogen and the First 30 Elements.” [DOI](https://doi.org/10.1086/192335). Principal reference for the hydrogen charge-transfer compilation and the KF fitting convention.
- Arnaud, M., & Rothenflug, R. (1985), *Astronomy and Astrophysics Supplement Series*, **60**, 425, “An updated evaluation of recombination and ionization rates.” [ADS](https://ui.adsabs.harvard.edu/abs/1985A%26AS...60..425A/abstract). The CHXDAT header specifically identifies this fitting convention for He II ionization.
- Stancil and collaborators, *Charge Transfer Calculations and Database for Astrophysics*, [NASA NTRS 20030058912](https://ntrs.nasa.gov/citations/20030058912). The ORNL/UGA database is a source of later charge-transfer calculations; the [MAPPINGS IV release history](https://mappings.anu.edu.au/code/miv.html) explicitly documents Kingdon/Stancil/ORNL updates.
- [MAPPINGS V documentation: repository directory structure](https://mappings-v.readthedocs.io/en/latest/repo_structure.html), which identifies CHXDAT as a charge-exchange data file.

These are compilation-level references. The supplied file has no row-by-row bibliography, so the original source of every coefficient has not been independently established. Use the original MAPPINGS distribution and individual atomic publications to resolve reaction-specific provenance. Redistribution permissions for the supplied data have not been independently verified; do not assume the chianti-tools software license applies to these data.

## Rate-coefficient conventions

Let `t4 = T / 1e4 K`. The temperature bounds in each record are base-10 logarithms of temperature in kelvin. The spectroscopic stage is `q + 1`, where `q` is ionic charge. The last column `e4` is the energy defect in units of `k_B * 1e4 K`, not eV.

H I and He I charge-transfer recombination (KF convention):

```text
k_rec(T) = 1e-9 * a * t4**b * [1 + c * exp(d*t4)]
```

H II charge-transfer ionization (KF convention):

```text
k_ion(T) = 1e-9 * a * t4**b * [1 + c * exp(d*t4)]
           * exp(-max(e4, 0)/t4)
```

He II charge-transfer ionization (Arnaud–Rothenflug convention):

```text
k_ion(T) = 1e-9 * a * t4**b * exp(-c*t4)
           * exp(-max(e4, 0)/t4)
```

All rate coefficients are in cm^3 s^-1. The `d` parameter is ignored in the He II ionization expression. The energy defect does not enter the recombination coefficient in this implementation.

For a reaction `X(q+) + Y(p+) -> X((q-1)+) + Y((p+1)+)`, the event rate is `k(T) * n_Xq * n_Yp` in cm^-3 s^-1. Both reactants and products must be updated to conserve each element and total ionic charge. Charge transfer does not directly create free electrons. Thermal energy accounting of reaction defects is not implemented by the rate reader.

## Usage

```python
from chianti_tools import rt

layout = rt.IonLayout((1, 2, 6, 7, 8, 10, 12, 14, 16, 26))
cx = rt.ChargeExchangeFits("atomic/cx/CHXDAT.txt")

reactions, coefficients, valid, diagnostics = cx.evaluate(
    layout,
    [1e4, 1e5],
    outside="zero",
    invalid="zero",
    return_diagnostics=True,
)
```

Each reaction key is `(Z_rec, q_rec, Z_ion, q_ion)`; the first species loses one unit of charge and the second gains one. `coefficients` and `valid` are indexed by temperature and reaction. `outside="raise"` and `invalid="raise"` are the default strict policies. The explicit `"zero"` options disable unsupported evaluations for diagnostics and do not establish that the actual physical coefficient vanishes. Missing reactions are not inferred or automatically reversed.

For coupled equilibrium, pass `charge_exchange=cx` to `rt.solve_coupled_equilibrium`; corresponding validity options are `cx_outside` and `cx_invalid`.

## Known limitations and qualification

M12.4g identifies two fits with negative coefficients within their stated ranges:

| Reaction | Negative within fit range below approximately |
| --- | ---: |
| Mg+ + H+ -> Mg2+ + H | 1569.52 K |
| Fe3+ + H -> Fe2+ + H+ | 803.90 K |

The coefficients are retained unchanged. Strict evaluation rejects these values; the diagnostic zero policy records their invalidity. Reliable replacement fits are needed for cold-gas applications. No extrapolation outside the declared temperature ranges is performed.

The v0.6.3 M12.4g workstation qualification passed 19/19 numerical gates and the full regression passed 815 tests. This qualifies the implementation for the tested network and explicit validity policies, not the physical completeness of the underlying data or agreement with Cloudy/XSTAR. Charge-exchange line emission and reaction-defect heating/cooling require additional modeling.

## Inventory preservation (D5e.5d)

Original numerical and source files, descriptions, and historical qualifications remain unchanged. This documentation update does not expand the data validity or resolve redistribution permissions.

## Direct-file SHA-256 inventory

```text
b239065f0d1d974471806fd0c2b22b9164df3b2aefd6bbbbe97e8ec3f18fd69b  CHXDAT.txt
```
