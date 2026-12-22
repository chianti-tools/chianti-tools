# Collisional ionization

- `cfit.dat` (406 fits), `cfit.txt` (field descriptions), `cfit.f` (original implementation): G. S. Voronov (1997), *A practical fit formula for ionization rate coefficients of atoms and ions by electron impact: Z = 1–28*, ADNDT **65**, 1–35, [DOI](https://doi.org/10.1006/adnd.1997.0732).
- `high_temperature_scaling.dat`: 465 charge-indexed ratios captured from CLOUDY C25.00 `source/atmdat_adfa.cpp`, DereRatio. The source identifies the ratio of Dere (2007), A&A **466**, 771–781, [ADS](https://ui.adsabs.harvard.edu/abs/2007A%26A...466..771D/abstract), to the Voronov/Dima rates in abundant-ion regions. This is a reference extraction, not a new independent fit.

The high-temperature model uses the existing Voronov formula multiplied by the captured ratio. Model bounds 1e9–1e10 K are policy limits, not a physical validation of the extrapolated rates. Use the explicit D5e6f private manifest loader. No CLOUDY installation required. The original coefficient table is restored; redistribution and independent-derivation review remains pending.

## Direct-file SHA-256 inventory

```text
470ea3078c64159eece6a469314dde2356e2d6ccaf618f4eaecb46649d61a5cd  cfit.dat
7fe7d78c25166084041bea58bb55c2fcc6ad724fba8432c167cf044e6eb1bcc1  cfit.f
5b12dc3b4b546ef863216d57df7d64c81a553cc5eb32a8cf2d3d275d4158f9ef  cfit.txt
849eff429686453c2d11a45b054781a5f9b6ae6fc924a7781e3d64501bfbfe94  high_temperature_scaling.dat
```
