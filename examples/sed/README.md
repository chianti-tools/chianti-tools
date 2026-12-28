# Shared spectral energy distributions

These inputs are shared by the BlackHoleWeather and other radiation,
photoionization and radiative-transfer examples.

## PG 1211+143

`pg1211_spectrum.dat` is the original maintainer-supplied 40-point
relative spectral shape used in the frozen BlackHoleWeather reference
calculation. The first line is the sample count; subsequent rows contain
frequency (Hz) and frequency times flux density (nu F_nu, arbitrary
normalization). The frozen file is byte-identical to the original, but is excluded from the public release. Supply an authorized local copy or your own SED.

SHA-256: `ff15f3dcb89b8109436a136ef770d76dc09b4c3f6aca41e7dab0c466c144e75f`.

From the source checkout:

```python
from chianti_tools import rt

sed = rt.SED.from_shape(
    "examples/sed/pg1211_spectrum.dat",
    format="nu_nuFnu",
    ionizing_luminosity_erg_s=1.567e45,
)
```

The luminosity sets the energy integral over 1–1000 Ryd by default
and is not inferred from the tabulated amplitude. The original BHW
reference uses 1.567e45 erg/s; choose another explicit luminosity for
a different physical model. Do not interpret the file as absolute
luminosity or extrapolate beyond the supported spectrum.

Original scientific attribution and redistribution terms must be
confirmed with the maintainer before a public release.
