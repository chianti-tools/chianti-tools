# Dielectronic recombination

- `hdr.dat`, `hdr.txt`: high-temperature fits (167 records), S. M. V. Aldrovandi & D. Pequignot (1973), A&A **25**, 137; J. M. Shull & M. Van Steenberg (1982), ApJS **48**, 95; M. Arnaud & R. Rothenflug (1985), A&AS **60**, 425. Original field description is retained (its label 'radiative' is misleading).
- `ldr.dat`, `ldr.txt`: low-temperature DR (25 records), H. Nussbaumer & P. J. Storey (1983), A&A **126**, 75; (1986), A&AS **64**, 545; (1987), A&AS **69**, 123. Low-temperature polynomial is not used at GK temperatures.
- `badnell_dr_2023.dat`: exact supplied C25 member dated 20230512, N. R. Badnell. 1,319 paired coefficient/energy state rows, 387 ground-state rows. See [author DR fits and formula](https://www.apap-network.org/DATA_AS/DR/) and Badnell et al. (2003), A&A **406**, 1151 ([ADS](https://ui.adsabs.harvard.edu/abs/2003A%26A...406.1151B/abstract)), for the database methodology. Exact ion-by-ion bibliographic mapping of the 2023 compilation remains pending.

DR fit form is T^(-3/2) times the sum of C_i exp(-E_i/T); energies in K for this file. Signed C_i are retained, not clipped. The 2023 table is inventory-only; it does not replace historical HDR in D5e6e/f. Redistribution clearance pending.

## Direct-file SHA-256 inventory

```text
a43736b3c9fcc255c44312d3752c91304f8d6986feeeab85e32a0675d33186e9  badnell_dr_2023.dat
81780904ce47e46856e617c8a0e5d93aee1f7eb6613e508064d803e38a58c26d  hdr.dat
9497bf3e30295b91a966000739501acd1af834ded3dc8b0ec88b3165391226c8  hdr.txt
ce7e49208d5fcefed89b7433eda7eee283557b7f360bbb837c185133757c0f68  ldr.dat
58a1d7523a8bcc9a2b3f8658cf26da214768660345c4b613cd33ed3e8050d300  ldr.txt
```
