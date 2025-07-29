# Cloudy O III + H I validation lines

This directory contains small Cloudy validation outputs used by
`examples/benchmark_cloudy.py`.  The benchmark is intended for line-ratio and
unit-convention checks, not for exact equality of all absolute line
emissivities.

Two Cloudy versions are included because Cloudy atomic-data choices change with
release version:

- Cloudy 17.02 reports that some ionic emission data are from CHIANTI v7.1.4.
- Cloudy 25.00 reports that some ionic emission data are from a reprocessed
  CHIANTI 10.1 database.

`chianti-tools` uses the selected CHIANTI folder directly, such as CHIANTI
11.0.2.  Therefore differences can reflect atomic-data version differences as
well as Cloudy's physical model assumptions.

## Included files

- `cloudy_o3_hydrogen.in`: Cloudy input used for both runs.
- `cloudy_o3_hydrogen_cloudy17_lines_emissivity.txt`: selected-line emissivity output from Cloudy 17.02.
- `cloudy_o3_hydrogen_cloudy17_lines.csv`: compact CSV extracted from the Cloudy 17.02 emissivity table.
- `cloudy_o3_hydrogen_cloudy25_lines_emissivity.txt`: selected-line emissivity output from Cloudy 25.00.
- `cloudy_o3_hydrogen_cloudy25_lines.csv`: compact CSV extracted from the Cloudy 25.00 emissivity table.
- `cloudy_o3_hydrogen_lines_emissivity.txt` and `cloudy_o3_hydrogen_lines.csv`: compatibility copies of the Cloudy 17.02 table.

The full Cloudy intensity outputs are intentionally not bundled because they are much larger than needed for the benchmark; the example uses compact CSV files and selected emissivity tables instead.

## Cloudy command

Run from a directory containing `cloudy_o3_hydrogen.in`:

```bash
cloudy -r cloudy_o3_hydrogen
```

or, depending on the local Cloudy installation:

```bash
cloudy.exe -r cloudy_o3_hydrogen
```

The same input file was used for the Cloudy 17.02 and Cloudy 25.00 runs.  The relevant selected-line output file is `cloudy_o3_hydrogen_lines_emissivity.txt`; in this package it is copied to versioned names before inclusion.

## Notes on the physical setup

The input file uses a one-zone, constant-temperature model with:

- `hden 3`
- `constant temperature 10000 K linear`
- `blackbody 50000 K`
- `ionization parameter -2.0`
- oxygen abundance `-3.31 log`
- selected H I and [O III] lines saved with `save lines emissivity`.

Cloudy reports cautions for this simplified model, including a heating/cooling
mismatch caused by the imposed constant temperature.  This is acceptable for the
present validation scope because the benchmark compares robust ratios such as
H-alpha/H-beta, [O III] 5007/4959, and [O III] 4363/5007.
