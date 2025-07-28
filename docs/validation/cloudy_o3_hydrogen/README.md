# Cloudy O III + H I validation lines

This directory contains a small Cloudy 17.02 validation run used by
`examples/benchmark_cloudy.py`.  The benchmark is intended for line-ratio and
unit-convention checks, not for exact equality of all absolute line
emissivities.

Cloudy 17.02 reports that some ionic emission data are from CHIANTI v7.1.4.
`chianti-tools` uses the selected CHIANTI folder directly, such as CHIANTI
11.0.2.  Therefore differences can reflect atomic-data version differences as
well as Cloudy's physical model assumptions.

## Included files

- `cloudy_o3_hydrogen.in`: Cloudy input used for the run.
- `cloudy_o3_hydrogen_lines_emissivity.txt`: Cloudy's selected line emissivity output.
- `cloudy_o3_hydrogen_lines.csv`: compact CSV extracted from the emissivity table.

The full Cloudy intensity output is intentionally not bundled because it is much larger than needed for the benchmark; the example uses the compact CSV and selected emissivity table instead.

## Cloudy command

Run from a directory containing `cloudy_o3_hydrogen.in`:

```bash
cloudy -r cloudy_o3_hydrogen
```

or, depending on the local Cloudy installation:

```bash
cloudy.exe -r cloudy_o3_hydrogen
```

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
