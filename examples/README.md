# chianti-tools examples

These examples cover the main public features discussed during development.

## Data setup

Use bundled downloads:

```bash
python examples/download_data.py
```

or set external data roots:

```bash
export CHIANTI_ROOT=/path/to/chianti
export RC_ROOT=/path/to/rc_data
```

## Core CHIANTI readers

```bash
python examples/read_o3.py
python examples/atomneb_compatible_omij.py
```

## CEL diagnostics and n-level atom calculations

```bash
python examples/equib_like_diagnostics.py
python examples/temperature_density_abundance_examples.py
python examples/diagnostics_o3.py
```

## Recombination lines

```bash
python examples/simple_recombination.py
python examples/equib_like_recombination.py
python examples/vectorized_recombination.py
python examples/he_wavelength_sources.py
```

`simple_recombination.py` uses the concise auto-loading API.

`equib_like_recombination.py` shows explicit data-object style similar to pyEQUIB.

`vectorized_recombination.py` shows list/NumPy-array wavelength inputs.

`he_wavelength_sources.py` prints available He I and He II wavelengths for selected sources.

## Generic recombination and reddening

```bash
python examples/generic_recombination_dispatch.py
python examples/reddening_extinction.py
```
