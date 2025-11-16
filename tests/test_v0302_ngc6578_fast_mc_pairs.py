
import importlib.util
from pathlib import Path

import numpy as np


def _load_example():
    path = Path("examples/ngc6578_mcmc_orl_plasma_diagnostics.py")
    spec = importlib.util.spec_from_file_location("ngc6578_mcmc_orl_plasma_diagnostics", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_normalise_flux_dict_accepts_mc_pairs():
    mod = _load_example()
    waves, observed, sigma = mod._normalise_flux_dict(
        {6151.43: (0.03, 0.005), 6461.95: (0.127, 0.010)},
        min_error_fraction=0.05,
    )
    assert np.allclose(waves, [6151.43, 6461.95])
    assert np.allclose(observed, [0.03, 0.127])
    assert np.all(sigma > 0)


def test_normalise_flux_dict_accepts_table_triples():
    mod = _load_example()
    _waves, observed, sigma = mod._normalise_flux_dict(
        {6151.43: (0.03, 0.010, 0.012), 6461.95: (0.127, 0.008, 0.009)},
        min_error_fraction=0.05,
    )
    assert np.allclose(observed, [0.03, 0.127])
    assert np.allclose(sigma, [0.011, 0.0085])
