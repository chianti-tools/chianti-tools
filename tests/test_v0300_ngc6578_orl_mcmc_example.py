
import importlib.util
from pathlib import Path


def test_ngc6578_orl_mcmc_example_importable():
    path = Path("examples/ngc6578_mcmc_orl_plasma_diagnostics.py")
    spec = importlib.util.spec_from_file_location("ngc6578_mcmc_orl_plasma_diagnostics", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    assert "C II" in module.DIAGNOSTICS
    assert "O II" in module.DIAGNOSTICS
    assert "N II" in module.DIAGNOSTICS
    assert module.DIAGNOSTICS["O II"]["waves"] == [4477.90, 4491.23, 4602.13, 4661.63, 4890.86]
    assert module.DIAGNOSTICS["N II"]["waves"] == [4432.73, 4788.13, 5676.02, 5686.21, 5927.81, 5941.65]
