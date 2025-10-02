from argparse import Namespace
import importlib.util
import sys
from pathlib import Path

import chianti_tools.rc_mc as rc_mc


def _load_pb6_orl_example_module():
    path = Path(__file__).resolve().parents[1] / "examples" / "pb6_mcmc_orl_ionic_abundances.py"
    spec = importlib.util.spec_from_file_location("pb6_mcmc_orl_ionic_abundances", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_rc_mc_new_names_and_backward_aliases():
    assert hasattr(rc_mc, "RLLine")
    assert hasattr(rc_mc, "RLLineCache")
    assert rc_mc.ORLLine is rc_mc.RLLine
    assert rc_mc.ORLLineCache is rc_mc.RLLineCache
    assert rc_mc._prepare_orl_line_cache is rc_mc._prepare_rl_line_cache
    assert rc_mc._calc_orl_abundance_scalar is rc_mc._calc_rl_abundance_scalar


def test_pb6_orl_symmetric_condition_overrides():
    mod = _load_pb6_orl_example_module()
    cond = {
        "he": (5580.0, 1020.0, 1110.0, 80600.0, 79900.0, 0.0),
        "heavy": (6300.0, 3100.0, 9700.0, 80600.0, 79900.0, 0.0),
    }
    args = Namespace(
        he_temperature=9000.0,
        he_temperature_err=500.0,
        he_density=3000.0,
        he_density_err=250.0,
        heavy_temperature=10000.0,
        heavy_temperature_err=600.0,
        heavy_density=5000.0,
        heavy_density_err=1000.0,
    )
    out = mod._apply_condition_overrides(cond, args)
    assert out["he"] == (9000.0, 500.0, 500.0, 3000.0, 250.0, 250.0)
    assert out["heavy"] == (10000.0, 600.0, 600.0, 5000.0, 1000.0, 1000.0)

def test_pb6_orl_default_condition_mode_uses_table10_paper_values():
    mod = _load_pb6_orl_example_module()
    cond = mod._read_orl_conditions(None, None, mode="table10")
    assert cond["he"] == (5580.0, 1110.0, 1110.0, 1800.0, 400.0, 400.0)
    assert cond["heavy"] == (5580.0, 1110.0, 1110.0, 1800.0, 400.0, 400.0)


def test_pb6_orl_table7_table8_mode_keeps_previous_diagnostic_fallbacks():
    mod = _load_pb6_orl_example_module()
    cond = mod._read_orl_conditions(None, None, mode="table7-table8")
    assert cond["he"] == (5580.0, 1020.0, 1110.0, 80600.0, 79900.0, 0.0)
    assert cond["heavy"] == (6300.0, 3100.0, 9700.0, 80600.0, 79900.0, 0.0)

