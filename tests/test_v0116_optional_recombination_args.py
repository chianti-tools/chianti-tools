from __future__ import annotations

import inspect
from chianti_tools import rc


def test_recombination_data_args_are_optional():
    checks = {
        rc.calc_emiss_he_i_rl: "he_i_aeff_data",
        rc.calc_abund_he_i_rl: "he_i_aeff_data",
        rc.calc_emiss_he_ii_rl: "he_ii_aeff_data",
        rc.calc_abund_he_ii_rl: "he_ii_aeff_data",
        rc.calc_emiss_c_ii_rl: "c_ii_rc_data",
        rc.calc_abund_c_ii_rl: "c_ii_rc_data",
        rc.calc_emiss_c_iii_rl: "c_iii_rc_data",
        rc.calc_abund_c_iii_rl: "c_iii_rc_data",
        rc.calc_emiss_n_ii_rl: "n_ii_rc_data",
        rc.calc_abund_n_ii_rl: "n_ii_rc_data",
        rc.calc_emiss_n_iii_rl: "n_iii_rc_data",
        rc.calc_abund_n_iii_rl: "n_iii_rc_data",
        rc.calc_emiss_o_ii_rl: "o_ii_rc_data",
        rc.calc_abund_o_ii_rl: "o_ii_rc_data",
        rc.calc_emiss_ne_ii_rl: "ne_ii_rc_data",
        rc.calc_abund_ne_ii_rl: "ne_ii_rc_data",
    }
    for func, param in checks.items():
        sig = inspect.signature(func)
        assert sig.parameters[param].default is None


def test_simple_recombination_example_exists():
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    assert (root / "examples" / "simple_recombination.py").exists()
