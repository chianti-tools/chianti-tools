from pathlib import Path

from chianti_tools import pie

ROOT = Path(__file__).resolve().parents[1]
ATOMIC = ROOT / "atomic"


def test_twozone_softest_and_regularized_selection_are_reported():
    common = dict(
        te=11300.0,
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        teff_guess=100000.0,
        teff_bounds=(80000.0, 300000.0),
        n_teff=4,
        logu_high_min=-3.5,
        logu_high_max=-2.0,
        n_high=7,
        n_energy=250,
        hheo_grid_size=251,
        atomic_data_root=ATOMIC,
        tol=3.0e-3,
    )
    soft = pie.solve_teff_logu_twozone_from_o_he(**common, representative="softest")
    reg = pie.solve_teff_logu_twozone_from_o_he(**common, representative="regularized")

    assert soft.available
    assert soft.success
    assert soft.selection_method == "softest_valid_twozone_teff"
    assert soft.teff_bb == soft.teff_bb_softest
    assert soft.teff_bb_regularized is not None
    assert soft.diagnostics["selection_method"] == soft.selection_method

    assert reg.available
    assert reg.success
    assert reg.selection_method == "regularized_minimum_complexity"
    assert reg.teff_bb == reg.teff_bb_regularized
    assert reg.teff_bb_softest is not None
