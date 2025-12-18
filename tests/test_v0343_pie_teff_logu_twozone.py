from pathlib import Path

from chianti_tools import pie

ROOT = Path(__file__).resolve().parents[1]
ATOMIC = ROOT / "atomic"


def test_pie_solve_teff_logu_twozone_from_o_he_pb6_style_case():
    res = pie.solve_teff_logu_twozone_from_o_he(
        te=11300.0,
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        teff_guess=100000.0,
        teff_bounds=(80000.0, 160000.0),
        n_teff=3,
        logu_high_min=-3.2,
        logu_high_max=-2.0,
        n_high=7,
        n_energy=300,
        hheo_grid_size=301,
        atomic_data_root=ATOMIC,
        tol=2.0e-3,
    )

    assert res.available
    assert res.success
    assert res.n_teff_valid >= 1
    assert res.n_valid_total >= 1
    assert res.logu_low < res.logu_high
    assert 0.0 <= res.weight_high <= 1.0
    assert abs(res.f_o2_model - res.f_o2_obs) < 2.0e-3
    assert abs(res.f_he2_model - res.f_he2_obs) < 2.0e-3
    assert res.diagnostics["underdetermined"] is True


def test_pie_solve_teff_logu_twozone_from_o_he_public_shape():
    res = pie.solve_teff_logu_twozone_from_o_he(
        te=11300.0,
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        n_teff=1,
        n_high=5,
        n_energy=250,
        hheo_grid_size=251,
        atomic_data_root=ATOMIC,
    )

    assert isinstance(res.message, str)
    assert res.f_o2_obs is not None
    assert res.f_he2_obs is not None
    assert isinstance(res.family, list)
