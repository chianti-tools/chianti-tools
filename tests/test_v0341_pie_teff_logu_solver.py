from __future__ import annotations

from pathlib import Path

import pytest

from chianti_tools import pie

ROOT = Path(__file__).resolve().parents[1]
ATOMIC = ROOT / "atomic"


def test_pie_solve_teff_logu_from_o_he_recovers_synthetic_onezone():
    # Synthetic adjacent-stage O/He ionic abundances generated from the same
    # one-zone blackbody PIE model at Teff=100000 K and logU=-2.5.
    res = pie.solve_teff_logu_from_o_he(
        te=11300.0,
        ne=1800.0,
        o_plus=0.008246640573931173,
        o_plusplus=0.45142313129941203,
        he_plus=0.25607889956317786,
        he_plusplus=0.7434460994284557,
        atomic_data_root=ATOMIC,
        teff_guess=90000.0,
        logu_guess=-3.0,
        max_nfev=50,
        n_energy=500,
        tol=5.0e-3,
    )
    assert res.success
    assert res.teff_bb == pytest.approx(100000.0, rel=5.0e-3)
    assert res.teff == pytest.approx(res.teff_bb)
    assert res.logu == pytest.approx(-2.5, abs=1.5e-2)
    assert abs(res.residuals[0]) < 5.0e-3
    assert abs(res.residuals[1]) < 5.0e-3
    assert res.f_o2_model == pytest.approx(res.f_o2_obs, rel=2.0e-3)
    assert res.f_he2_model == pytest.approx(res.f_he2_obs, rel=2.0e-3)
    assert "O III" in res.oxygen_fractions
    assert "He III" in res.helium_fractions


def test_pie_solve_teff_logu_from_o_he_user_call_shape():
    res = pie.solve_teff_logu_from_o_he(
        te=11300.0,
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        sed="blackbody",
        teff_guess=100000.0,
        logu_guess=-2.5,
        atomic_data_root=ATOMIC,
        max_nfev=35,
        n_energy=350,
    )
    assert res.teff_bb is not None and res.teff_bb > 0.0
    assert res.logu is not None
    assert res.u is not None and res.u > 0.0
    assert res.f_o2_obs == pytest.approx(4.92764e-5 * 0 + 1.45255e-4 / (4.92764e-5 + 1.45255e-4))
    assert res.f_he2_obs == pytest.approx(1.028380e-1 / (4.571410e-2 + 1.028380e-1))
    assert res.diagnostics["method"] == "nested_bounded_he_match_golden_teff"
