from __future__ import annotations

import math

import numpy as np
import pytest

from chianti_tools import icf


def test_fe_itl94_abundance_formula_and_aliases():
    ions = {
        "Fe^2+": 1.0e-7,
        "O+": 2.0e-5,
        "O++": 8.0e-5,
    }
    result = icf.calc_element_abundance("Fe", ions, scheme="ITL94")
    expected_icf = 1.25 * (2.0e-5 + 8.0e-5) / 2.0e-5
    assert result.scheme == "ITL94"
    assert result.icf == pytest.approx(expected_icf)
    assert result.value == pytest.approx(1.0e-7 * expected_icf)
    assert "Fe++" in result.formula


def test_fe_itl94_aliases_for_ionic_key():
    base = {"O+": 2.0e-5, "O++": 8.0e-5}
    values = []
    for key in ["Fe++", "Fe^2+", "Fe III", "fe_iii", "Fe2+"]:
        values.append(icf.calc_fe_abundance(ions={**base, key: 1.0e-7}).value)
    assert all(math.isclose(v, values[0]) for v in values)


def test_fe_dms14_is_not_defined():
    with pytest.raises(ValueError, match="DMS14 does not define a Fe ICF"):
        icf.calc_element_abundance("Fe", {"Fe++": 1e-7, "O+": 2e-5, "O++": 8e-5}, scheme="DMS14")


def test_fe_itl94_monte_carlo_samples():
    ions = {
        "Fe++": np.array([1.0e-7, 2.0e-7, 3.0e-7]),
        "O+": np.array([2.0e-5, 2.0e-5, 2.0e-5]),
        "O++": np.array([8.0e-5, 8.0e-5, 8.0e-5]),
    }
    out = icf.calc_element_abundance_mc("Fe", ions, scheme="classic", keep_samples=True, ci=68)
    expected_icf = 1.25 * (2.0e-5 + 8.0e-5) / 2.0e-5
    assert out.scheme == "ITL94"
    assert out.icf == pytest.approx(expected_icf)
    assert out.samples is not None
    assert np.allclose(out.samples, ions["Fe++"] * expected_icf)
