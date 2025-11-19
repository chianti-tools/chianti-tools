
import math

from chianti_tools import icf


def test_c_orl_only_cplusplus_uses_o_over_opp_cel():
    result = icf.calc_c_orl_abundance(
        c_plusplus=1.0e-4,
        cel_ions={"O+": 1.0e-5, "O++": 4.0e-5},
    )
    assert math.isclose(result.icf, 1.25)
    assert math.isclose(result.value, 1.25e-4)
    assert "C++" in result.formula


def test_c_orl_cplusplus_c3plus_uses_op_opp_over_opp():
    result = icf.calc_c_orl_abundance(
        c_plusplus=1.0e-4,
        c_3plus=2.0e-5,
        cel_ions={"O+": 1.0e-5, "O++": 4.0e-5},
    )
    assert math.isclose(result.icf, 1.25)
    assert math.isclose(result.value, 1.5e-4)


def test_n_orl_nplusplus_only_uses_o_over_opp_cel():
    result = icf.calc_n_orl_abundance(
        n_plusplus=2.0e-4,
        cel_ions={"O+": 1.0e-5, "O++": 4.0e-5},
    )
    assert math.isclose(result.icf, 1.25)
    assert math.isclose(result.value, 2.5e-4)


def test_n_orl_nplusplus_n3plus_uses_o_balance():
    result = icf.calc_n_orl_abundance(
        n_plusplus=2.0e-4,
        n_3plus=1.0e-5,
        cel_ions={"O+": 1.0e-5, "O++": 4.0e-5},
    )
    assert math.isclose(result.icf, 1.25)
    assert math.isclose(result.value, 2.625e-4)


def test_o_orl_uses_helium_and_cel_oxygen_ratio():
    result = icf.calc_o_orl_abundance(
        o_plusplus=3.0e-4,
        cel_ions={"O+": 1.0e-5, "O++": 4.0e-5},
        he_plus=0.10,
        he_plusplus=0.01,
    )
    expected_icf = (1.1) ** (2.0 / 3.0) * 1.25
    assert math.isclose(result.icf, expected_icf)
    assert math.isclose(result.value, 3.0e-4 * expected_icf)


def test_list_classical_icf_formulas_includes_orl_cno():
    rows = icf.list_classical_icf_formulas()
    keys = {(r["element"], r["lines"], r["ions"]) for r in rows}
    assert ("C", "ORLs/CELs", "C++") in keys
    assert ("N", "ORLs", "N++") in keys
    assert ("O", "ORLs", "O++") in keys
