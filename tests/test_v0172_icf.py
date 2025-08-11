import numpy as np

import chianti_tools as ct
from chianti_tools import icf


def test_icf_oxygen_and_adf():
    res = icf.calc_o_abundance(o_plus=1.0e-5, o_plusplus=3.0e-4)
    assert np.isclose(res.value, 3.1e-4)
    assert np.isclose(res.icf, 1.0)
    assert np.isclose(icf.calc_adf(6.0e-4, 3.0e-4), 2.0)
    assert np.isclose(icf.calc_log_adf(6.0e-4, 3.0e-4), np.log10(2.0))


def test_icf_classical_o_he_correction():
    res = ct.calc_element_abundance(
        "O",
        {"o_ii": 1.0e-5, "o_iii": 3.0e-4, "he_i": 0.10, "he_ii": 0.01},
    )
    expected_icf = (1.0 + 0.01 / 0.10) ** (2.0 / 3.0)
    assert np.isclose(res.icf, expected_icf)
    assert np.isclose(res.value, (1.0e-5 + 3.0e-4) * expected_icf)


def test_icf_n_ne_s_ar_cl_c():
    ions = {
        "O+": 1.0e-5,
        "O++": 3.0e-4,
        "N+": 2.0e-6,
        "Ne++": 6.0e-5,
        "S+": 1.0e-7,
        "S++": 4.0e-6,
        "Ar++": 8.0e-7,
        "Ar3+": 2.0e-7,
        "Cl++": 1.0e-8,
        "C++": 2.0e-4,
    }
    n = icf.calc_n_abundance(ions=ions)
    ne = icf.calc_ne_abundance(ions=ions)
    s = icf.calc_s_abundance(ions=ions)
    ar = icf.calc_ar_abundance(ions=ions)
    cl = icf.calc_cl_abundance(ions=ions)
    c = icf.calc_c_abundance(ions=ions)

    assert np.isclose(n.icf, (1.0e-5 + 3.0e-4) / 1.0e-5)
    assert np.isclose(ne.icf, (1.0e-5 + 3.0e-4) / 3.0e-4)
    assert s.icf > 1.0
    assert ar.icf > 1.0
    assert cl.icf > 1.0
    assert np.isclose(c.value / (1.0e-5 + 3.0e-4), 2.0e-4 / 3.0e-4)


def test_icf_total_abundances_skip_missing():
    ions = {"o_ii": 1.0e-5, "o_iii": 3.0e-4, "n_ii": 2.0e-6, "ne_iii": 6.0e-5}
    out = ct.calc_total_abundances(ions, elements=("O", "N", "Ne", "S"))
    assert set(out) == {"O", "N", "Ne"}
    assert out["O"].element == "O"
    assert ct.calc_n_over_o(ions=ions).value == ions["n_ii"] / ions["o_ii"]
    assert ct.calc_ne_over_o(ions=ions).value == ions["ne_iii"] / ions["o_iii"]


def test_icf_kb94_s_only_and_argon_formulas():
    ions = {
        "O+": 1.0e-5,
        "O++": 3.0e-4,
        "N+": 2.0e-6,
        "S+": 1.0e-7,
        "Ar++": 8.0e-7,
        "Ar3+": 2.0e-7,
    }
    s = icf.calc_s_abundance(ions={"O+": ions["O+"], "O++": ions["O++"], "S+": ions["S+"]})
    inferred_spp = ions["S+"] * (4.677 + (ions["O++"] / ions["O+"]) ** 0.433)
    assert np.isclose(s.inputs["spp"], inferred_spp)
    assert "A10" in s.note

    ar = icf.calc_ar_abundance(ions=ions)
    n_total = icf.calc_n_abundance(ions=ions).value
    expected_icf = 1.0 / (1.0 - ions["N+"] / n_total)
    assert np.isclose(ar.icf, expected_icf)
    assert "N+/N" in ar.formula

    ar_only = icf.calc_ar_abundance(ar_plusplus=8.0e-7)
    assert np.isclose(ar_only.icf, 1.87)
    assert np.isclose(ar_only.value, 1.87 * 8.0e-7)
