from __future__ import annotations

import math

import pytest

from chianti_tools import icf


IONS = {
    "He+": 0.10,
    "He++": 0.01,
    "O+": 1.0e-5,
    "O++": 4.0e-5,
    "N+": 2.0e-6,
    "Ne++": 8.0e-6,
    "S+": 1.0e-7,
    "S++": 5.0e-7,
    "Cl++": 1.0e-8,
    "Ar++": 2.0e-7,
    "C++": 1.0e-4,
}


def test_dms14_scheme_is_listed_and_top_level_dispatches():
    assert "DMS14" in icf.list_icf_schemes()
    res = icf.calc_element_abundance("O", IONS, scheme="DMS14")
    assert res.scheme == "DMS14"
    assert res.element == "O"


def test_dms14_oxygen_matches_paper_equation_12():
    upsilon = IONS["He++"] / (IONS["He+"] + IONS["He++"])
    expected_icf = 10.0 ** ((0.08 * upsilon + 0.006 * upsilon**2) / (0.34 - 0.27 * upsilon))
    expected = (IONS["O+"] + IONS["O++"]) * expected_icf

    res = icf.calc_element_abundance("O", IONS, scheme="DMS14")

    assert res.icf == pytest.approx(expected_icf)
    assert res.value == pytest.approx(expected)


def test_dms14_nitrogen_and_neon_match_table3_forms():
    op = IONS["O+"]
    opp = IONS["O++"]
    omega = opp / (op + opp)
    upsilon = IONS["He++"] / (IONS["He+"] + IONS["He++"])
    o_total = icf.calc_element_abundance("O", IONS, scheme="DMS14").value

    n_ratio_icf = 10.0 ** (-0.16 * omega * (1.0 + math.log10(upsilon)))
    expected_n = IONS["N+"] * (o_total / op) * n_ratio_icf
    assert icf.calc_element_abundance("N", IONS, scheme="DMS14").value == pytest.approx(expected_n)

    up = 0.015 if upsilon < 0.015 else upsilon
    ne_ratio_icf = omega + ((0.014 / up + 2.0 * up**2.7) ** 3) * (0.7 + 0.2 * omega - 0.8 * omega**2)
    expected_ne = IONS["Ne++"] * (o_total / opp) * ne_ratio_icf
    assert icf.calc_element_abundance("Ne", IONS, scheme="DMS14").value == pytest.approx(expected_ne)


def test_dms14_carbon_uses_published_2p77_coefficient_not_idl_typo():
    # Delgado-Inglada et al. (2014) Eq. 39 has -2.77*omega^2.
    # The archived run_abund_v3.pro copy used -2.27, which this test guards
    # against because it is inconsistent with the published paper.
    op = IONS["O+"]
    opp = IONS["O++"]
    omega = opp / (op + opp)
    o_total = icf.calc_element_abundance("O", IONS, scheme="DMS14").value
    factor = 0.05 + 2.21 * omega - 2.77 * omega**2 + 1.74 * omega**3
    expected_c = IONS["C++"] * (o_total / opp) * factor

    res = icf.calc_element_abundance("C", IONS, scheme="DMS14")

    assert res.value == pytest.approx(expected_c)
    assert "2.77" in res.formula


def test_dms14_chlorine_single_ion_uses_omega_not_upsilon():
    op = IONS["O+"]
    opp = IONS["O++"]
    omega = opp / (op + opp)
    o_total = icf.calc_element_abundance("O", IONS, scheme="DMS14").value
    factor = (4.1620 - 4.1622 * omega**0.21) ** 0.75
    expected_cl = IONS["Cl++"] * (o_total / op) * factor

    res = icf.calc_element_abundance("Cl", IONS, scheme="DMS14")

    assert res.value == pytest.approx(expected_cl)
    assert "omega" in res.formula


def test_dms14_mc_path_uses_selected_scheme():
    ions = {key: [value * 0.98, value, value * 1.02] for key, value in IONS.items()}
    res = icf.calc_element_abundance_mc("O", ions, scheme="DMS14", keep_samples=True)
    assert res.scheme == "DMS14"
    assert res.samples is not None
    assert res.samples.size == 3
