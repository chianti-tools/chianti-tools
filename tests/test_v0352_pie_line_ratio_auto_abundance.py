from chianti_tools import pie


def test_line_ratio_solver_auto_abundance_resolves_missing_abundances():
    res = pie.solve_teff_logu_from_o3_he2_lines(
        te=10000.0,
        ne=1000.0,
        oiii_hbeta=5.0,
        heii4686_hbeta=0.5,
        o_h=None,
        he_h=None,
        abundance_mode="auto",
        auto_f_o2_target=0.5,
        auto_f_he2_target=0.5,
        eps_hbeta=1.0,
        eps_oiii_5007=1.0e4,
        eps_heii_4686=50.0,
        atomic_data_root="atomic",
        n_energy=80,
        max_nfev=12,
    )
    assert res.abundance_mode == "auto"
    assert res.o_h_was_auto is True
    assert res.he_h_was_auto is True
    assert res.o_h is not None and res.o_h > res.o_h_min_required
    assert res.he_h is not None and res.he_h > res.he_h_min_required
    assert res.line_ratio_feasible_from_abundances is True


def test_benchmark_script_documents_abundance_modes():
    text = open("examples/benchmark_pie_line_ratio_dm90_apjs257.py", encoding="utf-8").read()
    assert 'choices=("ionic_icf", "auto", "table13", "fixed")' in text
    assert 'choices=("ionic_sum", "auto", "table13", "fixed")' in text
    assert 'default="ionic_icf"' in text
    assert 'default="ionic_sum"' in text
    assert "diagnostic auto abundances use target" in text


def test_line_ratio_solver_ionic_icf_abundance_mode():
    res = pie.solve_teff_logu_from_o3_he2_lines(
        te=10000.0,
        ne=1000.0,
        oiii_hbeta=5.0,
        heii4686_hbeta=0.5,
        o_h=None,
        he_h=None,
        o_plus=5.0e-5,
        o_plusplus=1.5e-4,
        he_plus=0.05,
        he_plusplus=0.10,
        abundance_mode="ionic_icf",
        eps_hbeta=1.0,
        eps_oiii_5007=1.0e4,
        eps_heii_4686=50.0,
        atomic_data_root="atomic",
        n_energy=80,
        max_nfev=12,
    )
    assert res.abundance_mode == "ionic_icf"
    assert res.abundance_source == "ionic_sum_he_classical_o_icf"
    assert abs(res.he_h - 0.15) < 1e-12
    expected_o_h = (5.0e-5 + 1.5e-4) * (0.15 / 0.05) ** (2.0 / 3.0)
    assert abs(res.o_h - expected_o_h) / expected_o_h < 1e-12
