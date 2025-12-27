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


def test_benchmark_script_documents_auto_modes():
    text = open("examples/benchmark_pie_line_ratio_dm90_apjs257.py", encoding="utf-8").read()
    assert 'choices=("auto", "table13", "fixed")' in text
    assert 'default="auto"' in text
    assert "auto abundances use target" in text
