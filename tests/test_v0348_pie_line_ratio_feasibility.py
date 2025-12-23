from chianti_tools import pie


def test_pie_line_ratio_solver_reports_abundance_infeasibility():
    res = pie.solve_teff_logu_from_o3_he2_lines(
        te=11300.0,
        ne=1800.0,
        oiii_hbeta=0.5,
        heii4686_hbeta=2.0,
        o_h=1.0,
        he_h=0.1,
        eps_hbeta=1.0,
        eps_oiii_5007=1.0,
        eps_heii_4686=10.0,
        atomic_data_root="atomic",
        teff_bounds=(30000.0, 600000.0),
        logu_bounds=(-6.0, 0.0),
        max_nfev=60,
        n_energy=100,
    )
    assert res.f_he2_required == 2.0
    assert res.he_h_min_required == 0.2
    assert not res.line_ratio_feasible_from_abundances
    assert res.infeasibility_reasons
    assert "f(He++) > 1" in res.infeasibility_reasons[0]
    assert res.diagnostics["he_h_min_required"] == 0.2
    assert not res.diagnostics["line_ratio_feasible_from_abundances"]


def test_pie_line_ratio_solver_feasibility_fields_for_physical_overrides():
    res = pie.solve_teff_logu_from_o3_he2_lines(
        te=11300.0,
        ne=1800.0,
        oiii_hbeta=0.50,
        heii4686_hbeta=0.10,
        o_h=1.0,
        he_h=1.0,
        eps_hbeta=1.0,
        eps_oiii_5007=1.0,
        eps_heii_4686=1.0,
        atomic_data_root="atomic",
        teff_bounds=(30000.0, 600000.0),
        logu_bounds=(-6.0, 0.0),
        max_nfev=80,
        n_energy=120,
    )
    assert res.line_ratio_feasible_from_abundances
    assert res.infeasibility_reasons == ()
    assert res.o_h_min_required == 0.50
    assert res.he_h_min_required == 0.10
