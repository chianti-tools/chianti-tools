from chianti_tools import pie


def test_pie_solve_teff_logu_from_o3_he2_lines_with_emissivity_overrides():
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
    assert res.success
    assert abs(res.oiii_hbeta_model - 0.50) < 5e-3
    assert abs(res.heii4686_hbeta_model - 0.10) < 5e-3
    assert res.f_o2_required == 0.50
    assert res.f_he2_required == 0.10
    assert res.diagnostics["residual_space"] == "log10(line_ratio)"


def test_pie_line_ratio_solver_accepts_hbeta_scale_fluxes():
    res = pie.solve_teff_logu_from_o3_he2_lines(
        te=11300.0,
        ne=1800.0,
        hbeta=100.0,
        oiii_5007=50.0,
        heii_4686=10.0,
        o_h=1.0,
        he_h=1.0,
        eps_hbeta=1.0,
        eps_oiii_5007=1.0,
        eps_heii_4686=1.0,
        atomic_data_root="atomic",
        max_nfev=80,
        n_energy=120,
    )
    assert res.success
    assert abs(res.oiii_hbeta_obs - 0.50) < 1e-12
    assert abs(res.heii4686_hbeta_obs - 0.10) < 1e-12
