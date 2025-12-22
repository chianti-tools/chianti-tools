from chianti_tools import diagnostics, pie


def test_default_ohe_teff_bounds_include_pb6_dm90_temperature():
    ec = diagnostics.calc_ec(
        hbeta=100.0,
        oiii_5007=1189.087,
        heii_4686=137.443,
        method="DM90",
    )
    dm90_teff = diagnostics.calc_teff(ec=ec, method="DM90")

    # The default bounds are stored in the public function signature.
    bounds = pie.solve_teff_logu_from_o_he.__kwdefaults__["teff_bounds"]
    bounds2 = pie.solve_teff_logu_twozone_from_o_he.__kwdefaults__["teff_bounds"]

    assert bounds[0] < dm90_teff < bounds[1]
    assert bounds2[0] < dm90_teff < bounds2[1]
    assert bounds[1] == 600000.0
    assert bounds2[1] == 600000.0
