from chianti_tools import diagnostics


def test_pb6_dm90_emission_line_teff_benchmark():
    ec = diagnostics.calc_ec(
        hbeta=100.0,
        oiii_5007=1189.087,
        heii_4686=137.443,
        method="DM90",
    )
    teff = diagnostics.calc_teff(ec=ec, method="DM90")
    assert abs(ec - 11.9355422) < 1e-7
    assert abs(teff - 393737.0888886848) < 1e-6
