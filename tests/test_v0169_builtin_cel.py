import chianti_tools as ct


def test_builtin_diagnostic_registry():
    names = ct.list_diagnostics()
    assert "[O III] 4363/(5007+4959)" in names
    assert "[S II] 6731/6716" in names
    d = ct.get_diagnostic("[O III] 4363/(5007+4959)")
    assert d["ion"] == "o_iii"
    assert d["wave_ratio"] == "4363/(5007+4959)"
    assert d["kind"] == "temperature"


def test_builtin_line_list():
    rows = ct.list_lines("o_iii")
    assert any(r["label"] == "[O III] 5007" for r in rows)
    line = ct.get_line("o_iii", 5007)
    assert line["label"] == "[O III] 5007"
    assert abs(line["wavelength_A"] - 5006.84) < 0.5
    assert ct.get_line_label("O III", 4363) == "[O III] 4363"


def test_diagnostic_shortcut_return_info():
    info = ct.calc_temperature_diagnostic(
        "[O III] 4363/(5007+4959)",
        line_flux_ratio=0.01,
        density=1000.0,
        return_info=True,
    )
    assert "value" in info
    assert info["wave_ratio"]["expression"] == "4363/(5007+4959)"

    d = ct.get_diagnostic("[S II] 6731/6716")
    assert d["kind"] == "density"
    assert d["ion"] == "s_ii"
