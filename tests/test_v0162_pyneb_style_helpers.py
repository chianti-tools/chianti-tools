from __future__ import annotations

import numpy as np

import chianti_tools as ct
from test_readers import make_scups_tree


def test_print_transition_and_grids(tmp_path, capsys):
    root = make_scups_tree(tmp_path)
    matches = ct.print_transition("o_iii", "883564+326000", level_num=3, root=root)
    captured = capsys.readouterr().out
    assert "transition 2->1" in captured
    assert len(matches) == 2

    egrid = ct.calc_emissivity_grid(
        "o_iii",
        temperature=[8000.0, 10000.0],
        density=[100.0, 1000.0],
        wave="883564",
        level_num=3,
        root=root,
    )
    assert egrid.shape == (2, 2)
    assert np.all(np.isfinite(egrid))

    rinfo = ct.calc_ratio_grid(
        "o_iii",
        temperature=[8000.0, 10000.0],
        density=[100.0, 1000.0],
        wave_ratio="883564/326000",
        level_num=3,
        root=root,
        return_info=True,
    )
    assert rinfo["value"].shape == (2, 2)
    assert rinfo["upper_levels"] == "1,2/"
    assert rinfo["lower_levels"] == "1,3/"


def test_cross_temden_api_with_monkeypatch(monkeypatch):
    calls = []

    def fake_temp(*args, **kwargs):
        calls.append(("T", args, kwargs))
        return 12000.0

    def fake_dens(*args, **kwargs):
        calls.append(("ne", args, kwargs))
        return 2500.0

    monkeypatch.setattr(ct.diagnostics, "calc_temperature", fake_temp)
    monkeypatch.setattr(ct.diagnostics, "calc_density", fake_dens)
    monkeypatch.setattr(ct.diagnostics, "_load_atomic_data", lambda *a, **k: ({}, {}, {}))
    monkeypatch.setattr(ct.diagnostics, "level_strings_from_wave_ratio", lambda *a, **k: ("1,2/", "1,3/"))
    monkeypatch.setattr(ct.diagnostics, "wavelength_ratio_match_report", lambda *a, **k: {"expression": a[0]})

    info = ct.calc_cross_temden(
        temp_ion="o_iii",
        temp_ratio=0.02,
        temp_wave_ratio="4363/(5007+4959)",
        dens_ion="s_ii",
        dens_ratio=1.5,
        dens_wave_ratio="6731/6716",
        return_info=True,
    )
    assert info["temperature"] == 12000.0
    assert info["density"] == 2500.0
    assert info["iterations"] >= 1
    assert calls[0][0] == "T"
    assert calls[1][0] == "ne"


def test_cross_temden_mc_with_line_fluxes_and_cpp_fast_default(monkeypatch):
    def fake_temp(*args, **kwargs):
        # Mild dependence on sampled ratio and density to prove MC path is used.
        ratio = float(kwargs.get("line_flux_ratio", 0.02))
        density = float(kwargs.get("density", 1000.0))
        return 10000.0 + 1.0e5 * ratio + 0.01 * density

    def fake_dens(*args, **kwargs):
        ratio = float(kwargs.get("line_flux_ratio", 1.0))
        temperature = float(kwargs.get("temperature", 10000.0))
        return 1000.0 + 500.0 * ratio + 0.001 * temperature

    monkeypatch.setattr(ct.diagnostics, "calc_temperature", fake_temp)
    monkeypatch.setattr(ct.diagnostics, "calc_density", fake_dens)
    monkeypatch.setattr(ct.diagnostics, "_load_atomic_data", lambda *a, **k: ({}, {}, {}))
    monkeypatch.setattr(ct.diagnostics, "level_strings_from_wave_ratio", lambda *a, **k: ("1,2/", "1,3/"))
    monkeypatch.setattr(ct.diagnostics, "wavelength_ratio_match_report", lambda *a, **k: {"expression": a[0]})

    Te, ne = ct.calc_cross_temden(
        temp_ion="o_iii",
        temp_wave_ratio="4363/(4959+5007)",
        temp_line_fluxes={"4363": (10.0, 0.5), "4959": (300.0, 5.0), "5007": (900.0, 10.0)},
        dens_ion="s_ii",
        dens_wave_ratio="6731/6716",
        dens_line_fluxes={"6731": (80.0, 4.0), "6716": (60.0, 3.0)},
        error_method="mc",
        nsample=32,
        random_seed=123,
        keep_samples=True,
        max_iter=2,
        diag_solver="equib",
    )
    assert isinstance(Te, ct.DiagnosticResult)
    assert isinstance(ne, ct.DiagnosticResult)
    assert Te.samples is not None and len(Te.samples) == 32
    assert ne.samples is not None and len(ne.samples) == 32
    assert Te.info["diag_solver"] == "equib"
    assert ne.info["temperature_coupled"] is True
