from __future__ import annotations

import math

from chianti_tools import pie


def test_calc_line_ratios_from_ions_allows_missing_heii():
    res = pie.calc_line_ratios_from_ions(
        te=10000.0,
        ne=1000.0,
        o_plusplus=2.0e-4,
        eps_hbeta=1.0,
        eps_oiii_5007=1000.0,
        eps_heii_4686=50.0,
    )
    assert math.isclose(res.oiii_5007_hbeta, 0.2)
    assert res.heii4686_hbeta == 0.0
    assert math.isnan(res.he_plusplus)


def test_calc_teff_emis_allows_o3_only(monkeypatch):
    seen = {}

    def fake_proxy(**kwargs):
        seen.update(kwargs)
        return pie.PieTeffFluxProxyResult(
            teff=55000.0,
            logu=-3.5,
            oiii_hbeta_obs=float(kwargs["oiii_hbeta"]),
            heii4686_hbeta_obs=float(kwargs["heii_hbeta"]),
            success=True,
            status="pie_proxy_o3_only",
        )

    monkeypatch.setattr(pie, "solve_teff_logu_flux_proxy", fake_proxy)
    res = pie.calc_teff_emis(te=10000.0, ne=1000.0, oiii_hbeta=0.2)

    assert res.success
    assert res.status == "pie_proxy_o3_only"
    assert seen["oiii_hbeta"] == 0.2
    assert seen["heii_hbeta"] == 0.0


def test_calc_teff_hybrid_without_o_plus_or_he_plus_uses_emission_proxy(monkeypatch):
    seen = {}

    def fake_calc_teff_emis(**kwargs):
        seen.update(kwargs)
        return pie.PieTeffFluxProxyResult(
            teff=61000.0,
            logu=-3.4,
            oiii_hbeta_obs=float(kwargs["oiii_hbeta"]),
            heii4686_hbeta_obs=float(kwargs["heii4686_hbeta"]),
            success=True,
            status="pie_proxy_heii",
        )

    def fail_icfs(*args, **kwargs):  # pragma: no cover - should not be called
        raise AssertionError("calc_icfs should not be called when emission proxy succeeds")

    monkeypatch.setattr(pie, "calc_teff_emis", fake_calc_teff_emis)
    monkeypatch.setattr(pie, "calc_icfs", fail_icfs)

    res = pie.calc_teff_hybrid(
        te=10000.0,
        ne=1000.0,
        o_plusplus=2.0e-4,
        he_plusplus=1.0e-2,
        eps_hbeta=1.0,
        eps_oiii_5007=1000.0,
        eps_heii_4686=50.0,
    )

    assert res.success
    assert res.status == "hybrid_emis_success"
    assert math.isclose(res.oiii_5007_hbeta, 0.2)
    assert math.isclose(res.heii4686_hbeta, 0.5)
    assert seen["o_plus"] is None
    assert seen["he_plus"] is None


def test_calc_teff_hybrid_without_heii_uses_o3_only_proxy(monkeypatch):
    seen = {}

    def fake_calc_teff_emis(**kwargs):
        seen.update(kwargs)
        return pie.PieTeffFluxProxyResult(
            teff=52000.0,
            logu=-3.6,
            oiii_hbeta_obs=float(kwargs["oiii_hbeta"]),
            heii4686_hbeta_obs=float(kwargs["heii4686_hbeta"]),
            success=True,
            status="pie_proxy_o3_only",
        )

    monkeypatch.setattr(pie, "calc_teff_emis", fake_calc_teff_emis)

    res = pie.calc_teff_hybrid(
        te=10000.0,
        ne=1000.0,
        o_plusplus=2.0e-4,
        eps_hbeta=1.0,
        eps_oiii_5007=1000.0,
        eps_heii_4686=50.0,
    )

    assert res.success
    assert res.status == "hybrid_emis_success"
    assert math.isclose(seen["oiii_hbeta"], 0.2)
    assert seen["heii4686_hbeta"] == 0.0
    assert res.heii4686_hbeta == 0.0


def test_calc_teff_hybrid_missing_twozone_inputs_does_not_fallback(monkeypatch):
    def fake_calc_teff_emis(**kwargs):
        return pie.PieTeffFluxProxyResult(
            teff=math.nan,
            logu=-3.6,
            oiii_hbeta_obs=float(kwargs["oiii_hbeta"]),
            heii4686_hbeta_obs=float(kwargs["heii4686_hbeta"]),
            success=False,
            status="pie_proxy_o3_only_approx",
        )

    def fail_icfs(*args, **kwargs):  # pragma: no cover - should not be called
        raise AssertionError("calc_icfs should not be called without complete O/He ionic constraints")

    monkeypatch.setattr(pie, "calc_teff_emis", fake_calc_teff_emis)
    monkeypatch.setattr(pie, "calc_icfs", fail_icfs)

    res = pie.calc_teff_hybrid(
        te=10000.0,
        ne=1000.0,
        o_plusplus=2.0e-4,
        eps_hbeta=1.0,
        eps_oiii_5007=1000.0,
        eps_heii_4686=50.0,
    )

    assert not res.success
    assert res.status == "hybrid_emis_failed_missing_ionic_twozone_constraints"
    assert res.diagnostics["missing_twozone_inputs"] == ["o_plus", "he_plus", "he_plusplus"]
