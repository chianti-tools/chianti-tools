from __future__ import annotations

import numpy as np
import pytest

import chianti_tools as ct
from chianti_tools import obs
from test_readers import make_scups_tree



def _backend_usable(name: str) -> bool:
    status = ct.compiled_backend_status().get(name, {})
    return bool(status.get("usable", False))


def _skip_if_backend_unusable(name: str) -> None:
    if not _backend_usable(name):
        pytest.skip(f"optional {name} CEL backend is not available")


def _hbeta_grid():
    hgrid = np.zeros((1, 302), dtype=float)
    hgrid[0, 0] = 3.0
    hgrid[0, 1] = 10000.0
    hgrid[0, 297] = 1.0e-25
    return {"aeff": hgrid, "density": hgrid[:, 0], "temperature": hgrid[:, 1], "atomneb_compatible": True}


def test_calc_abundance_mc_accepts_flux_and_diagnostic_results(tmp_path):
    root = make_scups_tree(tmp_path)
    temp = ct.DiagnosticResult(value=10000.0, err_minus=100.0, err_plus=100.0, samples=np.full(20, 10000.0), unit="K")
    dens = ct.DiagnosticResult(value=1000.0, err_minus=100.0, err_plus=100.0, samples=np.full(20, 1000.0), unit="cm^-3")
    out = ct.calc_abundance(
        "o_iii",
        temperature=temp,
        density=dens,
        line_flux=(100.0, 5.0),
        hbeta_flux=(100.0, 2.0),
        wave="883564",
        h_i_aeff_data=_hbeta_grid(),
        level_num=3,
        root=root,
        error_method="mc",
        nsample=20,
        random_seed=1,
        keep_samples=True,
        pop_solver="numpy",
    )
    assert isinstance(out, ct.DiagnosticResult)
    assert out.samples is not None
    assert len(out.samples) == 20
    assert out.info["sample_distribution"] == "normal"


def test_obs_calc_cel_ionic_abundance_from_table(tmp_path):
    root = make_scups_tree(tmp_path)
    table = obs.LineTable([
        {
            "ion": "o_iii",
            "ion_label": "[O III]",
            "wavelength_lab": 883564.0,
            "intensity_dered": 100.0,
            "intensity_err_low_percent": 5.0,
            "intensity_err_high_percent": 6.0,
            "is_blend": False,
            "line_label": "O3_883564A",
        }
    ])
    out = obs.calc_cel_ionic_abundance_from_table(
        table,
        ion="o_iii",
        wavelength=883564.0,
        temperature=10000.0,
        density=1000.0,
        hbeta_flux=100.0,
        h_i_aeff_data=_hbeta_grid(),
        level_num=3,
        root=root,
        error_method="mc",
        nsample=10,
        random_seed=2,
        keep_samples=False,
        pop_solver="numpy",
    )
    assert isinstance(out, ct.DiagnosticResult)
    assert out.samples is None
    assert out.info["line_flux_spec"][0] == 100.0



def test_calc_abundance_scalar_cpp_f90_backends_match_numpy(tmp_path):
    root = make_scups_tree(tmp_path)
    numpy_info = ct.calc_abundance(
        "o_iii",
        temperature=10000.0,
        density=1000.0,
        line_flux=100.0,
        hbeta_flux=100.0,
        wave="883564",
        h_i_aeff_data=_hbeta_grid(),
        level_num=3,
        root=root,
        return_info=True,
    )
    for pop_solver, backend_key in (("cpp", "cpp"), ("f90", "f90")):
        _skip_if_backend_unusable(backend_key)
        compiled_info = ct.calc_abundance(
            "o_iii",
            temperature=10000.0,
            density=1000.0,
            line_flux=100.0,
            hbeta_flux=100.0,
            wave="883564",
            h_i_aeff_data=_hbeta_grid(),
            level_num=3,
            root=root,
            pop_solver=pop_solver,
            return_info=True,
        )
        assert compiled_info["pop_solver"] == pop_solver
        assert np.allclose(compiled_info["j_line"], numpy_info["j_line"], rtol=1.0e-12, atol=0.0)
        assert np.allclose(compiled_info["value"], numpy_info["value"], rtol=1.0e-12, atol=0.0)


def test_obs_calc_cel_ionic_abundance_accepts_pop_solver(tmp_path):
    _skip_if_backend_unusable("cpp")
    root = make_scups_tree(tmp_path)
    table = obs.LineTable([
        {
            "ion": "o_iii",
            "ion_label": "[O III]",
            "wavelength_lab": 883564.0,
            "intensity_dered": 100.0,
            "intensity_err_low_percent": 5.0,
            "intensity_err_high_percent": 6.0,
            "is_blend": False,
            "line_label": "O3_883564A",
        }
    ])
    out = obs.calc_cel_ionic_abundance_from_table(
        table,
        ion="o_iii",
        wavelength=883564.0,
        temperature=10000.0,
        density=1000.0,
        hbeta_flux=100.0,
        h_i_aeff_data=_hbeta_grid(),
        level_num=3,
        root=root,
        pop_solver="cpp",
    )
    assert np.isfinite(out)


def test_calc_abundance_mc_cpp_fast_f90_fast_match_numpy(tmp_path):
    root = make_scups_tree(tmp_path)
    kwargs = dict(
        ion_or_temperature="o_iii",
        temperature=ct.DiagnosticResult(value=10000.0, err_minus=100.0, err_plus=100.0, samples=None, unit="K"),
        density=ct.DiagnosticResult(value=1000.0, err_minus=50.0, err_plus=50.0, samples=None, unit="cm^-3"),
        line_flux=(100.0, 5.0),
        hbeta_flux=(100.0, 2.0),
        wave="883564",
        h_i_aeff_data=_hbeta_grid(),
        level_num=3,
        root=root,
        error_method="mc",
        nsample=25,
        random_seed=11,
        keep_samples=True,
    )
    ref = ct.calc_abundance(**kwargs, pop_solver="numpy")
    for solver, backend_key in (("cpp_fast", "cpp"), ("f90_fast", "f90")):
        _skip_if_backend_unusable(backend_key)
        out = ct.calc_abundance(**kwargs, pop_solver=solver)
        assert isinstance(out, ct.DiagnosticResult)
        assert out.info["pop_solver"] == solver
        assert out.samples is not None
        assert np.allclose(out.samples, ref.samples, rtol=1.0e-12, atol=0.0, equal_nan=True)
        assert np.allclose(out.value, ref.value, rtol=1.0e-12, atol=0.0)


def test_calc_abundance_mc_accepts_temperature_density_uncertainty_tuples(tmp_path):
    root = make_scups_tree(tmp_path)
    kwargs = dict(
        ion_or_temperature="o_iii",
        temperature=(10000.0, 100.0),
        density=(1000.0, 50.0),
        line_flux=(100.0, 5.0),
        hbeta_flux=(100.0, 2.0),
        wave="883564",
        h_i_aeff_data=_hbeta_grid(),
        level_num=3,
        root=root,
        error_method="mc",
        nsample=25,
        random_seed=17,
        keep_samples=True,
    )
    ref = ct.calc_abundance(**kwargs, pop_solver="numpy")
    assert isinstance(ref, ct.DiagnosticResult)
    assert ref.samples is not None
    assert len(ref.samples) == 25
    for solver, backend_key in (("cpp", "cpp"), ("f90", "f90"), ("cpp_fast", "cpp"), ("f90_fast", "f90")):
        _skip_if_backend_unusable(backend_key)
        out = ct.calc_abundance(**kwargs, pop_solver=solver)
        assert isinstance(out, ct.DiagnosticResult)
        assert out.samples is not None
        assert np.allclose(out.samples, ref.samples, rtol=1.0e-12, atol=0.0, equal_nan=True)
