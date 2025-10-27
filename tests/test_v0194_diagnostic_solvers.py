import numpy as np
import pytest

import chianti_tools as ct
from chianti_tools import io
from chianti_tools.solver import calc_populations


def make_o3_optical_diagnostic_tree(tmp_path):
    """Return a compact O III-like tree for [O III] 4363/(5007+4959).

    The fixture is intentionally minimal but physically recognizable. It avoids
    depending on an external CHIANTI tree while keeping the diagnostic solver
    tests tied to a standard nebular temperature ratio.
    """
    root = tmp_path / "chianti"
    ion_dir = root / "o" / "o_3"
    ion_dir.mkdir(parents=True)

    (ion_dir / "o_3.elvlc").write_text(
        "\n".join([
            "1 2s2.2p2 3 P 0.0 0.000 0.000",
            "2 2s2.2p2 3 P 1.0 113.200 113.200",
            "3 2s2.2p2 3 P 2.0 306.200 306.200",
            "4 2s2.2p2 1 D 2.0 20273.000 20273.000",
            "5 2s2.2p2 1 S 0.0 43185.000 43185.000",
            "-1",
            "% experimental energies: Minimal O III optical test fixture",
        ])
    )
    (ion_dir / "o_3.wgfa").write_text(
        "\n".join([
            "1 2 883563.94 0.000e+00 2.5969e-05 2s2.2p2 3P0 - 2s2.2p2 3P1",
            "1 3 326000.00 0.000e+00 1.0000e-06 label text",
            "2 4 4960.29 0.000e+00 6.9510e-03 [O III] 4959",
            "3 4 5008.24 0.000e+00 2.0290e-02 [O III] 5007",
            "4 5 4364.45 0.000e+00 1.6850e+00 [O III] 4363",
            "-1",
            "% A values: Minimal O III optical test fixture",
        ])
    )
    (ion_dir / "o_3.scups").write_text(
        "\n".join([
            "1 2 1.033e-03 0.000e+00 -1 5 2 3.670e+01",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "4.830e-01 5.083e-01 5.287e-01 5.613e-01 6.046e-01",
            "1 3 2.800e-03 0.000e+00 -1 5 2 7.500e+01",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "2.200e-01 2.500e-01 2.900e-01 3.300e-01 3.800e-01",
            "1 4 2.500e-01 0.000e+00 -1 5 2 2.500e+03",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "8.000e-01 9.000e-01 1.000e+00 1.100e+00 1.200e+00",
            "1 5 5.300e-01 0.000e+00 -1 5 2 5.300e+03",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "1.500e-01 1.700e-01 2.000e-01 2.400e-01 2.800e-01",
            "-1",
            "%Effective collision strength: Minimal O III optical test fixture",
        ])
    )
    return root


def make_s2_density_diagnostic_tree(tmp_path):
    """Return a compact S II-like tree for [S II] 6731/6716.

    This provides a self-contained density diagnostic fixture so solver tests do
    not skip when the user's local CHIANTI tree does not include S II.
    """
    root = tmp_path / "chianti"
    ion_dir = root / "s" / "s_2"
    ion_dir.mkdir(parents=True)

    (ion_dir / "s_2.elvlc").write_text(
        "\n".join([
            "1 3s2.3p3 4 S 1.5 0.000 0.000",
            "2 3s2.3p3 2 D 2.5 14884.0 14884.0",
            "3 3s2.3p3 2 D 1.5 14852.0 14852.0",
            "-1",
            "% experimental energies: Minimal S II density test fixture",
        ])
    )
    (ion_dir / "s_2.wgfa").write_text(
        "\n".join([
            "1 2 6716.44 0.000e+00 2.600e-04 [S II] 6716",
            "1 3 6730.82 0.000e+00 8.800e-04 [S II] 6731",
            "-1",
            "% A values: Minimal S II density test fixture",
        ])
    )
    (ion_dir / "s_2.scups").write_text(
        "\n".join([
            "1 2 1.000e+00 0.000e+00 -1 5 2 1.000e+01",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "1.000e+00 1.000e+00 1.000e+00 1.000e+00 1.000e+00",
            "1 3 1.000e+00 0.000e+00 -1 5 2 1.000e+01",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "1.000e+00 1.000e+00 1.000e+00 1.000e+00 1.000e+00",
            "-1",
            "%Effective collision strength: Minimal S II density test fixture",
        ])
    )
    return root


def _cpp_backend_usable():
    return bool(ct.compiled_backend_status().get("cpp", {}).get("usable"))


def test_equib_diag_solver_matches_grid_for_o3_temperature(tmp_path):
    root = make_o3_optical_diagnostic_tree(tmp_path)
    grid = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=0.01,
        density=1000.0,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
        diag_solver="grid",
    )
    equib = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=0.01,
        density=1000.0,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
        diag_solver="equib",
    )
    assert np.isfinite(grid)
    assert np.isfinite(equib)
    assert abs(equib - grid) / grid < 0.05


def test_solver_alias_maps_to_diag_solver(tmp_path):
    root = make_s2_density_diagnostic_tree(tmp_path)
    a = ct.calc_density(
        "s_ii",
        line_flux_ratio=1.3,
        temperature=10000.0,
        wave_ratio="6731/6716",
        level_num=3,
        root=root,
        diag_solver="equib",
    )
    b = ct.calc_density(
        "s_ii",
        line_flux_ratio=1.3,
        temperature=10000.0,
        wave_ratio="6731/6716",
        level_num=3,
        root=root,
        solver="equib",
    )
    assert np.isfinite(a)
    assert np.isfinite(b)
    assert np.isclose(a, b)


def test_population_solver_auto_matches_numpy(tmp_path):
    root = make_o3_optical_diagnostic_tree(tmp_path)
    elj = io.read_elj("o_iii", level_num=5, root=root)
    aij = io.read_aij("o_iii", level_num=5, root=root)
    omij = io.read_omij("o_iii", level_num=5, root=root)
    p_numpy = calc_populations(10000.0, 1000.0, elj, omij, aij, nlevels=5, pop_solver="numpy")
    p_auto = calc_populations(10000.0, 1000.0, elj, omij, aij, nlevels=5, pop_solver="auto")
    assert np.allclose(p_numpy, p_auto)


def test_population_solver_cpp_or_auto_is_clear(tmp_path):
    root = make_o3_optical_diagnostic_tree(tmp_path)
    elj = io.read_elj("o_iii", level_num=5, root=root)
    aij = io.read_aij("o_iii", level_num=5, root=root)
    omij = io.read_omij("o_iii", level_num=5, root=root)
    pop_auto = calc_populations(10000.0, 1000.0, elj, omij, aij, nlevels=5, pop_solver="auto")
    pop_numpy = calc_populations(10000.0, 1000.0, elj, omij, aij, nlevels=5, pop_solver="numpy")
    assert np.allclose(pop_auto, pop_numpy, rtol=1e-10, atol=1e-12)


def test_cpp_diag_solver_matches_equib_for_s2_density_when_available(tmp_path):
    if not _cpp_backend_usable():
        pytest.skip("C++ diagnostic backend not available")
    root = make_s2_density_diagnostic_tree(tmp_path)
    equib = ct.calc_density(
        "s_ii",
        line_flux_ratio=1.3,
        temperature=10000.0,
        wave_ratio="6731/6716",
        level_num=3,
        root=root,
        diag_solver="equib",
    )
    cpp = ct.calc_density(
        "s_ii",
        line_flux_ratio=1.3,
        temperature=10000.0,
        wave_ratio="6731/6716",
        level_num=3,
        root=root,
        diag_solver="cpp",
        pop_solver="auto",
    )
    assert np.isfinite(equib)
    assert np.isfinite(cpp)
    assert abs(cpp - equib) / equib < 0.05
