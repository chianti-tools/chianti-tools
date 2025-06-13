from __future__ import annotations

from pathlib import Path
import numpy as np

import chianti_tools as cr


def make_scups_tree(tmp_path: Path) -> Path:
    root = tmp_path / "chianti"
    ion_dir = root / "o" / "o_3"
    ion_dir.mkdir(parents=True)

    (ion_dir / "o_3.elvlc").write_text(
        "\n".join([
            "1 2s2.2p2 3 P 0.0 0.000 0.000",
            "2 2s2.2p2 3 P 1.0 113.200 113.200",
            "3 2s2.2p2 3 P 2.0 306.200 306.200",
            "-1",
            "% experimental energies: Example reference",
        ])
    )
    (ion_dir / "o_3.wgfa").write_text(
        "\n".join([
            "1 2 883563.94 0.000e+00 2.5969e-05 2s2.2p2 3P0 - 2s2.2p2 3P1",
            "1 3 326000.00 0.000e+00 1.0000e-06 label text",
            "-1",
            "% A values: Example A reference",
        ])
    )
    (ion_dir / "o_3.scups").write_text(
        "\n".join([
            "1 2 1.033e-03 0.000e+00 -1 5 2 3.670e+01",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "4.830e-01 5.083e-01 5.287e-01 5.613e-01 6.046e-01",
            "-1",
            "%Effective collision strength: Example collision reference",
        ])
    )
    return root


def make_splups_tree(tmp_path: Path) -> Path:
    root = tmp_path / "chianti"
    ion_dir = root / "o" / "o_3"
    ion_dir.mkdir(parents=True)

    (ion_dir / "o_3.elvlc").write_text(
        "\n".join([
            "1 1 2s2.2p2 3 1 P 0.0 1.0 0.000 0.000 0.000 0.000",
            "2 1 2s2.2p2 3 1 P 1.0 3.0 113.200 0.000 113.200 0.000",
            "-1",
        ])
    )
    (ion_dir / "o_3.wgfa").write_text("1 2 883563.94 0.000e+00 2.5969e-05\n-1\n")
    # Z ion lower upper type gf deltaE_ryd C spline values
    (ion_dir / "o_3.splups").write_text(
        "8 3 1 2 2 0.0 1.033e-03 3.670e+01 4.830e-01 5.083e-01 5.287e-01\n-1\n"
    )
    return root


def test_read_scups_tree(tmp_path: Path):
    root = make_scups_tree(tmp_path)
    elj = cr.read_elj(root, "o", "iii")
    assert np.allclose(elj["j_v"][:3], [0.0, 1.0, 2.0])
    assert np.allclose(elj["ej"][:3], [0.0, 113.2, 306.2])
    assert "reference" not in elj
    elj_full = cr.read_elj(root, "o", "iii", all_info=True)
    assert "Example reference" in elj_full["reference"][0]

    aij = cr.read_aij(root, "o", "iii", level_num=3)
    assert aij["aij"][0, 1] > 0.0
    assert aij["aij"][0, 2] > 0.0

    omij = cr.read_omij(root, "o", "iii", temperature=[100.0, 1000.0], collision_format="auto")
    assert "collision_format" not in omij
    omij_full = cr.read_omij(root, "o", "iii", temperature=[100.0, 1000.0], collision_format="auto", all_info=True)
    assert omij_full["collision_format"] == "scups"
    assert omij["level1"][0] == 1
    assert omij["level2"][0] == 2
    assert omij["strength"].shape == (1, 2)


def test_atomneb_compatible_mode(tmp_path: Path):
    root = make_scups_tree(tmp_path)
    omij = cr.read_omij_atomneb(root, "o", "iii", temperature=[100.0, 1000.0])
    assert omij["level1"][0] == 0
    assert omij["level2"][0] == 0
    assert np.allclose(omij["strength"][0], [100.0, 1000.0])
    assert omij["level1"][1] == 1
    assert omij["level2"][1] == 2


def test_read_splups_tree(tmp_path: Path):
    root = make_splups_tree(tmp_path)
    elj = cr.read_elj(root, "o", 3)
    assert np.allclose(elj["g"][:2], [1.0, 3.0])
    elj_full = cr.read_elj(root, "o", 3, all_info=True)
    assert elj_full["configuration"][0] == "2s2.2p2"

    omij = cr.read_omij(root, "o", "iii", temperature=[100.0], collision_format="auto")
    omij_full = cr.read_omij(root, "o", "iii", temperature=[100.0], collision_format="auto", all_info=True)
    assert omij_full["collision_format"] == "splups"
    assert omij["level1"][0] == 1
    assert omij["level2"][0] == 2


def test_available_ions(tmp_path: Path):
    root = make_scups_tree(tmp_path)
    assert ("o", 3) in cr.available_ions(root)


def test_flexible_ion_names_and_default_root(tmp_path: Path):
    root = make_scups_tree(tmp_path)
    cr.set_root(root)
    for label in ["O III", "o iii", "o_iii", "O-III", "OIII", "o3"]:
        elj = cr.read_elj(label, level_num=2)
        assert np.allclose(elj["ej"], [0.0, 113.2])
    aij = cr.read_aij("o_iii", level_num=3, root=root)
    assert aij["level1"][0] == 1
