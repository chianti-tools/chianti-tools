from pathlib import Path
import numpy as np
import chianti_tools as ct


TABLE4_MINI = """\
PNG278.8+04.9|PB 6         |K91 |4363.21 |[O III]   |4363.21 |  17.100  | 0.0|  19.904  | -1.0| 1.3 |F2    |2p2 1D |2p2 1S  | 5| 1
PNG278.8+04.9|PB 6         |D21 |4958.91 |[O III]   |4960.39 | 383.101  | 0.4| 371.794  | -0.6| 0.5 |F1    |2p2 3P |2p2 1D  | 3| 5
PNG278.8+04.9|PB 6         |D21 |5006.84 |[O III]   |5008.38 |1243.383  | 0.8|1189.087  | -1.2| 1.0 |F1    |2p2 3P |2p2 1D  | 5| 5
PNG278.8+04.9|PB 6         |D21 |4471.50 |He I      |4472.51 |   2.061  | 1.5|   2.322  | -2.2| 2.2 |V14   |2p 3P* |4d 3D   | 9|15
PNG278.8+04.9|PB 6         |K91 |3726.03 |[O II]    |3726.03 |  50.700  | 0.0|  69.898  | -2.2| 2.6 |F1    |2p3 4S*|2p3 2D* | 4| 4
PNG278.8+04.9|PB 6         |K91 |3728.82 |[O II]    |3728.82 |         *|    |         *|     |     |F1    |2p3 4S*|2p3 2D* | 4| 6
"""


def _write_table(tmp_path: Path):
    path = tmp_path / "table4.dat"
    path.write_text(TABLE4_MINI)
    return path


def test_read_cds_line_table_normalizes_rows(tmp_path):
    table = ct.read_line_table(_write_table(tmp_path), format="cds")
    assert len(table) == 6
    assert table[0]["line_label"] == "O3_4363A"
    assert table[0]["ion"] == "o_iii"
    assert table[0]["line_kind"] == "CEL"
    assert table[3]["line_label"] == "He1_4472A"
    assert table[3]["line_kind"] == "RL"
    assert table[5]["is_blend"] is True
    assert table[5]["blend_parent_index"] == 4


def test_select_object_and_line_lookup(tmp_path):
    table = ct.read_line_table(_write_table(tmp_path))
    pb6 = ct.select_object(table, name="PB 6")
    assert len(pb6) == 6
    assert ct.get_line_intensity(pb6, "O3_4363A") == 19.904
    assert ct.get_line_intensity(pb6, ion="o_iii", wavelength=5007) == 1189.087


def test_calc_line_ratio_from_table(tmp_path):
    table = ct.read_line_table(_write_table(tmp_path))
    pb6 = ct.select_object(table, png="PNG278.8+04.9")
    expected = 19.904 / (371.794 + 1189.087)
    assert np.isclose(
        ct.calc_line_ratio_from_table(pb6, ion="o_iii", wave_ratio="4363/(5007+4959)"),
        expected,
    )
    assert np.isclose(
        ct.calc_line_ratio_from_table(pb6, ratio="O3_4363A/(O3_5007A+O3_4959A)"),
        expected,
    )


def test_parse_and_make_line_labels():
    parsed = ct.parse_line_label("Ne3_15.5um")
    assert parsed["ion"] == "ne_iii"
    assert parsed["wavelength"] == 15.5
    assert parsed["unit"] == "um"
    assert ct.make_line_label("[N II]", 6583.50) == "N2_6584A"
    assert ct.make_line_label("H 4", 4861.33) == "H1_4861A"
