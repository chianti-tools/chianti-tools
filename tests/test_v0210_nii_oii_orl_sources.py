from pathlib import Path
import numpy as np

from chianti_tools import rc


def _make_fsl13(root: Path):
    folder = root / "rc_n_iii_FSL13"
    folder.mkdir(parents=True)
    for k, scale in zip((3, 4, 5, 6), (1.0, 1.2, 1.4, 1.6)):
        vals = " ".join(f"{scale * (i + 1):.6e}" for i in range(7))
        (folder / f"table{k}.dat").write_text(f"5679.56 {vals}\n", encoding="ascii")


def _make_ssb17(root: Path):
    folder = root / "rc_o_iii_SSB17"
    folder.mkdir(parents=True)
    rows = [
        "Line 1 Wavelength [A] 4649.13 Case B",
        "log10(T) 2.0 2.2",
        "2.000 1.00e-25 1.10e-25",
        "2.100 1.20e-25 1.30e-25",
    ]
    (folder / "OIIlines_ABC").write_text("\n".join(rows) + "\n", encoding="ascii")


def test_read_n_ii_fsl13_and_emissivity(tmp_path):
    _make_fsl13(tmp_path)
    data = rc.read_n_ii_fsl13_data(tmp_path)
    assert data["wavelength"].size == 1
    assert data["Aeff"][0].shape == (4, 7)
    emiss = rc.calc_emiss_n_ii_rl(1000.0, 100.0, 5679.56, n_ii_rc_data=data, source="FSL13")
    assert np.isfinite(emiss)
    assert emiss > 0


def test_read_o_ii_ssb17_and_emissivity(tmp_path):
    _make_ssb17(tmp_path)
    data = rc.read_o_ii_ssb17_data(tmp_path, case="B")
    assert data["wavelength"].size == 1
    assert data["Aeff"][0].shape == (2, 2)
    emiss = rc.calc_emiss_o_ii_rl(100.0, 100.0, 4649.13, o_ii_rc_data=data, source="SSB17")
    assert np.isfinite(emiss)
    assert emiss > 0


def test_atomneb_compatible_aeff_readers_filter_wavelength_range(tmp_path):
    _make_fsl13(tmp_path)
    _make_ssb17(tmp_path)
    nii = rc.read_aeff_n_ii_fsl13(
        atom=None,
        ion=None,
        wavelength_range=[5600.0, 5700.0],
        wavelength=True,
        rc_root=tmp_path,
    )
    assert np.allclose(nii["wavelength"], [5679.56])
    assert nii["aeff"][0].shape == (4, 7)
    assert "tr" in nii and "trans" in nii

    oii = rc.read_aeff_o_ii_ssb17(
        atom=None,
        ion=None,
        case1="B",
        wavelength_range=[4640.0, 4650.0],
        wavelength=True,
        rc_root=tmp_path,
    )
    assert np.allclose(oii["wavelength"], [4649.13])
    assert oii["aeff"][0].shape == (2, 2)
    assert "lower_term" in oii and "upper_term" in oii


def test_atomneb_compatible_output_len_is_number_of_lines(tmp_path):
    _make_fsl13(tmp_path)
    _make_ssb17(tmp_path)
    nii = rc.read_aeff_n_ii_fsl13(None, "n", "iii", [5600.0, 5700.0], wavelength=True, rc_root=tmp_path)
    oii = rc.read_aeff_o_ii_ssb17(None, "o", "iii", "B", [4640.0, 4650.0], wavelength=True, rc_root=tmp_path)
    assert len(nii) == 1
    assert len(oii) == 1


def test_ssb17_builds_orl_b_cache_from_full_oiilines_abc_over_txt_fixture(tmp_path):
    folder = tmp_path / "rc_o_iii_SSB17"
    folder.mkdir(parents=True)
    (folder / "OIIlines_ABC.txt").write_text("Line 1 Wavelength [A] 9999.00 Case B\nlog10(T) 2.0 2.2\n2.000 1e-25 1e-25\n", encoding="ascii")
    (folder / "OIIlines_ABC").write_text("Line 2 Wavelength [A] 4649.13 Case B\nlog10(T) 2.0 2.2\n2.000 2e-25 2e-25\n", encoding="ascii")
    assert rc.find_ssb17_oii_lines(tmp_path).name == "OIIlines_ABC_ORL_b"
    data = rc.read_aeff_o_ii_ssb17(None, "o", "iii", "B", [4640.0, 4650.0], wavelength=True, rc_root=tmp_path)
    assert np.allclose(data["wavelength"], [4649.13])


def test_ssb17_full_source_can_be_forced(tmp_path):
    folder = tmp_path / "rc_o_iii_SSB17"
    folder.mkdir(parents=True)
    (folder / "OIIlines_ABC").write_text("Line 2 Wavelength [A] 4649.13 Case B\nlog10(T) 2.0 2.2\n2.000 2e-25 2e-25\n", encoding="ascii")
    assert rc.find_ssb17_oii_lines(tmp_path, source="SSB17_full").name == "OIIlines_ABC"
    data = rc.read_o_ii_ssb17_data(tmp_path, case="B", o_ii_source="SSB17_full")
    assert data["source"] == "SSB17_full"
    assert np.allclose(data["wavelength"], [4649.13])


def test_build_o_ii_ssb17_orl_b_cache(tmp_path):
    _make_ssb17(tmp_path)
    out = rc.build_o_ii_ssb17_orl_b_cache(rc_root=tmp_path)
    assert out.name == "OIIlines_ABC_ORL_b"
    assert out.exists()
    data = rc.read_o_ii_ssb17_data(tmp_path, case="B")
    assert data["source"] == "SSB17_ORL_b"
    assert np.allclose(data["wavelength"], [4649.13])
