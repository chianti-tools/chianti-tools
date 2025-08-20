import numpy as np

from chianti_tools import ext


def test_iraf_ext_law_names_are_available():
    laws = ext.list_ext_laws()
    for name in ["IRAF_GAL", "IRAF_GAL1", "IRAF_GAL2", "IRAF_GAL3", "IRAF_CCM", "IRAF_JBK", "IRAF_SMC", "IRAF_LMC"]:
        assert name in laws


def test_iraf_reddening_laws_match_reference_halpha_values():
    # Reference values are the H-alpha f(lambda) values from the IRAF/STSDAS-style
    # pyEQUIB reddening-law implementations, normalized to f(Hbeta)=0.
    expected = {
        "IRAF_GAL": -0.32013816,
        "IRAF_GAL1": -0.32013816,
        "IRAF_GAL2": -0.30925984,
        "IRAF_GAL3": -0.29756615,
        "IRAF_CCM": -0.29756615,
        "IRAF_JBK": -0.33113684,
        "IRAF_SMC": -0.22659261,
        "IRAF_LMC": -0.30871187,
    }
    for law, ref in expected.items():
        assert np.isclose(ext.redlaw(6563.0, ext_law=law), ref, atol=1e-7)


def test_iraf_extinction_laws_are_vectorized_and_hbeta_normalized():
    wave = np.array([4861.0, 5007.0, 6563.0])
    vals = ext.redlaw(wave, ext_law="IRAF_GAL2")
    assert vals.shape == wave.shape
    assert vals[0] < 1e-3  # GAL2 is tabulated and close to, but not exactly, zero at 4861 A.
    assert vals[-1] < 0.0


def test_law_keyword_alias_matches_ext_law_keyword():
    wave = np.array([4861.0, 5007.0, 6563.0])
    a = ext.redlaw(wave, ext_law="IRAF_GAL2")
    b = ext.redlaw(wave, law="IRAF_GAL2")
    assert np.allclose(a, b)


def test_redlaw_x_returns_expected_hbeta_and_shape():
    wave = np.array([4861.0, 5007.0, 6563.0])
    xvals = ext.redlaw_x(wave, law="IRAF_GAL3")
    expected_hbeta = (1.015452 * 3.1) + 0.461000
    assert xvals.shape == wave.shape
    assert np.isclose(xvals[0], expected_hbeta, atol=5e-4)
    assert xvals[-1] < xvals[0]


def test_redlaw_x_supports_iraf_jbk():
    wave = np.array([4861.3, 5007.0, 6563.0])
    xvals = ext.redlaw_x(wave, law="IRAF_JBK")
    assert xvals.shape == wave.shape
    assert np.isclose(xvals[0], 3.675, atol=1e-3)
    assert xvals[-1] < xvals[0]


def test_gal_smc_lmc_match_pyequib_style_laws():
    assert np.isclose(ext.redlaw(6563.0, law="GAL"), -0.32013816, atol=1e-7)
    assert np.isclose(ext.redlaw(6563.0, law="SMC"), -0.22659261, atol=1e-7)
    assert np.isclose(ext.redlaw(6563.0, law="LMC"), -0.30871187, atol=1e-7)
    assert not np.isclose(ext.redlaw(6563.0, law="GAL"), ext.redlaw(6563.0, law="CCM"))


def test_redlaw_x_gal_smc_lmc_are_not_ccm_aliases():
    wave = np.array([4861.0, 6563.0])
    assert np.allclose(ext.redlaw_x(wave, law="GAL"), ext.redlaw_x(wave, law="IRAF_GAL"))
    assert np.allclose(ext.redlaw_x(wave, law="SMC"), ext.redlaw_x(wave, law="IRAF_SMC"))
    assert np.allclose(ext.redlaw_x(wave, law="LMC"), ext.redlaw_x(wave, law="IRAF_LMC"))
    assert not np.allclose(ext.redlaw_x(wave, law="SMC"), ext.redlaw_x(wave, law="CCM"))


def test_public_pyequib_style_law_names_match_iraf_aliases():
    wave = np.array([3727.0, 4861.0, 6563.0])
    pairs = [
        ("GAL", "IRAF_GAL"),
        ("GAL2", "IRAF_GAL2"),
        ("JBK", "IRAF_JBK"),
        ("SMC", "IRAF_SMC"),
        ("LMC", "IRAF_LMC"),
    ]
    for public, alias in pairs:
        assert np.allclose(ext.redlaw(wave, law=public), ext.redlaw(wave, law=alias))
        assert np.allclose(ext.redlaw_x(wave, law=public), ext.redlaw_x(wave, law=alias))
    assert not np.allclose(ext.redlaw(wave, law="GAL"), ext.redlaw(wave, law="CCM"))
