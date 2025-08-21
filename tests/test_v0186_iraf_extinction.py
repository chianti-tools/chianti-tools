import numpy as np

from chianti_tools import ext


def test_public_ext_law_names_match_pyequib_style():
    assert ext.list_ext_laws() == ["GAL", "GAL2", "CCM", "JBK", "FM", "SMC", "LMC"]


def test_reddening_laws_match_reference_halpha_values():
    # Reference H-alpha f(lambda) values for the public laws.  GAL/GAL2/CCM/JBK/FM
    # follow the pyEQUIB-style implementations.  SMC/LMC are the smooth
    # chianti-tools SMC/LMC-style curves used for practical plotting.
    expected = {
        "GAL": -0.32013816,
        "GAL2": -0.30925984,
        "CCM": -0.29756615,
        "JBK": -0.33113684,
        "FM": -0.35054942,
        "SMC": -0.31926922,
        "LMC": -0.28211784,
    }
    for law, ref in expected.items():
        assert np.isclose(ext.redlaw(6563.0, law=law), ref, atol=1e-4)


def test_fitzpatrick_massa_fmlaw_variants_are_supported():
    assert np.isclose(ext.redlaw(6563.0, law="FM", fmlaw="GAL"), -0.35054942, atol=1e-4)
    assert np.isclose(ext.redlaw(6563.0, law="FM", fmlaw="AVGLMC"), -0.35053032, atol=1e-4)
    # LMC2 is very close to the default at H-alpha but must execute separately.
    assert np.isfinite(ext.redlaw(6563.0, law="FM", fmlaw="LMC2"))


def test_extinction_laws_are_vectorized():
    wave = np.array([4861.0, 5007.0, 6563.0])
    vals = ext.redlaw(wave, law="GAL2")
    assert vals.shape == wave.shape
    assert vals[-1] < 0.0


def test_law_keyword_alias_matches_ext_law_keyword():
    wave = np.array([4861.0, 5007.0, 6563.0])
    a = ext.redlaw(wave, ext_law="GAL2")
    b = ext.redlaw(wave, law="GAL2")
    assert np.allclose(a, b)


def test_redlaw_x_returns_expected_shape_and_values():
    wave = np.array([4861.0, 5007.0, 6563.0])
    xvals = ext.redlaw_x(wave, law="CCM")
    assert xvals.shape == wave.shape
    assert np.isclose(xvals[-1], 2.5350146, atol=1e-6)
    assert xvals[-1] < xvals[0]


def test_redlaw_x_supports_jbk_and_fm():
    wave = np.array([4861.0, 5007.0, 6563.0])
    for law in ["JBK", "FM"]:
        xvals = ext.redlaw_x(wave, law=law)
        assert xvals.shape == wave.shape
        assert np.all(np.isfinite(xvals))
        assert xvals[-1] < xvals[0]
