import numpy as np

from chianti_tools import xray


def test_xray_band_keys_and_parsing():
    assert xray.xray_band_label(0.5, 2.0) == "XRAY_0p5_2p0"
    assert xray.parse_band("XRAY_0p5_2p0") == (0.5, 2.0)
    assert xray.parse_xray_band_list("0.5-2.0,XRAY_0p6_1p0") == ["XRAY_0p5_2p0", "XRAY_0p6_1p0"]


def test_line_window_energy_range_and_mask():
    e1, e2 = xray.wavelength_window_to_energy_range(18.97, 0.03)
    assert e1 < xray.wavelength_to_energy_keV(18.97) < e2
    grid = np.linspace(e1 * 0.99, e2 * 1.01, 50)
    mask = xray.line_window_mask(grid, 18.97, 0.03)
    assert mask.any()


def test_atomdb_spectrum_conversion_and_band_integral():
    energy = np.array([0.5, 1.0, 2.0])
    photons = np.array([1.0, 2.0, 3.0])
    spec = xray.photon_spectrum_to_energy_spectrum(photons, energy)
    assert np.allclose(spec, photons * energy * xray.KEV_TO_ERG)
    got = xray.integrate_energy_spectrum(energy, spec, (0.6, 2.0))
    assert np.isclose(got, spec[1] + spec[2])


def test_volume_emissivity_helpers():
    assert np.isclose(xray.line_volume_emissivity(2.0, 3.0, 5.0, 0.1, 0.2), 0.6)
    assert np.isclose(xray.atomdb_volume_emissivity(2.0, 3.0, 5.0), 30.0)


def test_match_transition_by_wavelength_and_levels_string():
    aij = {"level1": [1, 1], "level2": [2, 3], "wavelength": [10.0, 20.0]}
    pairs = xray.match_transition_by_wavelength(aij, 20.01, 0.05)
    assert pairs == [(1, 3, 20.0)]
    assert xray.levels_string_from_pairs(pairs) == "1,3/"


def test_atomdb_linelist_helpers():
    rows = np.array(
        [
            (18.9725, 1.0e-15, 8, 8, 3, 1),
            (18.9671, 2.0e-15, 8, 8, 4, 1),
            (18.9700, 9.0e-15, 8, 7, 100, 20),
        ],
        dtype=[
            ("Lambda", "f8"),
            ("Epsilon", "f8"),
            ("Element", "i4"),
            ("Ion", "i4"),
            ("UpperLev", "i4"),
            ("LowerLev", "i4"),
        ],
    )
    mask = xray.atomdb_linelist_mask(rows, element=8, ion=8, lower_level=1, wavelength_min_A=18.96, wavelength_max_A=18.98)
    assert mask.tolist() == [True, True, False]
    coeff = xray.atomdb_linelist_energy_coeff(rows, mask=mask)
    expected = np.sum(rows["Epsilon"][:2] * xray.wavelength_to_energy_keV(rows["Lambda"][:2]) * xray.KEV_TO_ERG)
    assert np.isclose(coeff, expected)
    summary = xray.summarize_atomdb_linelist(rows, mask=mask)
    assert [(r[4], r[5]) for r in summary] == [(4, 1), (3, 1)]


def test_atomdb_matched_chianti_subset_logic_matches_upper_levels():
    pairs = [(1, 2, 18.9723), (1, 3, 18.9725), (1, 4, 18.9671)]
    atomdb_rows = [
        (18.9671, 1.0e-15, 8, 8, 4, 1),
        (18.9725, 1.0e-15, 8, 8, 3, 1),
    ]
    atomdb_uppers = {row[4] for row in atomdb_rows}
    subset = [pair for pair in pairs if pair[1] in atomdb_uppers]
    assert subset == [(1, 3, 18.9725), (1, 4, 18.9671)]
    assert xray.levels_string_from_pairs(subset) == "1,3,1,4/"


def test_explicit_pair_coefficient_helper_is_importable():
    assert hasattr(xray, "chianti_coeff_for_pairs_with_coronal_fallback")
