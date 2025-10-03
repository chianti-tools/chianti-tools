import numpy as np

from chianti_tools.diagnostics import DiagnosticResult
from chianti_tools import icf


def _dr(samples):
    samples = np.asarray(samples, dtype=float)
    q16, q50, q84 = np.percentile(samples, [16, 50, 84])
    return DiagnosticResult(float(q50), float(q50 - q16), float(q84 - q50), samples=samples)


def test_adf_mc_uses_sample_arrays():
    orl = _dr([2.0, 4.0, 6.0])
    cel = _dr([1.0, 2.0, 3.0])
    res = icf.calc_adf_mc(orl, cel, keep_samples=True)
    assert np.allclose(res.samples, [2.0, 2.0, 2.0])
    assert res.value == 2.0


def test_total_abundance_mc_helium_sample_sum():
    ions = {"He+": _dr([0.10, 0.11, 0.12]), "He++": _dr([0.01, 0.02, 0.03])}
    res = icf.calc_element_abundance_mc("He", ions, keep_samples=True)
    assert np.allclose(res.samples, [0.11, 0.13, 0.15])
    assert np.isclose(res.value, 0.13)


def test_total_abundances_mc_returns_requested_ratios():
    ions = {
        "He+": _dr([0.1, 0.1, 0.1]),
        "O+": _dr([1.0e-5, 2.0e-5, 3.0e-5]),
        "O++": _dr([4.0e-5, 5.0e-5, 6.0e-5]),
        "N+": _dr([1.0e-6, 2.0e-6, 3.0e-6]),
    }
    out = icf.calc_total_abundances_mc(ions, elements=("O", "N", "N/O"), keep_samples=True)
    assert set(out) == {"O", "N", "N/O"}
    assert len(out["O"].samples) == 3
    assert np.all(np.isfinite(out["N/O"].samples))


def test_mc_sample_length_mismatch_raises():
    ions = {"He+": _dr([0.1, 0.2]), "He++": _dr([0.01, 0.02, 0.03])}
    try:
        icf.calc_element_abundance_mc("He", ions)
    except ValueError as exc:
        assert "same length" in str(exc)
    else:  # pragma: no cover
        raise AssertionError("Expected ValueError for mismatched sample lengths")
