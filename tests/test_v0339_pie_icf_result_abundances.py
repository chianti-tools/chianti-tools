from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from chianti_tools import icf
from chianti_tools.pie import IcfValue


def _fake_pie_result(with_samples: bool = True):
    samples = None
    if with_samples:
        samples = [
            {"icf_O": 1.1, "icf_N": 3.9, "icf_Ne": 2.4, "icf_S": 1.4, "icf_Cl": 2.9, "icf_Ar": 1.6, "icf_C": 2.1},
            {"icf_O": 1.3, "icf_N": 4.1, "icf_Ne": 2.6, "icf_S": 1.6, "icf_Cl": 3.1, "icf_Ar": 1.8, "icf_C": 2.3},
        ]
    return SimpleNamespace(
        icf={
            "O": IcfValue(value=1.2),
            "N": IcfValue(value=4.0),
            "Ne": IcfValue(value=2.5),
            "S": IcfValue(value=1.5),
            "Cl": IcfValue(value=3.0),
            "Ar": IcfValue(value=1.7),
            "C": IcfValue(value=2.2),
        },
        samples=samples,
    )


def test_calc_element_abundance_scheme_pie_requires_precomputed_icf_result():
    ions = {"O+": 1.0e-4, "O++": 3.0e-4}
    with pytest.raises(ValueError, match="icf_result is required"):
        icf.calc_element_abundance("O", ions, scheme="pie")


def test_calc_element_abundance_scheme_pie_applies_precomputed_global_icf():
    ions = {"O+": 1.0e-4, "O++": 3.0e-4, "N+": 2.0e-5, "Ne++": 5.0e-5}
    pie = _fake_pie_result()

    oxygen = icf.calc_element_abundance("O", ions, scheme="pie", icf_result=pie)
    nitrogen = icf.calc_element_abundance("N", ions, scheme="pie", icf_result=pie)

    assert oxygen.scheme == "pie"
    assert oxygen.observed == pytest.approx(4.0e-4)
    assert oxygen.icf == pytest.approx(1.2)
    assert oxygen.value == pytest.approx(4.8e-4)
    assert nitrogen.observed == pytest.approx(2.0e-5)
    assert nitrogen.value == pytest.approx(8.0e-5)


def test_calc_total_abundances_scheme_pie_reuses_one_icf_result():
    ions = {
        "O+": 1.0e-4,
        "O++": 3.0e-4,
        "N+": 2.0e-5,
        "Ne++": 5.0e-5,
        "S+": 1.0e-6,
        "S++": 2.0e-6,
        "Cl++": 1.0e-8,
        "Cl3+": 2.0e-8,
        "Ar++": 1.0e-7,
        "Ar3+": 2.0e-7,
        "C++": 3.0e-4,
    }
    totals = icf.calc_total_abundances(
        ions,
        scheme="pie",
        icf_result=_fake_pie_result(),
        elements=("O", "N", "Ne", "S", "Cl", "Ar", "C"),
    )
    assert set(totals) == {"O", "N", "Ne", "S", "Cl", "Ar", "C"}
    assert totals["Cl"].observed == pytest.approx(3.0e-8)
    assert totals["Cl"].value == pytest.approx(9.0e-8)
    assert totals["Ar"].observed == pytest.approx(3.0e-7)


def test_calc_element_abundance_mc_scheme_pie_uses_icf_samples_without_rerunning_solver():
    ions = {
        "N+": np.array([2.0e-5, 2.2e-5]),
        "O+": np.array([1.0e-4, 1.1e-4]),
        "O++": np.array([3.0e-4, 2.9e-4]),
    }
    result = icf.calc_element_abundance_mc(
        "N",
        ions,
        scheme="pie",
        icf_result=_fake_pie_result(),
        keep_samples=True,
    )
    assert result.scheme == "pie"
    assert result.samples is not None
    assert result.icf_samples is not None
    assert result.samples.tolist() == pytest.approx([2.0e-5 * 3.9, 2.2e-5 * 4.1])
    assert "not rerun" in result.note


def test_calc_total_abundances_mc_scheme_pie_accepts_icf_result():
    ions = {
        "O+": np.array([1.0e-4, 1.1e-4]),
        "O++": np.array([3.0e-4, 2.9e-4]),
        "N+": np.array([2.0e-5, 2.2e-5]),
        "Ne++": np.array([5.0e-5, 5.2e-5]),
    }
    totals = icf.calc_total_abundances_mc(
        ions,
        scheme="pie",
        icf_result=_fake_pie_result(),
        elements=("O", "N", "Ne"),
        keep_samples=True,
    )
    assert set(totals) == {"O", "N", "Ne"}
    assert totals["O"].samples is not None
    assert totals["O"].samples.tolist() == pytest.approx([(1.0e-4 + 3.0e-4) * 1.1, (1.1e-4 + 2.9e-4) * 1.3])


def test_calc_element_abundance_mc_scheme_pie_uses_icf_sample_count_for_scalar_ions():
    result = icf.calc_element_abundance_mc(
        "O",
        {"O+": 1.0e-4, "O++": 3.0e-4},
        scheme="pie",
        icf_result=_fake_pie_result(),
        keep_samples=True,
    )
    assert result.samples is not None
    assert result.samples.tolist() == pytest.approx([4.0e-4 * 1.1, 4.0e-4 * 1.3])
