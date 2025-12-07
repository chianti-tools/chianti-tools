from __future__ import annotations

import importlib.util
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PN_EXAMPLE = ROOT / "examples" / "pn_icf_abundance_workflow_dms14.py"
PB6_EXAMPLE = ROOT / "examples" / "pb6_mcmc_cel_ionic_abundances_dms14.py"


def test_pn_dms14_example_uses_dms14_scheme_and_documents_variables():
    text = PN_EXAMPLE.read_text(encoding="utf-8")
    assert 'scheme="DMS14"' in text
    assert "omega = O++ / (O+ + O++)" in text
    assert "upsilon = He++ / (He+ + He++)" in text
    assert "calc_total_abundances(" in text
    assert "calc_total_abundances_mc" in text


def test_pb6_dms14_example_uses_monte_carlo_dms14_totals():
    text = PB6_EXAMPLE.read_text(encoding="utf-8")
    assert 'scheme="DMS14"' in text
    assert "calc_total_abundances_mc(" in text
    assert "_representative_ionic_abundances" in text
    assert "keep_samples=True" in text
    assert "pb6_mcmc_cel_ionic_abundances_dms14.py" in text


def test_pb6_dms14_example_imports_without_running_main():
    spec = importlib.util.spec_from_file_location("pb6_mcmc_cel_ionic_abundances_dms14", PB6_EXAMPLE)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    assert module._icf_label_for_spec(module.AbundanceSpec("o_iii", 5006.84, "O^2+", "[O III]", "te_o3", "ne_cl3", "")) == "O++"
