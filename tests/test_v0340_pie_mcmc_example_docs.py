from __future__ import annotations

from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]


def test_pie_mcmc_icf_abundance_example_exists_and_uses_global_pie_result():
    text = (ROOT / "examples" / "pie_mcmc_icf_abundance.py").read_text(encoding="utf-8")
    assert 'icf.calc_icfs(' in text
    assert 'scheme="pie"' in text
    assert 'error_method="mc"' in text
    assert 'return_samples=True' in text
    assert 'icf.calc_total_abundances_mc(' in text
    assert 'icf_result=pie_mc' in text
    assert 'The abundance step applies the precomputed PIE ICF samples and does not rerun' in text


def test_docs_rename_icf_subsection_and_document_pie_mc_workflow():
    for rel in ["docs/user_guide.md", "docs/sphinx/user_guide.md"]:
        text = (ROOT / rel).read_text(encoding="utf-8")
        assert "### 5.3 Ionization correction factors" in text
        assert "### 5.3 Classical ICFs" not in text
        assert "pie_mc = icf.calc_icfs(" in text
        assert "totals_mc = icf.calc_total_abundances_mc(" in text
        assert "examples/pie_mcmc_icf_abundance.py" in text
        assert "PIE is global" in text or "the ICF solution is global" in text


def test_latex_icf_subsection_and_listing_typo_fixed():
    text = (ROOT / "docs" / "latex" / "user_guide.tex").read_text(encoding="utf-8")
    assert re.search(r"\\subsection\{Ionization\s+correction\s+factors\}", text)
    assert not re.search(r"\\subsection\{Classical\s+ICFs\}", text)
    assert r"\texttt" in text
    assert "\t exttt" not in text
    assert "\nexttt" not in text
    assert "\x08egin" not in text
    assert r"\begin{lstlisting}[language=Python]" in text
    assert "pie_mc = icf.calc_icfs(" in text
    assert r"examples/pie\_mcmc\_icf\_abundance.py" in text
