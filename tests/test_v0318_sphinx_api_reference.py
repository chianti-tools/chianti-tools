from pathlib import Path


MODULE_ORDER = [
    "chianti_tools",
    "chianti_tools.cel",
    "chianti_tools.rc",
    "chianti_tools.ext",
    "chianti_tools.cie",
    "chianti_tools.diagnostics",
    "chianti_tools.icf",
    "chianti_tools.xray",
    "chianti_tools.io",
    "chianti_tools.atom",
    "chianti_tools.solver",
    "chianti_tools.emissivity",
    "chianti_tools.convert",
]


def test_sphinx_index_has_separate_api_reference_after_user_guide():
    index = Path("docs/sphinx/index.rst").read_text(encoding="utf-8")
    assert "   user_guide\n   api_reference\n   validation_report" in index


def test_api_reference_is_grouped_by_requested_module_names():
    text = Path("docs/sphinx/api_reference.rst").read_text(encoding="utf-8")
    assert text.startswith("chianti-tool api reference")
    positions = []
    for module in MODULE_ORDER:
        heading = f"\n{module}\n{'-' * len(module)}\n"
        assert heading in text
        assert f".. automodule:: {module}\n   :no-members:" in text
        positions.append(text.index(heading))
    assert positions == sorted(positions)


def test_api_reference_lists_public_functions_under_module_groups():
    text = Path("docs/sphinx/api_reference.rst").read_text(encoding="utf-8")
    assert ".. autofunction:: chianti_tools.cel.list_diagnostics" in text
    assert ".. autofunction:: chianti_tools.rc.calc_emiss_h_beta" in text
    assert ".. autofunction:: chianti_tools.ext.redlaw" in text
    assert ".. autofunction:: chianti_tools.cie.calc_ion_fraction" in text
    assert ".. autofunction:: chianti_tools.diagnostics.calc_temperature" in text
    assert ".. autofunction:: chianti_tools.icf.calc_element_abundance" in text
    assert ".. autofunction:: chianti_tools.xray.wavelength_to_energy_keV" in text
    assert ".. autofunction:: chianti_tools.io.read_elj" in text
    assert ".. autofunction:: chianti_tools.solver.calc_populations" in text
    assert ".. autofunction:: chianti_tools.emissivity.calc_emissivity" in text
    assert ".. autofunction:: chianti_tools.convert.run_converter" in text


def test_api_reference_generator_is_called_by_sphinx_conf():
    conf = Path("docs/sphinx/conf.py").read_text(encoding="utf-8")
    assert "spec_from_file_location" in conf
    assert "generate_api_reference.py" in conf
    assert "build_api_reference" in conf


def test_sidebar_default_navigation_script_is_configured():
    js_path = Path("docs/sphinx/_static/custom.js")
    js = js_path.read_text(encoding="utf-8")
    assert "expandItem(userGuide)" in js
    assert "user_guide" in js
    assert "api_reference" in js
    assert "validation_report" in js
