from pathlib import Path


def test_zero_heii_branch_option_and_softest_default_documented():
    text = Path('examples/benchmark_pie_line_ratio_dm90_apjs257.py').read_text()
    assert '--zero-heii-branch' in text
    assert 'choices=("softest", "best")' in text
    assert 'default="softest"' in text
    assert 'softest matching Teff branch' in text
