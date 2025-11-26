
from pathlib import Path


def test_cie_example_docstrings_quote_multiword_ions():
    bench = Path("examples/benchmark_cie_methods.py").read_text()
    cie = Path("examples/cie_ion_fraction.py").read_text()

    assert 'python examples/benchmark_cie_methods.py "O III"' in bench
    assert 'python examples/benchmark_cie_methods.py "Fe XVII" --logT-min 5 --logT-max 8' in bench
    assert 'python examples/benchmark_cie_methods.py --root /path/to/chianti "O III"' in bench

    assert 'python examples/cie_ion_fraction.py "O III" 1e5' in cie
    assert 'python examples/cie_ion_fraction.py "o_iii" 5.5 --log-temperature' in cie
    assert 'python examples/cie_ion_fraction.py --root /path/to/chianti "Fe XVII" 1e6' in cie
    assert 'python examples/cie_ion_fraction.py --method fit "O III" 1e5' in cie
