from __future__ import annotations

from pathlib import Path

import pytest

from chianti_tools import pie


ROOT = Path(__file__).resolve().parents[1]
ATOMIC = ROOT / "atomic"

ROMAN = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX"]


def test_pie_calc_ion_fractions_accepts_o_iii_aliases():
    """Public PIE helper accepts common O III spelling variants."""
    aliases = ["O III", "o iii", "o_iii", "O-III", "OIII", "o3"]
    values = [
        pie.calc_ion_fractions(
            alias,
            te=11300.0,
            ne=1800.0,
            teff=103000.0,
            logu=-3.5,
            atomic_data_root=ATOMIC,
            solver="python",
        )
        for alias in aliases
    ]

    for value in values[1:]:
        assert value == pytest.approx(values[0], rel=1e-12, abs=1e-12)


def test_pie_ion_alias_parser_is_consistent_for_all_oxygen_stages():
    """The same alias forms work for O I through O IX."""
    for stage, roman in enumerate(ROMAN, start=1):
        expected = ("O", stage - 1)
        aliases = [
            f"O {roman}",
            f"o {roman.lower()}",
            f"o_{roman.lower()}",
            f"O-{roman}",
            f"O{roman}",
            f"o{stage}",
        ]
        for alias in aliases:
            assert pie._parse_ion_or_element(alias) == expected
