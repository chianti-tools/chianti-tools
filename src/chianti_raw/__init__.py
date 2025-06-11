"""Lightweight raw-file reader for CHIANTI atomic data.

`chianti_raw` reads CHIANTI atomic-data folders directly, without requiring
ChiantiPy or AtomNeb FITS conversion.

Supported data:
- `.elvlc` energy levels
- `.wgfa` transition probabilities
- `.scups` original CHIANTI 8/9/10/11 electron collision strengths
- `.splups` CHIANTI 6/7 and Cloudy-converted CHIANTI 9 collision strengths
"""

from .core import (
    Level,
    RadiativeTransition,
    CollisionTransition,
    available_ions,
    clean_reference_line,
    extract_references,
    find_collision_file,
    int_to_roman,
    ion_path,
    read_aij,
    read_aij_raw,
    read_collisions_raw,
    read_elj,
    read_ion,
    read_levels_raw,
    read_omij,
    read_omij_atomneb,
    read_scups_raw,
    read_splups_raw,
    roman_to_int,
)

__version__ = "0.1.1"

__all__ = [
    "__version__",
    "Level",
    "RadiativeTransition",
    "CollisionTransition",
    "available_ions",
    "clean_reference_line",
    "extract_references",
    "find_collision_file",
    "int_to_roman",
    "ion_path",
    "read_aij",
    "read_aij_raw",
    "read_collisions_raw",
    "read_elj",
    "read_ion",
    "read_levels_raw",
    "read_omij",
    "read_omij_atomneb",
    "read_scups_raw",
    "read_splups_raw",
    "roman_to_int",
]
