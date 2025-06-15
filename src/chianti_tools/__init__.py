"""CHIANTI atomic-data, emissivity, and diagnostic toolkit.

`chianti_tools` reads CHIANTI atomic-data folders directly and provides
starter n-level atom, emissivity, diagnostic, X-ray, conversion, and
recombination-data utilities.

The project is independent of ChiantiPy. ChiantiPy remains the official CHIANTI
spectral-modeling interface; `chianti_tools` is intended for lightweight direct
data access and custom post-processing workflows across CHIANTI 6--11 and
Cloudy-converted CHIANTI 9-style data.
"""

from . import atom, convert, diagnostics, emissivity, io, rc, solver, xray

from .io import (
    Level,
    RadiativeTransition,
    CollisionTransition,
    available_ions,
    set_root,
    get_root,
    parse_ion_name,
    clean_reference_line,
    extract_references,
    find_collision_file,
    get_root,
    set_root,
    parse_ion_name,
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

from .solver import calc_populations, calc_crit_density
from .emissivity import calc_emissivity
from .diagnostics import calc_temperature, calc_density, calc_abundance, print_ionic

__version__ = "0.1.4"

__all__ = [
    "__version__",
    "atom",
    "convert",
    "diagnostics",
    "emissivity",
    "io",
    "rc",
    "solver",
    "xray",
    "Level",
    "RadiativeTransition",
    "CollisionTransition",
    "available_ions",
    "set_root",
    "get_root",
    "parse_ion_name",
    "clean_reference_line",
    "extract_references",
    "find_collision_file",
    "get_root",
    "set_root",
    "parse_ion_name",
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
    "calc_populations",
    "calc_crit_density",
    "calc_emissivity",
    "calc_temperature",
    "calc_density",
    "calc_abundance",
    "print_ionic",
]
