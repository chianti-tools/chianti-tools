"""Direct CHIANTI folder reader for Ej, Aij, and Ωij/Υij data."""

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

__all__ = [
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


def run_chianti2atomneb(argv=None):
    """Run the bundled CHIANTI-to-AtomNeb FITS converter.

    This imports astropy only when the converter is actually run.
    """
    from .chianti2atomneb import main
    return main(argv)
