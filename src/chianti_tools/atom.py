"""Atomic-data containers and convenience helpers."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Optional, Sequence

import numpy as np

from . import io


@dataclass
class IonAtomData:
    """Container for one ion's level, radiative, and collision data."""

    atom: str
    ion: str
    elj: dict[str, Any]
    aij: dict[str, Any]
    omij: dict[str, Any]

    @property
    def n_levels(self) -> int:
        return int(len(self.elj.get("level", [])))

    @property
    def energies_cm(self) -> np.ndarray:
        return np.asarray(self.elj["ej"], dtype=float)

    @property
    def statistical_weights(self) -> np.ndarray:
        return np.asarray(self.elj["g"], dtype=float)

    @property
    def a_matrix(self) -> np.ndarray:
        return np.asarray(self.aij["aij"], dtype=float)


def read_atom_data(
    chianti_root: str,
    atom: str,
    ion: str | int,
    level_num: Optional[int] = None,
    temperature: Optional[Sequence[float]] = None,
    collision_format: str = "auto",
) -> IonAtomData:
    """Read all atomic data for one ion and return an IonAtomData object."""

    data = io.read_ion(
        chianti_root,
        atom,
        ion,
        level_num=level_num,
        temperature=temperature,
        collision_format=collision_format,
    )
    return IonAtomData(atom=str(atom).lower(), ion=str(ion), **data)


def levels_to_pairs(levels: str | Sequence[int]) -> list[tuple[int, int]]:
    """Parse pyEQUIB-style level strings into 1-based transition pairs.

    Examples
    --------
    ``"3,4/"`` becomes ``[(3, 4)]`` and ``"1,2,1,3/"`` becomes
    ``[(1, 2), (1, 3)]``.
    """

    if isinstance(levels, str):
        text = levels.strip().strip("/")
        if not text:
            return []
        vals = [int(x.strip()) for x in text.split(",") if x.strip()]
    else:
        vals = [int(x) for x in levels]
    if len(vals) % 2 != 0:
        raise ValueError(f"Level list must contain pairs, got {levels!r}")
    return [(vals[i], vals[i + 1]) for i in range(0, len(vals), 2)]
