"""Kaastra & Mewe (1993), CDS J/A+AS/97/443, table3.

Yields are expected photon counts per primary vacancy, not probabilities.
Original fine-structure vacancy and emission identifiers are retained.
"""
from __future__ import annotations
from dataclasses import dataclass
from collections import defaultdict
from types import MappingProxyType
from pathlib import Path
from math import isfinite, fsum
import hashlib


@dataclass(frozen=True)
class FluorescenceRecord:
    """One published fluorescence transition following an initial vacancy.

    ``q`` is the initial charge; ``delta`` counts Auger electrons emitted
    before this photon (not the final cascade multiplicity). ``line_id``
    refers to KM93 table 1. Energies are approximate, in eV.
    """
    Z: int
    q: int
    shell: int
    delta: int
    line_id: int
    energy_eV: float
    photon_yield: float

    @property
    def emitting_charge(self):
        """Charge at emission, including the primary photoelectron."""
        return self.q + 1 + self.delta

    @property
    def mean_energy_eV(self):
        """Expected radiative energy per initial vacancy for this line."""
        return self.energy_eV * self.photon_yield


class FluorescenceYields:
    """Read CDS table3, preserving decimal photon yields without rescaling.

    ``records`` maps (Z,q,shell,delta,line_id) to immutable records;
    ``by_vacancy`` maps (Z,q,shell) to tuples of records in source order.
    Absent vacancies raise KeyError in aggregate methods: missing data do
    not establish zero fluorescence. No dependence on table2 coverage.
    """
    def __init__(self, path):
        path = Path(path)
        raw = path.read_bytes()
        records = {}
        groups = defaultdict(list)
        for number, line in enumerate(raw.decode('ascii').splitlines(), 1):
            if not line.strip() or line.lstrip().startswith(('#', '%')):
                continue
            if len(line) != 30:
                raise ValueError(f'invalid fluorescence record width at line {number}')
            try:
                z, st, s, d, il = (int(line[i:i+3]) for i in range(0, 15, 3))
                e, y = float(line[15:23]), float(line[23:30])
            except ValueError as exc:
                raise ValueError(f'invalid fluorescence fields at line {number}') from exc
            q = st - 1
            key = (z, q, s, d, il)
            if (not 1 <= z <= 30 or not 0 <= q < z or not 1 <= s <= 7
                    or not 0 <= d <= 9 or q+1+d >= z or not 1 <= il <= 22
                    or not isfinite(e) or e <= 0 or not isfinite(y) or y < 0
                    or key in records):
                raise ValueError(f'invalid or duplicate fluorescence record {key} at line {number}')
            record = FluorescenceRecord(z, q, s, d, il, e, y)
            records[key] = record
            groups[key[:3]].append(record)
        if not records:
            raise ValueError('no fluorescence records')
        self.records = MappingProxyType(records)
        self.by_vacancy = MappingProxyType({k: tuple(v) for k, v in groups.items()})
        self.sha256 = hashlib.sha256(raw).hexdigest()

    def mean_photon_number(self, Z, q, shell):
        """Expected number of fluorescence photons per initial vacancy."""
        return fsum(r.photon_yield for r in self.by_vacancy[Z, q, shell])

    def mean_energy_eV(self, Z, q, shell):
        """Expected total fluorescence energy per initial vacancy [eV]."""
        return fsum(r.mean_energy_eV for r in self.by_vacancy[Z, q, shell])
