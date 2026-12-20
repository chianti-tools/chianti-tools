"""Standalone, explicitly private D5e6e coefficient bundle.

No reference executable, source archive, environment variable or network access
is required. The pinned manifest identifies the exact approximate model; DR
2023 is inventory-only, not a replacement for the accepted HDR input.
"""
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import tempfile
from types import MappingProxyType

import numpy as np
from .. import cie
from . import high_temperature_policy as policy

MANIFEST_SHA256 = 'f20b5fbdc8acfb760db704a55c6d1bf42344ba4db32813a396e148cffa13dd88'
MANIFEST_PATH = 'manifests/high_temperature_v1.json'
LEGACY = ('col/cfit.dat', 'rec/table1.dat', 'die/hdr.dat', 'die/ldr.dat')
SCALING = 'col/high_temperature_scaling.dat'
RR = 'rec/badnell_rr_2023.dat'
DR = 'die/badnell_dr_2023.dat'
FILES = frozenset((*LEGACY, SCALING, RR, DR))


def read_scaling(text):
    """Require a complete triangular table of positive charge-indexed ratios."""
    a = np.zeros((30, 30))
    seen = set()
    for line in text.splitlines():
        p = line.split()
        if not p or p[0].startswith('#'):
            continue
        policy.check(len(p) == 3, 'scaling fields')
        z, q = map(int, p[:2])
        v = float(p[2])
        policy.check(1 <= z <= 30 and 0 <= q < z and np.isfinite(v)
                     and v > 0 and (z, q) not in seen, 'scaling row')
        seen.add((z, q))
        a[z-1, q] = v
    policy.check(len(seen) == 465, 'incomplete scaling table')
    return a


def read_badnell_dr_2023(text):
    """Parse paired C/E blocks, retaining signed coefficients and all states.

    E is in K; C multiplies T**(-3/2). No rate extrapolation or use in
    the D5e6e solver is authorized by this inventory reader.
    """
    lines = text.splitlines()
    policy.check(bool(lines) and '(C)20230512' in lines[0], 'DR version')
    blocks = {}
    active = None
    for i, line in enumerate(lines[1:], 2):
        p = line.split()
        if not p or p[0].startswith('#'):
            continue
        if p[:4] == ['Z', 'N', 'M', 'W']:
            kind = p[4][0] if len(p) > 4 else ''
            policy.check(kind in ('C', 'E') and p[4:] == [f'{kind}{j}' for j in range(1, 10)]
                         and kind not in blocks and (kind != 'E' or 'C' in blocks), 'DR block header')
            active = blocks[kind] = {}
            continue
        policy.check(active is not None and 5 <= len(p) <= 13, f'DR fields line {i}')
        z, n, m, w = map(int, p[:4])
        values = tuple(float(x.upper().replace('D', 'E')) for x in p[4:])
        key = z, n, m, w
        policy.check(1 <= n < z and m >= 1 and w >= 0 and all(np.isfinite(values))
                     and key not in active, f'DR row line {i}')
        active[key] = values
    policy.check(set(blocks) == {'C', 'E'} and bool(blocks['C'])
                 and blocks['C'].keys() == blocks['E'].keys(), 'DR paired keys')
    out = {}
    grounds = set()
    for k, c in blocks['C'].items():
        e = blocks['E'][k]
        policy.check(len(c) == len(e) and min(e) >= 0, 'DR paired terms')
        if k[2] == 1:
            policy.check(k[:2] not in grounds, 'DR duplicate ground state')
            grounds.add(k[:2])
        out[k] = (c, e)
    return out


@dataclass(frozen=True)
class StandaloneData:
    atomic: cie.AtomicFitData
    scaling: np.ndarray
    rr: object
    dr_inventory: object

    def model(self, layout, abundance):
        """Build the exact previous opt-in approximate solver (DR inventory unused)."""
        return policy.Model(layout, abundance, self.atomic, self.scaling, self.rr)


def load(root, *, confirm_private_approximate=False):
    """Load only the pinned private v1 dataset, fail closed on missing/corrupt input.

    Explicit root is the atomic directory. No discovery, download, or external
    source invocation. All inputs are checked each load, including after warm use.
    """
    policy.check(confirm_private_approximate is True, 'private approximate data requires explicit opt-in')
    root = Path(root).resolve()
    manifest = (root / MANIFEST_PATH).read_bytes()
    policy.check(sha256(manifest).hexdigest() == MANIFEST_SHA256, 'high-T manifest identity')
    m = json.loads(manifest)
    policy.check(m['public_distribution'] is False and set(m['files']) == FILES, 'high-T manifest scope')
    raw = {}
    for name, item in m['files'].items():
        p = root / name
        policy.check(p.resolve().is_relative_to(root), 'data path escapes root')
        b = p.read_bytes()
        policy.check(len(b) == item['bytes'] and sha256(b).hexdigest() == item['sha256'], f'data identity: {name}')
        raw[name] = b
    scaling = read_scaling(raw[SCALING].decode())
    scaling = np.frombuffer(scaling.tobytes(), dtype=np.float64).reshape(30, 30)
    rr = policy.read_c25_rr(raw[RR].decode())
    dr = read_badnell_dr_2023(raw[DR].decode())
    # Parse a snapshot of the verified bytes, bypassing legacy mtime-based caching.
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        for name in LEGACY:
            dest = p / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(raw[name])
        atomic = cie.AtomicFitData(
            col=MappingProxyType(cie._parse_col(p / LEGACY[0])),
            rr=MappingProxyType(cie._parse_rr(p / LEGACY[1])),
            hdr=MappingProxyType(cie._parse_hdr(p / LEGACY[2])),
            ldr=MappingProxyType(cie._parse_ldr(p / LEGACY[3])),
            path=root)
    return StandaloneData(atomic, scaling, MappingProxyType(rr), MappingProxyType(dr))
