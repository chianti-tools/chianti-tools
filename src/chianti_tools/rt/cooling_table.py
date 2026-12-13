"""M12.5k.1: warm low-density ionic coefficient preparation.

This is a node-only reference table, not yet an interpolating or native
runtime backend. The accepted direct providers and their policies are unchanged.
Coefficients are erg cm^3 s^-1 per electron and ion, in ascending charge order.
"""
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType
import hashlib
import re
import numpy as np
from .state import IonLayout, _array
from .cooling_stationary import RobustChiantiCooling
from .thermal_losses import RecombinationThermalLosses, free_free_coefficients
from .continuum_losses import ChiantiContinuumLosses
from .cooling_comparison import PROCESSES

WARM_LAYOUT = IonLayout((1, 2, 6, 7, 8, 10, 12, 14, 16, 26))
POLICY = MappingProxyType(dict(density='low_density', missing='partial',
    exclude_inverted_radiative=True, generalized_metastable=True,
    total_recombination='omit', mao_unavailable='derivative',
    gaunt='sutherland', gaunt_outside='clip', temperature_scope='warm'))


def _mask(value, shape, name):
    a = np.asarray(value)
    if a.dtype != np.bool_ or a.shape != shape:
        raise ValueError(f'invalid {name} mask')
    a = a.copy(); a.setflags(write=False)
    return a


def _merge_sources(*sources):
    result = {}
    for source in sources:
        for name, digest in source.items():
            p = Path(name)
            if not name or p.is_absolute() or '..' in p.parts or not re.fullmatch(r'[0-9a-f]{64}', digest):
                raise ValueError(f'invalid atomic source record: {name}')
            if name in result and result[name] != digest:
                raise ValueError(f'conflicting atomic source hash: {name}')
            result[name] = digest
    return MappingProxyType(dict(sorted(result.items())))


@dataclass(frozen=True)
class ModernCoolingNodes:
    """Immutable owned arrays of six ionic coefficients and coverage masks.

    ``temperature_K`` is strictly increasing, in [1e4, 1e8].
    ``coefficients`` is (nT, 112, 6) in ``PROCESSES`` order. Missing
    coefficients are explicitly masked; zero does not imply completeness.
    No interpolation, finite-density, heating, or cold-temperature claim.
    """
    temperature_K: np.ndarray
    coefficients: np.ndarray
    missing_cel: np.ndarray
    partial_cel: np.ndarray
    missing_moment: np.ndarray
    total_override: np.ndarray
    mao_used: np.ndarray
    gaunt_outside: np.ndarray
    source_sha256: object

    def __post_init__(self):
        t = _array(self.temperature_K, 1, 'temperature_K')
        c = _array(self.coefficients, 3, 'coefficients')
        n = WARM_LAYOUT.nstages
        if len(t)<2 or np.any((t<1e4)|(t>1e8)) or np.any(np.diff(t)<=0) or np.any(np.diff(np.log(t))<=0):
            raise ValueError('require distinct increasing warm log-temperature nodes')
        if c.shape!=(len(t),n,6) or np.any(c<0):
            raise ValueError('invalid six-process coefficients')
        object.__setattr__(self,'temperature_K',t)
        object.__setattr__(self,'coefficients',c)
        for name,shape in [('missing_cel',(n,)),('partial_cel',(n,)),
                           ('missing_moment',(n,2)),('total_override',(n,)),
                           ('mao_used',(len(t),n)),('gaunt_outside',(len(t),n))]:
            object.__setattr__(self,name,_mask(getattr(self,name),shape,name))
        neutral=np.array(WARM_LAYOUT.offsets[:-1]); bare=np.array(WARM_LAYOUT.offsets[1:])-1
        if (np.any(c[:,bare,:3]) or np.any(c[:,neutral,3:]) or np.any(c[:,bare,4])
            or np.any(c[:,self.missing_cel,0]) or np.any(self.missing_cel & self.partial_cel)
            or np.any(c[:,:,3][...,self.missing_moment[:,0]])
            or np.any(c[:,:,4][...,self.missing_moment[:,1]])
            or np.any(c[:,self.total_override,3:5])
            or np.any(self.mao_used[:,self.missing_moment[:,0]])
            or np.any(self.gaunt_outside[:,neutral])):
            raise ValueError('inconsistent physical zeros or coverage masks')
        object.__setattr__(self,'source_sha256',_merge_sources(self.source_sha256))

    @property
    def layout(self):
        return WARM_LAYOUT

    @property
    def processes(self):
        return PROCESSES

    @property
    def policy(self):
        return POLICY


def assemble_modern_cooling_nodes(baseline, recombination, continuum):
    """Assemble exact nodes from accepted prepared CEL/DI/EA and RR/DR.

    Mao replacement and Sutherland factors are evaluated at these exact nodes.
    Do not supply an already Mao-modified recombination ledger. This function
    does not interpolate a direct reference or change the source policies.
    """
    t=baseline.temperature_K
    if (baseline.layout!=WARM_LAYOUT or recombination.layout!=WARM_LAYOUT
        or baseline.density_cm3 is not None or not np.array_equal(t,recombination.temperature_K)):
        raise ValueError('require matching ten-element low-density node grids')
    rec,used=continuum.apply_mao(recombination,unavailable='derivative')
    g,clip=continuum.gaunt_factor(WARM_LAYOUT,t,outside='clip',method='sutherland')
    coeff=np.concatenate((baseline.coefficients,rec.rr_loss[...,None],
                          rec.dr_loss[...,None],free_free_coefficients(WARM_LAYOUT,t,gaunt_factor=g)[...,None]),axis=2)
    return ModernCoolingNodes(t,coeff,baseline.missing_cel,baseline.partial_cel,
                              rec.missing_moment,rec.total_override,used,clip,
                              _merge_sources(baseline.source_sha256,rec.source_sha256,continuum.source_sha256))


def prepare_modern_cooling_nodes(chianti_root, *, temperature_K=None):
    """Generate a six-process float64 table using CHIANTI 11.0.2.

    Default grid is 801 log-spaced warm nodes. Alternative grids are explicit
    for later accuracy studies; they do not imply interpolation qualification.
    All original read-source hashes are reverified after preparation.
    """
    root=Path(chianti_root).resolve()
    if (root/'VERSION').read_text().strip()!='11.0.2':
        raise ValueError('require CHIANTI 11.0.2')
    t=_array(np.geomspace(1e4,1e8,801) if temperature_K is None else temperature_K,1,'temperature_K')
    if len(t)<2 or np.any((t<1e4)|(t>1e8)) or np.any(np.diff(t)<=0) or np.any(np.diff(np.log(t))<=0):
        raise ValueError('require distinct increasing warm log-temperature nodes')
    b=RobustChiantiCooling(root).prepare_table(WARM_LAYOUT,t,missing='partial',
        exclude_inverted_radiative=True,generalized_metastable=True)
    r=RecombinationThermalLosses(root).evaluate(WARM_LAYOUT,t,missing='partial',total_policy='omit')
    cont=ChiantiContinuumLosses(root)
    table=assemble_modern_cooling_nodes(b,r,cont)
    for name,h in table.source_sha256.items():
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=h:
            raise ValueError(f'atomic data changed during preparation: {name}')
    return table
