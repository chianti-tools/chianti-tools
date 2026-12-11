"""GF2012 optically thin, low-density electron cooling (erg cm^3 s^-1).

Gnat & Ferland 2012, ApJS 199, 20. Use ionic populations, not CIE
weights, for arbitrary supplied states. The tabulated aggregate includes
multiple thermal loss processes; do not add overlapping line/continuum
cooling. No thermal root, Compton term or transport is calculated here.
"""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType
import hashlib
import numpy as np
from .state import IonLayout, PlasmaState, _integer

__all__ = ['GnatFerlandCooling', 'IonCoolingTable', 'IonCoolingRates', 'inventory_thermal_data']


def _readonly(x):
    a = np.array(x, dtype=np.float64, order='C', copy=True)
    a.setflags(write=False)
    return a


def _filename(z):
    return 'datafile1' + (chr(64+z) if z <= 26 else 'A'+chr(64+z-26)) + '.txt'


def _load_element(path, z):
    raw = path.read_bytes()
    lines = raw.decode('ascii').splitlines()
    # The distributed CDS-style files end their header with a dashed rule.
    rules = [i for i, s in enumerate(lines) if s.strip() and set(s.strip()) == {'-'}]
    start = rules[-1]+1 if rules else 0
    try:
        a = np.array([list(map(float, s.split())) for s in lines[start:] if s.strip()])
    except ValueError as exc:
        raise ValueError(f'{path}: malformed numerical cooling row') from exc
    if (a.ndim != 2 or a.shape[1] != z+3 or len(a) < 2 or not np.isfinite(a).all()
            or np.any(a <= 0) or np.any(np.diff(a[:,0]) <= 0)):
        raise ValueError(f'{path}: expected increasing positive T and {z+2} positive cooling columns')
    return _readonly(a), hashlib.sha256(raw).hexdigest()


def _temperatures(value):
    t = np.asarray(value, dtype=float)
    if t.ndim > 1 or not t.size or not np.isfinite(t).all() or np.any(t <= 0):
        raise ValueError('temperature must be finite positive scalar or 1D array')
    return t


def _interp(grid, values, temperature, outside):
    t = _temperatures(temperature)
    if outside not in ('raise', 'superwind'):
        raise ValueError('outside must be raise or superwind')
    flat = t.reshape(-1)
    low = flat < grid[0]; high = flat > grid[-1]
    if outside == 'raise' and np.any(low | high):
        raise ValueError(f'cooling temperature outside [{grid[0]:g}, {grid[-1]:g}] K')
    x = np.clip(flat, grid[0], grid[-1])
    hi = np.clip(np.searchsorted(grid, x, side='right'), 1, len(grid)-1)
    lo = hi-1
    w = (np.log(x)-np.log(grid[lo]))/(np.log(grid[hi])-np.log(grid[lo]))
    a, b = values[lo], values[hi]
    y = np.exp(np.log(a)+w[:,None]*(np.log(b)-np.log(a)))
    # Recover original decimal table values exactly at knots.
    y[x == grid[lo]] = a[x == grid[lo]]
    y[x == grid[hi]] = b[x == grid[hi]]
    if outside == 'superwind':
        y[high] *= np.sqrt(flat[high]/grid[-1])[:,None]
    if not np.isfinite(y).all() or np.any(y <= 0):
        raise ValueError('nonrepresentable cooling coefficients')
    return y.reshape(t.shape+(values.shape[1],))


@dataclass(frozen=True)
class IonCoolingRates:
    """Cell-major cooling ledger; power in erg cm^-3 s^-1, ne in cm^-3.

    outside_temperature marks explicit unqualified historical continuations.
    The published CIE column is not included in any of these powers.
    """
    electron_density_cm3: np.ndarray
    ion_power: np.ndarray
    element_power: np.ndarray
    total_power: np.ndarray
    outside_temperature: np.ndarray


class IonCoolingTable:
    """Prepared packed cooling table; one column per charge, including bare ions.

    Interpolation is log-log on printed nodes. Custom grids retain all original
    knots inside the selected interval, so preparing a table does not smooth
    over original breaks. No extrapolation by default.
    """
    def __init__(self, layout, temperature_K, coefficients, *, outside='raise', source_sha256=None):
        if not isinstance(layout, IonLayout):
            raise TypeError('layout must be IonLayout')
        t = _temperatures(temperature_K); a = np.asarray(coefficients, dtype=float)
        if t.ndim != 1 or t.size < 2 or np.any(np.diff(t)<=0) or a.shape != (t.size, layout.nstages) or not np.isfinite(a).all() or np.any(a<=0):
            raise ValueError('invalid positive cooling table dimensions or nodes')
        if outside not in ('raise','superwind'):
            raise ValueError('outside must be raise or superwind')
        self.layout = layout
        self.temperature_K = _readonly(t)
        self.coefficients = _readonly(a)
        self.outside = outside
        self.source_sha256 = MappingProxyType(dict(source_sha256 or {}))

    def evaluate(self, temperature_K):
        """Return packed cooling coefficients in erg cm^3 s^-1."""
        return _interp(self.temperature_K, self.coefficients, temperature_K, self.outside)

    def volume_rates(self, state: PlasmaState):
        """Contract a supplied state, recomputing ne from its ionic charges.

        Pure NumPy, no native library or ionization-equilibrium solve required.
        Call on bounded cell batches for large snapshots.
        """
        if not isinstance(state, PlasmaState) or state.layout != self.layout:
            raise ValueError('plasma state must match cooling layout')
        f = state.fractions; nh = state.hydrogen_density_cm3
        a = np.repeat(state.abundance_per_H, np.diff(self.layout.offsets))
        q = np.concatenate([np.arange(z+1) for z in self.layout.atomic_numbers])
        coeff = self.evaluate(state.temperature_K)
        with np.errstate(over='ignore', invalid='ignore'):
            ne = nh*np.sum(f*a*q, axis=1)
            ion = (ne*nh)[:,None]*f*a*coeff
            element = np.add.reduceat(ion, self.layout.offsets[:-1], axis=1)
            total = element.sum(axis=1)
        if not all(np.isfinite(x).all() for x in (ne,ion,element,total)):
            raise ValueError('nonrepresentable volumetric cooling power')
        outside = (state.temperature_K < self.temperature_K[0]) | (state.temperature_K > self.temperature_K[-1])
        outside.setflags(write=False)
        return IonCoolingRates(*map(_readonly,(ne,ion,element,total)),outside)


class GnatFerlandCooling:
    """Read original GF2012 elemental files (H through Zn).

    The final column is the published elemental CIE coefficient, preserved
    separately. No solar abundance weighting is included in the ion columns.
    Missing requested files raise, rather than implying zero cooling.
    """
    def __init__(self, root='atomic/cooling'):
        self.root = Path(root)
        self._tables = {}
        self._hashes = {}

    def _get(self, Z):
        z = _integer(Z)
        if not 1 <= z <= 30:
            raise ValueError('GF2012 covers Z=1..30')
        if z not in self._tables:
            name = _filename(z)
            self._tables[z], self._hashes[name] = _load_element(self.root/name,z)
        return self._tables[z]

    @property
    def source_sha256(self):
        """SHA-256 of elemental files actually consumed."""
        return MappingProxyType(dict(self._hashes))

    def element_table(self, Z):
        """Return (T, ion coefficients, published CIE coefficient), read-only."""
        a = self._get(Z)
        return a[:,0], a[:,1:-1], a[:,-1]

    def cie_coefficient(self, Z, temperature_K, *, outside='raise'):
        """Published elemental CIE diagnostic, not a PIE cooling kernel."""
        a = self._get(Z)
        return _interp(a[:,0],a[:,-1:],temperature_K,outside)[...,0]

    def prepare_table(self, layout, temperature_grid=None, *, outside='raise'):
        """Prepare exact original-knot interpolation for a packed IonLayout.

        Optional grid must be in the common source interval; original knots
        are inserted. Historical continuation is allowed only for the full
        common interval, not an arbitrary truncated prepared grid.
        """
        if not isinstance(layout,IonLayout):
            raise TypeError('layout must be IonLayout')
        arrays = [self._get(z) for z in layout.atomic_numbers]
        lower = max(a[0,0] for a in arrays); upper = min(a[-1,0] for a in arrays)
        if temperature_grid is None:
            t = np.array([lower,upper])
        else:
            t = _temperatures(temperature_grid)
            if t.ndim != 1 or len(t)<2 or np.any(np.diff(t)<=0) or t[0]<lower or t[-1]>upper:
                raise ValueError('prepared grid must increase inside common source range')
        if outside=='superwind' and (t[0]!=lower or t[-1]!=upper or any(a[0,0]!=lower or a[-1,0]!=upper for a in arrays)):
            raise ValueError('historical continuation requires full common source range')
        knots = np.unique(np.concatenate([t]+[a[(a[:,0]>=t[0])&(a[:,0]<=t[-1]),0] for a in arrays]))
        coeff = np.concatenate([_interp(a[:,0],a[:,1:-1],knots,'raise') for a in arrays],axis=1)
        return IonCoolingTable(layout,knots,coeff,outside=outside,source_sha256={_filename(z):self._hashes[_filename(z)] for z in layout.atomic_numbers})


def inventory_thermal_data(atomic_root='atomic'):
    """Audit all original GF2012 tables and preserved XSTAR coheat grid.

    Only validates the Compton table structure, not its physical kernel.
    """
    root=Path(atomic_root); gf=GnatFerlandCooling(root/'cooling'); elements=[]
    for z in range(1,31):
        t,c,cie=gf.element_table(z)
        elements.append(dict(Z=z,file=_filename(z),nodes=len(t),ions=c.shape[1],min_K=float(t[0]),max_K=float(t[-1]),minimum=float(c.min()),maximum=float(c.max())))
    readme=(root/'cooling/ReadMe').read_bytes(); raw=(root/'compton/coheat.dat').read_bytes()
    a=np.array([list(map(float,line.split())) for line in raw.decode('ascii').splitlines() if line.strip()])
    if a.shape!=(10201,6) or not np.isfinite(a).all():
        raise ValueError('expected 10201 finite six-column XSTAR records')
    b=a.reshape(101,101,6); theta=b[:,0,2]; eps=b[0,:,4]
    if (not np.array_equal(b[:,:,0],np.broadcast_to(np.arange(1,102)[:,None],(101,101))) or
        not np.array_equal(b[:,:,1],np.broadcast_to(np.arange(1,102)[None,:],(101,101))) or
        not np.all(b[:,:,2]==theta[:,None]) or not np.all(b[:,:,4]==eps[None,:]) or
        np.any(theta<=0) or np.any(eps<=0) or np.any(np.diff(theta)<=0) or np.any(np.diff(eps)<=0) or
        not np.allclose(b[:,:,2]*b[:,:,3],1,rtol=2e-3,atol=0)):
        raise ValueError('invalid XSTAR indexed dimensionless grid')
    hashes={'cooling/'+k:v for k,v in gf.source_sha256.items()}
    hashes['cooling/ReadMe']=hashlib.sha256(readme).hexdigest(); hashes['compton/coheat.dat']=hashlib.sha256(raw).hexdigest()
    return dict(elements=elements,ionic_functions=sum(e['ions'] for e in elements),rows=sum(e['nodes'] for e in elements),
                compton=dict(rows=len(a),theta_nodes=len(theta),epsilon_nodes=len(eps),theta_range=theta[[0,-1]].tolist(),epsilon_range=eps[[0,-1]].tolist(),signed_kernel_range=[float(a[:,5].min()),float(a[:,5].max())]),source_sha256=hashes)
