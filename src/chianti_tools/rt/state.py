"""M12.1 radiation and plasma state conventions (no equilibrium or RT solve)."""
from __future__ import annotations
from dataclasses import dataclass
import operator
import numpy as np


def _integer(value):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError("boolean is not an atomic number or index")
    try:
        return operator.index(value)
    except TypeError as exc:
        raise ValueError("expected an integer") from exc


def charge_from_bound_electrons(Z: int, N: int) -> int:
    """Convert legacy bound-electron count N to ionic charge q=Z-N."""
    Z, N = _integer(Z), _integer(N)
    if not 1 <= Z <= 118 or not 0 <= N <= Z:
        raise ValueError("require 1 <= Z <= 118 and 0 <= N <= Z")
    return Z-N


def bound_electrons_from_charge(Z: int, q: int) -> int:
    """Convert ionic charge to legacy bound-electron count."""
    return charge_from_bound_electrons(Z, q)


@dataclass(frozen=True)
class IonLayout:
    """Packed complete charge chains, sorted nuclear charges, H first.

    Each element occupies Z+1 consecutive stages q=0,...,Z. A layout
    represents supplied species only; omitted elements are not inferred.
    """
    atomic_numbers: tuple[int, ...]

    def __post_init__(self):
        z = tuple(_integer(v) for v in self.atomic_numbers)
        if not z or z[0] != 1 or any(not 1 <= v <= 118 for v in z) or any(a >= b for a,b in zip(z,z[1:])):
            raise ValueError("atomic numbers must be strictly increasing, H first, within 1..118")
        object.__setattr__(self, "atomic_numbers", z)

    @property
    def offsets(self) -> tuple[int, ...]:
        """Element slice starts plus final sentinel (number of stages)."""
        out = [0]
        for z in self.atomic_numbers:
            out.append(out[-1]+z+1)
        return tuple(out)

    @property
    def nstages(self) -> int:
        return self.offsets[-1]

    def stage_index(self, Z: int, q: int) -> int:
        """Return packed index for a supplied element and ionic charge."""
        Z, q = _integer(Z), _integer(q)
        charge_from_bound_electrons(Z,q)
        return self.offsets[self.atomic_numbers.index(Z)]+q


def _array(value, ndim, name):
    # Own the small/chunk-local buffer; never mutate caller arrays.
    a = np.array(value, dtype=np.float64, order="C", copy=True)
    if a.ndim != ndim or not a.size or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be nonempty, finite and {ndim}-dimensional")
    a.setflags(write=False)
    return a


@dataclass(frozen=True)
class PlasmaState:
    """Chunk-local supplied plasma state in CGS (not solved by M12.1).

    Fractions are packed in ascending charge order per element and cell.
    nH is hydrogen nuclei density, not total particle or electron density.
    Composition is a number abundance per H nucleus (H=1). Temperature is
    supplied, either original hydro temperature or an external model value.
    No unsupported or unknown state is replaced by a physical zero.
    """
    layout: IonLayout
    temperature_K: np.ndarray
    hydrogen_density_cm3: np.ndarray
    abundance_per_H: np.ndarray
    fractions: np.ndarray
    temperature_origin: str = "hydro"

    def __post_init__(self):
        if not isinstance(self.layout, IonLayout):
            raise TypeError("layout must be IonLayout")
        if self.temperature_origin not in ("hydro", "external"):
            raise ValueError("temperature_origin must be hydro or external; no thermal solver yet")
        T = _array(self.temperature_K,1,"temperature_K")
        nH = _array(self.hydrogen_density_cm3,1,"hydrogen_density_cm3")
        a = _array(self.abundance_per_H,1,"abundance_per_H")
        f = _array(self.fractions,2,"fractions")
        if T.shape != nH.shape or f.shape != (T.size,self.layout.nstages) or a.shape != (len(self.layout.atomic_numbers),):
            raise ValueError("plasma dimensions do not match layout or cell count")
        if np.any(T<=0) or np.any(nH<0) or np.any(a<0) or a[0]!=1 or np.any(f<0) or np.any(f>1):
            raise ValueError("invalid plasma values; require T>0, nonnegative densities/abundances and 0<=f<=1, H=1")
        off = self.layout.offsets
        for i in range(len(off)-1):
            if np.any(np.abs(f[:,off[i]:off[i+1]].sum(axis=1)-1)>1e-10):
                raise ValueError("fractions must sum to one per element, without renormalization")
        for key, val in [("temperature_K",T),("hydrogen_density_cm3",nH),("abundance_per_H",a),("fractions",f)]:
            object.__setattr__(self,key,val)


@dataclass(frozen=True)
class RadiationField:
    """Local photon intensity integrated over solid angle and energy groups.

    Edges in eV, values in photons cm^-2 s^-1 per group, cell-major shape
    (ncell,ngroup). This is integral 4*pi*J_E/E_photon dE (E_photon in erg),
    NOT net vector flux, spectral density, source luminosity or optical depth.
    For a single radial beam the scalar equals its photon number flux.
    Optional energy intensity is integral 4*pi*J_E dE, erg cm^-2 s^-1
    per group, using the same angular convention. This enables first-moment
    primary excess-energy evaluation without assuming a source-specific shape.
    Does not imply a particular SED, angular distribution or RT algorithm.
    """
    energy_edges_eV: np.ndarray
    photon_intensity_cm2_s: np.ndarray
    energy_intensity_erg_cm2_s: np.ndarray | None = None

    def __post_init__(self):
        edges = _array(self.energy_edges_eV,1,"energy_edges_eV")
        photons = _array(self.photon_intensity_cm2_s,2,"photon_intensity_cm2_s")
        if edges.size<2 or edges[0]<=0 or np.any(np.diff(edges)<=0):
            raise ValueError("energy edges must be positive and strictly increasing")
        if photons.shape[1]!=edges.size-1 or np.any(photons<0):
            raise ValueError("photon intensity must be nonnegative and match energy groups")
        object.__setattr__(self,"energy_edges_eV",edges)
        object.__setattr__(self,"photon_intensity_cm2_s",photons)
        if self.energy_intensity_erg_cm2_s is not None:
            energy=_array(self.energy_intensity_erg_cm2_s,2,"energy_intensity_erg_cm2_s")
            if energy.shape!=photons.shape or np.any(energy<0) or np.any((energy==0)!=(photons==0)):
                raise ValueError("energy moment must be nonnegative and match photon groups")
            from .sed import EV_ERG
            mean=np.divide(energy,photons,out=np.zeros_like(energy),where=photons>0)/EV_ERG
            if np.any(~np.isfinite(mean)) or np.any((photons>0)&((mean<edges[:-1]*(1-1e-10))|(mean>edges[1:]*(1+1e-10)))):
                raise ValueError("group mean outside energy bounds")
            object.__setattr__(self,"energy_intensity_erg_cm2_s",energy)
