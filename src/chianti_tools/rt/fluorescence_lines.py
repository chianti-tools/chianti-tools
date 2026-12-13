"""Intrinsic KM93 fluorescence line rates, with V95 group cross sections.

Kaastra & Mewe (1993), A&AS 97, 443, CDS table3; Verner & Yakovlev
(1995), A&AS 109, 125. No transfer, thermal correction, or cascade sampling.
"""
from __future__ import annotations
from dataclasses import dataclass
from types import MappingProxyType
import numpy as np
from .state import IonLayout, PlasmaState, RadiationField, _integer
from .energy import EnergyGrid
from .sed import EV_ERG
from .spectral import PhotoCrossSections, MAX_ENERGY_EV, _native, _fit, _check, _threads
from .auger import AugerProbabilities
from .fluorescence import FluorescenceYields, FluorescenceRecord

# Exact SI h, c and elementary charge; eV Angstrom.
HC_EV_ANGSTROM = 6.62607015e-34 * 299792458.0 / 1.602176634e-19 * 1e10
_DEFAULT_BYTES = 256 * 1024**2


def _readonly(a):
    a.setflags(write=False)
    return a


def _limit(value):
    value = _integer(value)
    if value <= 0:
        raise ValueError('memory limit must be a positive integer in bytes')
    return value


@dataclass(frozen=True)
class FluorescenceSpectrum:
    """Cell-local bin-integrated photon and energy emissivities, not densities.

    Edges [eV]; lower edges included, final upper edge included. Below/above
    arrays give the corresponding omitted photon and energy emissivities.
    No line profile, instrumental response or renormalization is applied.
    """
    energy_edges_eV: np.ndarray
    photon_emissivity: np.ndarray
    energy_emissivity: np.ndarray
    below_photons: np.ndarray
    above_photons: np.ndarray
    below_energy: np.ndarray
    above_energy: np.ndarray


@dataclass(frozen=True)
class FluorescenceLineRates:
    """Known intrinsic emission per original KM93 row, in cells x lines.

    ``photon_emissivity``: photons cm^-3 s^-1; ``energy_emissivity``:
    erg cm^-3 s^-1, integrated over all directions. Rows retain original
    initial vacancy, delta, line ID, approximate energy and emitting charge.
    A missing vacancy is not a zero-yield line: its absorption-event rate
    is separately reported, and its photon/energy output remains unknown.
    """
    records: tuple[FluorescenceRecord, ...]
    photon_emissivity: np.ndarray
    energy_emissivity: np.ndarray
    absorption_events: np.ndarray
    missing_fluorescence_events: np.ndarray
    missing_shells: tuple
    source_sha256: object

    @property
    def energy_eV(self):
        return _readonly(np.array([r.energy_eV for r in self.records]))

    @property
    def energy_keV(self):
        """Approximate catalogue photon energies [keV]."""
        return _readonly(self.energy_eV / 1000.)

    @property
    def wavelength_angstrom(self):
        return _readonly(HC_EV_ANGSTROM / self.energy_eV)

    @property
    def known_fluorescence_power(self):
        return self.energy_emissivity.sum(axis=1)

    @property
    def known_photon_rate(self):
        return self.photon_emissivity.sum(axis=1)

    @property
    def missing_absorption_fraction(self):
        """Fraction of absorption with missing fluorescence; NaN if no events."""
        return np.divide(self.missing_fluorescence_events,self.absorption_events,
                         out=np.full_like(self.absorption_events,np.nan),where=self.absorption_events>0)

    def bin_spectrum(self, energy_edges_eV, *, max_output_bytes=_DEFAULT_BYTES):
        """Deposit each original line at its catalogue energy; report losses.

        Both moments are summed separately (not energy at the bin center).
        The memory guard covers the two output grids and four loss vectors.
        """
        edges = EnergyGrid(energy_edges_eV).edges_eV
        nc = self.photon_emissivity.shape[0]
        nb = len(edges) - 1
        if 8 * nc * (2 * nb + 4) > _limit(max_output_bytes):
            raise ValueError('fluorescence spectrum exceeds output memory limit')
        e = self.energy_eV
        ix = np.searchsorted(edges, e, side='right') - 1
        ix[e == edges[-1]] = nb - 1
        p, h = np.zeros((nc, nb)), np.zeros((nc, nb))
        # Iterate over records rather than allocating a cells x lines x bins array.
        for j, b in enumerate(ix):
            if 0 <= b < nb:
                p[:, b] += self.photon_emissivity[:, j]
                h[:, b] += self.energy_emissivity[:, j]
        # Accumulate losses without a cells x lines advanced-indexing copy.
        lp, hp, lh, hh = (np.zeros(nc) for _ in range(4))
        for j, b in enumerate(ix):
            if b < 0:
                lp += self.photon_emissivity[:, j]; lh += self.energy_emissivity[:, j]
            elif b >= nb:
                hp += self.photon_emissivity[:, j]; hh += self.energy_emissivity[:, j]
        if not all(np.isfinite(a).all() for a in (p,h,lp,hp,lh,hh)):
            raise ValueError('nonfinite binned fluorescence emissivity')
        return FluorescenceSpectrum(edges, *map(_readonly, (p,h,lp,hp,lh,hh)))


@dataclass(frozen=True)
class FluorescenceLineKernels:
    """Source-independent vacancy cross sections, not one kernel per line.

    ``prepare`` uses the same V95 thresholds, midpoint formula and KM93
    statistical mapping as RelaxationEnergyKernels. No dependence on Auger
    kinetic-energy acceptance: known fluorescence remains known when a
    separate Auger branch/energy is unavailable. ``missing='raise'`` is
    strict; ``partial`` exposes missing absorption events. One-electron
    ions have a physical zero after ionization to the bare nucleus.
    """
    layout: IonLayout
    grid: EnergyGrid
    records: tuple[FluorescenceRecord, ...]
    vacancy_keys: tuple
    missing_shells: tuple
    vacancy_sigma_cm2: np.ndarray
    total_sigma_cm2: np.ndarray
    missing_sigma_cm2: np.ndarray
    vacancy_stages: np.ndarray
    line_vacancy: np.ndarray
    source_sha256: object

    @classmethod
    def prepare(cls, data, fluorescence, layout, grid, *, missing='raise',
                library=None, max_kernel_bytes=_DEFAULT_BYTES):
        """Prepare reusable group cross sections; require threshold-aligned grid.

        The kernel limit covers retained cross-section arrays, not Python
        metadata, the temporary stacking copy, or total process RSS.
        Original KM93 rows are retained once per active mapped vacancy,
        including zero yields, ordered by (Z,q,shell), then catalogue order;
        unmapped and out-of-band vacancies are not emitted.
        """
        if not isinstance(data, PhotoCrossSections) or not isinstance(fluorescence, FluorescenceYields) or not isinstance(layout, IonLayout) or not isinstance(grid, EnergyGrid):
            raise TypeError('invalid fluorescence kernel inputs')
        if missing not in ('raise', 'partial'):
            raise ValueError('invalid fluorescence missing-data policy')
        limit = _limit(max_kernel_bytes)
        edges = grid.edges_eV
        if edges[-1] > MAX_ENERGY_EV or not np.array_equal(edges, grid.with_thresholds(data.thresholds(layout, model='subshell')).edges_eV):
            raise ValueError('require V95 threshold-aligned photon grid within 100 keV')
        ng = len(edges) - 1; ns = layout.nstages
        if 8 * 2 * ns * ng > limit:
            raise ValueError('fluorescence kernels exceed memory limit')
        total = np.zeros((ns, ng)); unknown = np.zeros_like(total)
        known = {}; missing_keys = []
        mid = np.sqrt(edges[:-1]) * np.sqrt(edges[1:]); lib = _native(library)
        for z in layout.atomic_numbers:
            for q in range(z):
                i = layout.stage_index(z, q)
                for n, ell, fit in data._partial[z,q]:
                    sigma = _fit(lib, mid, fit, 95, ell)
                    if not np.any(sigma):
                        continue
                    total[i] += sigma
                    for shell, weight in AugerProbabilities._shells(n, ell):
                        key = (z, q, shell)
                        if key in fluorescence.by_vacancy:
                            if key not in known:
                                if 8 * (2 * ns + len(known) + 1) * ng > limit:
                                    raise ValueError('fluorescence kernels exceed memory limit')
                                known[key] = weight * sigma
                            else:
                                known[key] += weight * sigma
                        elif z-q > 1:
                            fullkey = (z,q,n,ell,shell)
                            if missing == 'raise':
                                raise ValueError(f'missing active fluorescence shell {fullkey}; explicit missing="partial" required')
                            unknown[i] += weight * sigma
                            missing_keys.append(fullkey)
        keys = tuple(sorted(known))
        records = tuple(r for key in keys for r in fluorescence.by_vacancy[key])
        line_vacancy = np.array([j for j,key in enumerate(keys) for _ in fluorescence.by_vacancy[key]], dtype=np.intp)
        vacancy_stages = np.array([layout.stage_index(z,q) for z,q,_ in keys], dtype=np.intp)
        sigma = np.stack(tuple(known[key] for key in keys)) if known else np.empty((0,ng))
        if not all(np.isfinite(a).all() and np.all(a>=0) for a in (total,unknown,sigma)) or np.any(unknown>total*(1+2e-14)):
            raise ValueError('invalid fluorescence cross sections')
        provenance = MappingProxyType({**data.source_sha256, 'table3': fluorescence.sha256, 'missing_fluorescence': missing})
        return cls(layout,grid,records,keys,tuple(missing_keys),*map(_readonly,(sigma,total,unknown,vacancy_stages,line_vacancy)),provenance)

    def check_relaxation(self, relaxation):
        """Verify source, layout, grid, missing coverage and aggregate power kernel.

        Does not need a radiation field. Raises on disagreement with the
        accepted M12.4i.3 relaxation kernel, including data-source mismatch.
        """
        from .relaxation import RelaxationEnergyKernels
        if not isinstance(relaxation, RelaxationEnergyKernels) or relaxation.layout != self.layout or not np.array_equal(relaxation.grid.edges_eV,self.grid.edges_eV):
            raise ValueError('fluorescence/relaxation layout or grid mismatch')
        if any(relaxation.source_sha256.get(k)!=v for k,v in self.source_sha256.items() if k!='missing_fluorescence'):
            raise ValueError('fluorescence/relaxation source mismatch')
        if set(self.missing_shells)!={key for key,v in relaxation.vacancies.items() if v.fluorescence_eV is None}:
            raise ValueError('fluorescence/relaxation missing coverage mismatch')
        means = np.zeros(len(self.vacancy_keys))
        for j,r in zip(self.line_vacancy,self.records):
            means[j] += r.mean_energy_eV
        # Compare stage by stage, not by cancellation across all ions.
        for i in range(self.layout.nstages):
            idx = np.flatnonzero(self.vacancy_stages==i)
            summed = means[idx] @ self.vacancy_sigma_cm2[idx] if len(idx) else np.zeros(self.total_sigma_cm2.shape[1])
            if not np.allclose(summed,relaxation.known_fluorescence_eV_cm2[i],rtol=2e-13,atol=0):
                raise ValueError('fluorescence/relaxation energy kernel mismatch')
        if not np.allclose(self.missing_sigma_cm2,relaxation.missing_fluorescence_sigma_cm2,rtol=2e-13,atol=0) or not np.allclose(self.total_sigma_cm2,relaxation.branches.base.sigma_cm2,rtol=2e-13,atol=0):
            raise ValueError('fluorescence/relaxation absorption kernel mismatch')

    def volume_rates(self, state, field, *, threads=1, library=None,
                     max_output_bytes=_DEFAULT_BYTES):
        """Contract supplied (or solved) populations and group photon intensity.

        Reuse existing OpenMP native group contractions. The memory guard
        covers cell-local numeric work/output arrays conservatively; it is
        not a total RSS bound. For large meshes call on bounded cell batches.
        No electron-density factor or energy-moment factor is needed.
        """
        if not isinstance(state, PlasmaState) or state.layout!=self.layout:
            raise ValueError('plasma layout mismatch')
        if not isinstance(field, RadiationField) or not np.array_equal(field.energy_edges_eV,self.grid.edges_eV):
            raise ValueError('radiation grid mismatch')
        nc = len(state.temperature_K); ns,ng = self.total_sigma_cm2.shape
        nv = len(self.vacancy_keys); nl = len(self.records)
        phi = field.photon_intensity_cm2_s
        if phi.shape!=(nc,ng) or state.fractions.shape!=(nc,ns) or state.hydrogen_density_cm3.shape!=(nc,) or state.abundance_per_H.shape!=(len(self.layout.atomic_numbers),):
            raise ValueError('plasma or radiation dimensions changed')
        if 8*nc*(2*nl+4*nv+2*ns+4)>_limit(max_output_bytes):
            raise ValueError('fluorescence output exceeds memory limit; process bounded cell batches')
        # Recheck native extents, including read-only NumPy metadata.
        if self.vacancy_sigma_cm2.shape!=(nv,ng) or self.missing_sigma_cm2.shape!=(ns,ng) or ns!=self.layout.nstages or ng!=len(self.grid.edges_eV)-1 or self.vacancy_stages.shape!=(nv,) or self.line_vacancy.shape!=(nl,):
            raise ValueError('fluorescence kernel dimensions changed')
        lib = _native(library); t = _threads(threads)
        z = np.asarray(self.layout.atomic_numbers,dtype=np.int32)
        total, missing = np.empty(nc), np.empty(nc)
        # Both kernels are event cross sections; second result is not heat.
        _check(lib.ct_rt_volume_rates(nc,len(z),ns,ng,z,state.abundance_per_H,state.hydrogen_density_cm3,state.fractions,phi,self.total_sigma_cm2,self.missing_sigma_cm2,total,missing,t))
        if nv:
            events = np.empty((nc,nv)); scratch = np.empty_like(events)
            _check(lib.ct_rt_spectral_rates(nc,nv,ng,phi,self.vacancy_sigma_cm2,self.vacancy_sigma_cm2,events,scratch,t))
            del scratch
            abundance = np.repeat(state.abundance_per_H,np.diff(self.layout.offsets))
            density = (state.hydrogen_density_cm3[:,None]*state.fractions)*abundance
            events *= density[:,self.vacancy_stages]
            photons = events[:,self.line_vacancy]
            photons *= np.array([r.photon_yield for r in self.records])
        else:
            photons = np.zeros((nc,0))
        energy = photons * (np.array([r.energy_eV for r in self.records])*EV_ERG)
        with np.errstate(over="ignore", invalid="ignore"):
            finite_totals = np.isfinite(photons.sum(axis=1)).all() and np.isfinite(energy.sum(axis=1)).all()
        if not finite_totals or not all(np.isfinite(a).all() and np.all(a>=0) for a in (photons,energy,total,missing)) or np.any(missing>total*(1+2e-13)):
            raise ValueError('invalid fluorescence emissivity or absorption coverage')
        return FluorescenceLineRates(self.records,*map(_readonly,(photons,energy,total,missing)),self.missing_shells,self.source_sha256)
