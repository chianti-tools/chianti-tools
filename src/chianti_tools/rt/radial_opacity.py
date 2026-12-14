"""M12.6c: local ionic bound-free opacity for prescribed spherical plasma.

Uses the accepted Verner atomic data and spectral midpoint kernels. No new
atomic fits, equilibrium calculation, species absorption partition or heat
deposition. The abundance vector is common to the supplied PlasmaState;
ionic fractions and hydrogen nuclei density are cell-local.
"""
from dataclasses import dataclass, field
from pathlib import Path
import operator
import numpy as np
from .energy import EnergyGrid, GroupedSED
from .state import IonLayout, PlasmaState
from .spectral import PhotoCrossSections, SpectralKernels
from .radial_transport import SphericalShellGrid, RadialPhotonResult, transport_photons

# Exact accepted files retained in the v0.6.5 private science freeze.
_ACCEPTED_VERNER = (
    ("verner95", "fd0a315f100a78f8edb6b3fb12c0022246309cbc834394cbd0e8e5305d00b393"),
    ("verner96", "a53e73b0af4cc6b801aef67b84bd964e3ed8c9c4992f214e4a69dc7e4443f389"),
)


@dataclass(frozen=True)
class IonicRadialResult:
    """Total opacity (shell, group), group edges, provenance and photon ledger."""
    opacity_cm1: np.ndarray
    energy_edges_eV: np.ndarray
    model: str
    source_sha256: tuple
    photons: RadialPhotonResult


@dataclass(frozen=True, init=False)
class PreparedIonicOpacity:
    """Reusable threshold-aligned midpoint table for a fixed packed ion layout.

    Only the accepted Verner file identities are supported. The constructor
    rejects missing/modified atomic inputs, even if an ion has zero population.
    Use align_thresholds=True to insert thresholds explicitly BEFORE binning
    a source spectrum on the returned grid. Default requires exact alignment.
    The existing native spectral ABI is required to prepare the table; its
    existing native contraction or a NumPy contraction can then be selected.
    """
    _kernels: SpectralKernels = field(repr=False)
    _library: str | None = field(repr=False)

    def __init__(self, atomic_root, layout, grid, *, model="hybrid",
                 align_thresholds=False, library=None):
        if not isinstance(layout, IonLayout) or not isinstance(grid, EnergyGrid):
            raise TypeError("expected IonLayout and EnergyGrid")
        if not isinstance(align_thresholds, bool):
            raise ValueError("align_thresholds must be boolean")
        data = PhotoCrossSections(atomic_root)
        if tuple(sorted(data.source_sha256.items())) != _ACCEPTED_VERNER:
            raise ValueError("unqualified Verner atomic identity: missing or modified data")
        # Detach geometry from caller-owned group array metadata.
        grid = EnergyGrid(grid.edges_eV)
        if align_thresholds:
            grid = grid.with_thresholds(data.thresholds(layout, model=model))
        lib = str(Path(library).resolve()) if library is not None else None
        kernels = data.kernels(layout, grid, model=model, library=lib)
        object.__setattr__(self, "_kernels", kernels)
        object.__setattr__(self, "_library", lib)

    @property
    def layout(self):
        return self._kernels.layout

    @property
    def grid(self):
        """Independent grid copy for binning a source, no implicit rebinning."""
        return EnergyGrid(self._kernels.grid.edges_eV)

    @property
    def model(self):
        return self._kernels.model

    @property
    def source_sha256(self):
        return self._kernels.source_sha256

    @property
    def sigma_cm2(self):
        out = self._kernels.sigma_cm2.copy()
        out.setflags(write=False)
        return out

    def opacity(self, state, *, backend="native", threads=1):
        """Total bound-free coefficient cm^-1, shell-major, read-only.

        No (cell,ion,group) tensor. Native backend uses the accepted
        ct_rt_opacity ABI. NumPy backend uses packed density contraction;
        its external BLAS thread pool is not controlled here.
        """
        if not isinstance(state, PlasmaState) or state.layout != self.layout:
            raise ValueError("plasma layout mismatch")
        if isinstance(threads, (bool, np.bool_)):
            raise ValueError("threads must be an integer in 1..1024")
        try:
            threads = operator.index(threads)
        except TypeError as exc:
            raise ValueError("threads must be an integer in 1..1024") from exc
        if not 1 <= threads <= 1024:
            raise ValueError("threads must be an integer in 1..1024")
        # Revalidate supplied values and shape, snapshot small/packed state
        # arrays. A caller might have mutated NumPy metadata after creation.
        s = PlasmaState(state.layout, state.temperature_K, state.hydrogen_density_cm3,
                        state.abundance_per_H, state.fractions, state.temperature_origin)
        if backend == "native":
            out = self._kernels.opacity(s, threads=threads, library=self._library)
        elif backend == "numpy":
            if threads != 1:
                raise ValueError("NumPy backend does not accept native thread controls")
            a = np.repeat(s.abundance_per_H, np.diff(s.layout.offsets))
            with np.errstate(over="ignore", under="ignore", invalid="ignore"):
                n = (s.hydrogen_density_cm3[:, None] * s.fractions) * a
                out = n @ self._kernels.sigma_cm2
            if not np.isfinite(n).all():
                raise ValueError("nonrepresentable packed ionic density")
        else:
            raise ValueError("backend must be native or numpy")
        if not np.isfinite(out).all() or np.any(out < 0):
            raise ValueError("nonrepresentable local ionic opacity")
        out.setflags(write=False)
        return out

    def transport(self, shells, state, source, *, backend="native", threads=1):
        """March a pre-binned source through local ionic opacity.

        Require exactly matching energy edges; equal group counts alone are
        insufficient. Only photon numbers are transported at this milestone,
        not the source energy moment, photoionization rates or heat.
        """
        if not isinstance(shells, SphericalShellGrid):
            raise TypeError("expected SphericalShellGrid")
        if not isinstance(state, PlasmaState) or state.layout != self.layout:
            raise ValueError("plasma layout mismatch")
        if state.temperature_K.shape != (shells.nshells,):
            raise ValueError("plasma cell count must equal radial shell count")
        if not isinstance(source, GroupedSED):
            raise TypeError("expected GroupedSED on prepared energy grid")
        edges = self.grid.edges_eV
        if not np.array_equal(source.grid.edges_eV, edges):
            raise ValueError("source energy grid mismatch; bin source on prepared grid")
        # Reconstruct validation of energy and photon vectors; energy moment
        # is not used by the transport API.
        source = GroupedSED(EnergyGrid(source.grid.edges_eV),
                            source.luminosity_erg_s, source.photon_rate_s)
        op = self.opacity(state, backend=backend, threads=threads)
        photons = transport_photons(shells, op, source.photon_rate_s)
        return IonicRadialResult(op, edges, self.model, self.source_sha256, photons)
