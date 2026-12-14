"""M12.6d: direct primary photoabsorption and shell-average per-ion rates.

Prescribed state, accepted midpoint cross sections and outward photon march.
No secondary/Auger branching, heating, ion evolution or energy deposition.
"""
from dataclasses import dataclass
import operator
import numpy as np
from .state import IonLayout, PlasmaState
from .radial_transport import SphericalShellGrid
from .radial_opacity import PreparedIonicOpacity, IonicRadialResult
from .energy import GroupedSED

_CLOSURE = 1e-12


@dataclass(frozen=True)
class PrimaryPhotoionizationResult:
    """Shell-major packed-ion arrays; one direct primary event per photon.

    Absorption is photons/s summed over groups; volumetric is cm^-3 s^-1;
    gamma is s^-1 per target ion, defined even for an absent target species.
    Optional group absorption has shape (shell, packed ion, group).
    Closure residuals are dimensionless (per-shell and global relative to incident group luminosity).
    """
    layout: IonLayout
    radial: IonicRadialResult
    ionic_density_cm3: np.ndarray
    absorbed_photon_rate_s: np.ndarray
    primary_rate_cm3_s: np.ndarray
    gamma_s: np.ndarray
    mean_photon_flux_cm2_s: np.ndarray
    shell_group_relative_closure: np.ndarray
    global_group_relative_closure: np.ndarray
    group_absorbed_photon_rate_s: np.ndarray | None
    partition_scratch_shape: tuple


def evaluate_primary_photoionization(prepared, shells, state, source, *,
                                     backend="native", threads=1,
                                     retain_group_absorption=False,
                                     max_group_bytes=64*1024**2):
    """Partition accepted shell absorption by species opacity.

    The default is bounded by one ion-by-group workspace, in addition to
    shell-by-group and shell-by-ion outputs. Optional full group-resolved
    absorption has an explicit byte cap, checked before allocation.
    Gamma uses the volume-averaged radial photon flux, including the
    transparent-limit value, never division by the target ion density.
    """
    if not isinstance(prepared, PreparedIonicOpacity):
        raise TypeError("expected PreparedIonicOpacity")
    if not isinstance(shells, SphericalShellGrid):
        raise TypeError("expected SphericalShellGrid")
    if not isinstance(state, PlasmaState) or state.layout != prepared.layout:
        raise ValueError("plasma layout mismatch")
    if not isinstance(source, GroupedSED):
        raise TypeError("expected GroupedSED")
    if not isinstance(retain_group_absorption, bool):
        raise ValueError("retain_group_absorption must be boolean")
    if isinstance(max_group_bytes, (bool, np.bool_)):
        raise ValueError("max_group_bytes must be a nonnegative integer")
    try:
        cap = operator.index(max_group_bytes)
    except TypeError as exc:
        raise ValueError("max_group_bytes must be a nonnegative integer") from exc
    if cap < 0:
        raise ValueError("max_group_bytes must be a nonnegative integer")
    # Snapshot/validate caller-supplied state and spherical geometry.
    s = PlasmaState(state.layout, state.temperature_K, state.hydrogen_density_cm3,
                    state.abundance_per_H, state.fractions, state.temperature_origin)
    grid = SphericalShellGrid(shells.faces_cm)
    ns, ni = grid.nshells, s.layout.nstages
    ng = prepared.grid.edges_eV.size - 1
    if ns != s.temperature_K.size:
        raise ValueError("plasma cell count must equal radial shell count")
    if retain_group_absorption and ns*ni*ng*8 > cap:
        raise ValueError("group absorption exceeds max_group_bytes")
    radial = prepared.transport(grid, s, source, backend=backend, threads=threads)
    photons = radial.photons
    sigma = prepared.sigma_cm2
    a = np.repeat(s.abundance_per_H, np.diff(s.layout.offsets))
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        density = (s.hydrogen_density_cm3[:, None]*s.fractions)*a
        if not np.isfinite(density).all():
            raise ValueError("nonrepresentable ionic density")
        absorbed = np.empty((ns, ni))
        gamma = np.empty_like(absorbed)
        flux = np.empty((ns, ng))
        residual = np.empty_like(flux)
        global_abs = np.zeros(ng)
        inc = photons.face_photon_rate_s[0]
        full = np.empty((ns, ni, ng)) if retain_group_absorption else None
        for i in range(ns):
            k = radial.opacity_cm1[i]
            qabs = photons.absorbed_photon_rate_s[i]
            tau = photons.optical_depth[i]
            phi = np.divide(-np.expm1(-tau), tau, out=np.ones_like(tau), where=tau>0)
            # Integral over volume: int(Q(r) dr)/V, finite even at r=0.
            flux[i] = (photons.face_photon_rate_s[i]*phi)*(grid.widths_cm[i]/grid.volumes_cm3[i])
            gamma[i] = np.sum(sigma*flux[i], axis=1)
            ks = density[i,:,None]*sigma
            weights = np.divide(ks, k, out=np.zeros_like(ks), where=k>0)
            part = weights*qabs
            if not np.isfinite(part).all() or np.any((k==0)&(qabs!=0)):
                raise ValueError("nonrepresentable species partition")
            total = part.sum(axis=0)
            delta = total-qabs
            residual[i] = np.divide(delta, inc, out=np.zeros_like(qabs), where=inc>0)
            # Allow only the unavoidable per-species subnormal rounding
            # quantum in the stricter local absorbed-photon budget.
            rounding = ni*np.nextafter(0.,1.)
            if (np.any((qabs==0)&(total!=0)) or
                np.any(np.abs(delta)>_CLOSURE*qabs+rounding) or
                np.max(np.abs(residual[i]))>_CLOSURE):
                raise ValueError("species photon partition fails closure")
            global_abs += np.divide(total, inc, out=np.zeros_like(total), where=inc>0)
            absorbed[i] = part.sum(axis=1)
            if full is not None:
                full[i] = part
        volumetric = absorbed/grid.volumes_cm3[:,None]
        global_closure = global_abs + np.divide(photons.escaped_photon_rate_s,inc,
                out=np.zeros_like(inc),where=inc>0) - (inc>0)
    if np.max(np.abs(global_closure))>_CLOSURE:
        raise ValueError("global species photon closure failure")
    for arr in (density, absorbed, volumetric, gamma, flux, residual, global_closure, full):
        if arr is not None:
            if not np.isfinite(arr).all():
                raise ValueError("nonrepresentable primary photoionization output")
            arr.setflags(write=False)
    return PrimaryPhotoionizationResult(s.layout, radial, density, absorbed,
            volumetric, gamma, flux, residual, global_closure, full, (ni,ng))
