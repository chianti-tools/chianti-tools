"""M12.6b: photon-conserving direct outward spherical transport.

Prescribed piecewise-constant absorption coefficient per shell/group (cm^-1).
Transport photon luminosities (photons/s), not flux. No emission, scattering,
ionization update, energy deposition, or intra-group opacity evolution.
"""
from dataclasses import dataclass, field
import numpy as np


def _finite_array(value, ndim, name):
    # Independent contiguous float64 copy: caller cannot mutate solver inputs.
    x = np.array(value, dtype=np.float64, order="C", copy=True)
    if x.ndim != ndim or not x.size or not np.isfinite(x).all():
        raise ValueError(f"{name} must be a nonempty finite {ndim}-D array")
    x.setflags(write=False)
    return x


@dataclass(frozen=True)
class SphericalShellGrid:
    """Exact radial faces in cm; a face at r=0 is allowed (not a flux point)."""
    faces_cm: np.ndarray
    widths_cm: np.ndarray = field(init=False, repr=False)
    volumes_cm3: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        r = _finite_array(self.faces_cm, 1, "radial faces")
        if r.size < 2 or r[0] < 0 or np.any(r[1:] <= r[:-1]):
            raise ValueError("radial faces must be nonnegative and strictly increasing")
        dr = np.diff(r)
        lo, hi = r[:-1], r[1:]
        # Factored difference of cubes avoids cancellation in thin shells.
        # Scale by hi, rather than computing r^3 or r^2 before multiplying dr.
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            ratio = lo / hi
            v = ((dr * hi) * hi) * ((4*np.pi/3) * (1 + ratio + ratio*ratio))
        if not np.isfinite(v).all() or np.any(v <= 0):
            raise ValueError("shell volumes must be positive and representable in float64")
        for name, value in (("faces_cm", r), ("widths_cm", dr), ("volumes_cm3", v)):
            value.setflags(write=False)
            object.__setattr__(self, name, value)

    @property
    def nshells(self):
        return self.widths_cm.size


@dataclass(frozen=True)
class RadialPhotonResult:
    """Face arrays (nshell+1, ngroup), shell arrays (nshell, ngroup)."""
    grid: SphericalShellGrid
    face_photon_rate_s: np.ndarray
    absorbed_photon_rate_s: np.ndarray
    optical_depth: np.ndarray

    @property
    def escaped_photon_rate_s(self):
        return self.face_photon_rate_s[-1]

    @property
    def group_relative_closure(self):
        """Signed (escape + total absorbed - incident)/incident, zero for empty groups.

        Sum after normalization to avoid overflowing intermediate luminosity;
        zero groups have exact zero luminosities for solver-created results.
        """
        q = self.face_photon_rate_s[0]
        a = np.divide(self.absorbed_photon_rate_s, q, out=np.zeros_like(self.absorbed_photon_rate_s), where=q>0)
        e = np.divide(self.escaped_photon_rate_s, q, out=np.zeros_like(q), where=q>0)
        return e + np.sum(a, axis=0) - (q>0)

    @property
    def absorbed_photon_rate_cm3_s(self):
        """Shell-volume average; reject nonrepresentable output."""
        with np.errstate(over="ignore", under="ignore"):
            v = self.absorbed_photon_rate_s / self.grid.volumes_cm3[:, None]
        if not np.isfinite(v).all() or np.any((self.absorbed_photon_rate_s>0)&(v==0)):
            raise ValueError("nonrepresentable volumetric absorption")
        return v

    def face_photon_flux_cm2_s(self):
        """Direct radial flux, only if every face radius is strictly positive."""
        r = self.grid.faces_cm
        if r[0] <= 0:
            raise ValueError("radial flux at origin is undefined")
        # Dividing in stages avoids overflow in area at large r.
        with np.errstate(over="ignore", under="ignore"):
            f = ((self.face_photon_rate_s / r[:, None]) / r[:, None]) / (4*np.pi)
        if not np.isfinite(f).all() or np.any((self.face_photon_rate_s>0)&(f==0)):
            raise ValueError("nonrepresentable face flux")
        return f


def transport_photons(grid, opacity_cm1, incident_photon_rate_s):
    """Causal radial sweep of supplied group opacities; no arbitrary tau cap.

    Absorption uses -expm1(-tau) for thin shells, transmission exp(-tau).
    Physical underflow of transmitted luminosity is permitted. All supplied
    optical depths must be finite/representable; invalid inputs fail closed.
    """
    if not isinstance(grid, SphericalShellGrid):
        raise TypeError("grid must be SphericalShellGrid")
    k = _finite_array(opacity_cm1, 2, "opacity")
    q = _finite_array(incident_photon_rate_s, 1, "incident photon luminosity")
    if k.shape != (grid.nshells, q.size) or np.any(k < 0) or np.any(q < 0):
        raise ValueError("nonnegative opacity and photon luminosity with matching dimensions required")
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        tau = k * grid.widths_cm[:, None]
    if not np.isfinite(tau).all() or np.any((k>0)&(tau==0)):
        raise ValueError("optical depth is not representable")
    faces = np.empty((grid.nshells+1, q.size))
    absq = np.empty_like(k)
    faces[0] = q
    with np.errstate(under="ignore"):
        for i in range(grid.nshells):
            faces[i+1] = faces[i] * np.exp(-tau[i])
            # At very high optical depth exp(-tau) may underflow before
            # multiplication, even when the escaped luminosity is representable.
            thick = (tau[i] > 700.) & (faces[i] > 0.)
            faces[i+1, thick] = np.exp(np.log(faces[i, thick]) - tau[i, thick])
            absq[i] = faces[i] * (-np.expm1(-tau[i]))
    if not np.isfinite(faces).all() or not np.isfinite(absq).all():
        raise ValueError("nonrepresentable photon transport result")
    for value in (faces, absq, tau):
        value.setflags(write=False)
    return RadialPhotonResult(grid, faces, absq, tau)
