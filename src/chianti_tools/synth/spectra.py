"""Optically thin, velocity-resolved synthetic observations on Cartesian grids."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .. import cie
from .model import _WEIGHTS
from .projection import _cell_power, _uniform_axis, project, _ARCSEC_PER_RAD
from .readers._common import PC, KB

_AMU = 1.66053906660e-24

@dataclass
class LineProfile:
    """Spatially integrated luminosity per velocity channel (erg s^-1)."""
    ion: str
    wavelength: float
    velocity_edges_kms: np.ndarray
    luminosity: np.ndarray

    @property
    def velocity_centers_kms(self):
        return (self.velocity_edges_kms[1:] + self.velocity_edges_kms[:-1])/2

    @property
    def luminosity_density(self):
        """erg s^-1 per km s^-1."""
        return self.luminosity / np.diff(self.velocity_edges_kms)

    @property
    def total_luminosity(self):
        return float(self.luminosity.sum())

@dataclass
class PositionVelocity:
    """Long-slit channel luminosity, axes (velocity, position), erg s^-1."""
    ion: str
    wavelength: float
    los_axis: str
    position_axis: str
    position_edges_cm: np.ndarray
    velocity_edges_kms: np.ndarray
    luminosity: np.ndarray
    slit_center_pc: float | None
    slit_width_pc: float | None

    @property
    def position_edges_pc(self):
        return self.position_edges_cm / PC

    @property
    def total_luminosity(self):
        return float(self.luminosity.sum())

@dataclass
class PPVCube:
    """Channel-integrated luminosities with order (velocity, vertical, horizontal).

    Velocity bin edges in km/s, physical sky edges in cm. Positive velocity
    is recession by convention (observer on negative LOS axis for los_sign=1).
    """
    ion: str
    wavelength: float
    los_axis: str
    horizontal_axis: str
    vertical_axis: str
    horizontal_edges_cm: np.ndarray
    vertical_edges_cm: np.ndarray
    velocity_edges_kms: np.ndarray
    pixel_area_cm2: float
    luminosity_cube: np.ndarray
    input_luminosity: float
    los_sign: int
    thermal: bool
    instrumental_fwhm_kms: float

    @property
    def horizontal_edges_pc(self):
        return self.horizontal_edges_cm / PC

    @property
    def vertical_edges_pc(self):
        return self.vertical_edges_cm / PC

    @property
    def velocity_centers_kms(self):
        return (self.velocity_edges_kms[1:] + self.velocity_edges_kms[:-1])/2

    @property
    def total_luminosity(self):
        return float(self.luminosity_cube.sum())

    @property
    def lost_luminosity(self):
        """Power outside the specified velocity window (roundoff clipped)."""
        return max(0., self.input_luminosity - self.total_luminosity)

    @property
    def luminosity_map(self):
        return self.luminosity_cube.sum(axis=0)

    @property
    def surface_brightness(self):
        """Channel-integrated intensity, erg cm^-2 s^-1 sr^-1."""
        return self.luminosity_cube / (4*np.pi*self.pixel_area_cm2)

    @property
    def surface_brightness_arcsec2(self):
        return self.surface_brightness / _ARCSEC_PER_RAD**2

    @property
    def surface_brightness_density(self):
        """Intensity per km s^-1; handles unequal velocity bins."""
        return self.surface_brightness / np.diff(self.velocity_edges_kms)[:,None,None]

    def profile(self):
        return LineProfile(self.ion,self.wavelength,self.velocity_edges_kms,
                           self.luminosity_cube.sum(axis=(1,2)))

    def pv(self, *, along=None, slit_center_pc=None, slit_width_pc=None):
        return pv(self,along=along,slit_center_pc=slit_center_pc,slit_width_pc=slit_width_pc)

def ppv(line, velocity_edges_kms, *, axis="z", los_sign=1, thermal=False,
        instrumental_fwhm_kms=0., max_cube_bytes=512*1024**2):
    """Bin cell luminosities by LOS velocity and sky position.

    Unbroadened channels use half-open bins (last includes right edge).
    Optional Gaussian Doppler broadening uses sigma=sqrt(kT/m_ion), combined
    in quadrature with the instrumental Gaussian FWHM/2.35482. Thermal
    masses use conventional elemental atomic weights and neglect electrons.
    Gaussian weights are exact CDF differences, not sampled bin centers;
    tails outside the window are *not* renormalized. SciPy is required only
    for nonzero broadening. The cube memory limit covers the output array,
    not total working memory. No spatial PSF, rotation, opacity or AMR.
    """
    edges=np.array(velocity_edges_kms,dtype=float,copy=True)
    if edges.ndim!=1 or edges.size<2 or np.any(~np.isfinite(edges)) or np.any(np.diff(edges)<=0):
        raise ValueError("velocity_edges_kms must be finite and strictly increasing")
    if los_sign not in (-1,1):
        raise ValueError("los_sign must be +1 or -1")
    fwhm=float(instrumental_fwhm_kms)
    if not np.isfinite(fwhm) or fwhm<0:
        raise ValueError("instrumental_fwhm_kms must be finite and nonnegative")
    if not isinstance(max_cube_bytes,(int,np.integer)) or max_cube_bytes<=0:
        raise ValueError("max_cube_bytes must be a positive integer")
    # Reuse accepted full geometry validation and map orientation.
    m=project(line,axis=axis)
    c=line.plasma.cells
    power=_cell_power(line)
    nh=m.horizontal_edges_cm.size-1
    nv=m.vertical_edges_cm.size-1
    nb=edges.size-1
    if nb*nh*nv*8>max_cube_bytes:
        raise ValueError("PPV cube exceeds max_cube_bytes; reduce channels or raise limit explicitly")
    h,v=("xyz".index(a) for a in (m.horizontal_axis,m.vertical_axis))
    ih=_uniform_axis(c.position_cm[h],c.width_cm[h],power.size)[0]
    iv=_uniform_axis(c.position_cm[v],c.width_cm[v],power.size)[0]
    pixel=ih+nh*iv
    if len(c.velocity_cm_s)!=3:
        raise ValueError("Expected three Cartesian velocity arrays")
    speed=np.asarray(c.velocity_cm_s["xyz".index(axis)],dtype=float)
    if speed.shape!=power.shape or np.any(~np.isfinite(speed)):
        raise ValueError("LOS velocity must be finite and aligned")
    speed=los_sign*speed/1e5
    sigma=np.full(power.shape,fwhm/np.sqrt(8*np.log(2)))
    if thermal:
        z,_,_=cie.ion_to_z_stage(line.ion)
        if not 0<z<len(_WEIGHTS):
            raise ValueError("Unsupported ion mass for thermal broadening")
        t=np.asarray(c.temperature,dtype=float)
        if t.shape!=power.shape or np.any(~np.isfinite(t)) or np.any(t<0):
            raise ValueError("Temperature must be finite, nonnegative and aligned")
        sigma=np.hypot(sigma,np.sqrt(KB*t/(_WEIGHTS[z]*_AMU))/1e5)
    if np.any(~np.isfinite(sigma)):
        raise ValueError("Nonfinite Gaussian dispersion")
    cube=np.zeros((nb,nv*nh))
    delta=(sigma==0)&(power>0)
    b=np.searchsorted(edges,speed[delta],side="right")-1
    b[speed[delta]==edges[-1]]=nb-1
    valid=(b>=0)&(b<nb)
    np.add.at(cube,(b[valid],pixel[delta][valid]),power[delta][valid])
    active=(sigma>0)&(power>0)
    if np.any(active):
        try:
            from scipy.special import ndtr
        except ImportError as exc:
            raise ImportError("Gaussian broadening requires scipy (install chianti-tools[synth])") from exc
        s=speed[active]; sig=sigma[active]; p=power[active]; idx=pixel[active]
        # Stable survival-function differences in the positive tail.
        for j in range(nb):
            lo=(edges[j]-s)/sig; hi=(edges[j+1]-s)/sig
            frac=np.where(lo>=0,ndtr(-lo)-ndtr(-hi),ndtr(hi)-ndtr(lo))
            cube[j]+=np.bincount(idx,weights=p*frac,minlength=nh*nv)
    if np.any(~np.isfinite(cube)) or not np.isfinite(cube.sum()):
        raise ValueError("Nonfinite velocity-resolved luminosity")
    return PPVCube(line.ion,line.matched_wavelength,axis,m.horizontal_axis,m.vertical_axis,
                   m.horizontal_edges_cm,m.vertical_edges_cm,edges,m.pixel_area_cm2,
                   cube.reshape(nb,nv,nh),m.total_luminosity,int(los_sign),bool(thermal),fwhm)

def line_profile(cube):
    """Return the spatially integrated spectrum of a PPVCube."""
    if not isinstance(cube,PPVCube):
        raise TypeError("Expected PPVCube")
    return cube.profile()

def pv(cube, *, along=None, slit_center_pc=None, slit_width_pc=None):
    """Extract a horizontal or vertical long slit from a PPVCube.

    Default is full sky width. Specify both center and positive width in pc
    on the perpendicular axis to select a finite slit. Fractional boundary
    pixel overlap assumes constant intensity within each pixel. No rotation.
    """
    if not isinstance(cube,PPVCube):
        raise TypeError("Expected PPVCube")
    along=cube.horizontal_axis if along is None else along
    if along==cube.horizontal_axis:
        pos=cube.horizontal_edges_cm; cross=cube.vertical_edges_pc
        data=cube.luminosity_cube
    elif along==cube.vertical_axis:
        pos=cube.vertical_edges_cm; cross=cube.horizontal_edges_pc
        data=cube.luminosity_cube.transpose(0,2,1)
    else:
        raise ValueError("along must be one of the two sky axes")
    if slit_center_pc is None and slit_width_pc is None:
        result=data.sum(axis=1)
    else:
        if slit_center_pc is None or slit_width_pc is None:
            raise ValueError("Provide both slit_center_pc and slit_width_pc")
        center=float(slit_center_pc); width=float(slit_width_pc)
        if not np.isfinite(center) or not np.isfinite(width) or width<=0:
            raise ValueError("Slit center must be finite and width positive")
        lo=center-width/2; hi=center+width/2
        weight=np.clip(np.minimum(cross[1:],hi)-np.maximum(cross[:-1],lo),0,None)/np.diff(cross)
        result=np.einsum("vch,c->vh",data,weight)
    return PositionVelocity(cube.ion,cube.wavelength,cube.los_axis,along,pos,
                            cube.velocity_edges_kms,result,slit_center_pc,slit_width_pc)
