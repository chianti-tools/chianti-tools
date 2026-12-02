"""Flux-accounted post-binning instrumental response and idealized detector counts."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .spectra import PPVCube
from .projection import _ARCSEC_PER_RAD
from .geometry import _edges, _uniform_edges
from .readers._common import PC

_C_KMS=299792.458
_HC=6.62607015e-27*2.99792458e10
_FWHM_SIGMA=np.sqrt(8*np.log(2))

def _positive(value,name,zero=False):
    value=float(value)
    if not np.isfinite(value) or value<0 or (value==0 and not zero):
        raise ValueError(f"{name} must be finite and {'nonnegative' if zero else 'positive'}")
    return value

def _matrix(src,dst,sigma):
    """Fraction of uniform input-bin mass transferred into each output bin.

    Gaussian convolution of a top-hat source bin integrated over output
    boundaries; stable decomposition into exact overlap plus tail correction.
    No boundary renormalization.
    """
    a,b=src[:-1][None,:],src[1:][None,:]
    c,d=dst[:-1][:,None],dst[1:][:,None]
    overlap=np.maximum(0,np.minimum(b,d)-np.maximum(a,c))
    if sigma==0: return overlap/(b-a)
    from scipy.special import ndtr
    def tail(x):
        with np.errstate(over="ignore",invalid="ignore"):
            t=np.minimum(np.abs(x)/sigma,40.)
            return sigma*(np.exp(-.5*t*t)/np.sqrt(2*np.pi)-t*ndtr(-t))
    mass=overlap+tail(d-a)-tail(d-b)-tail(c-a)+tail(c-b)
    return np.clip(mass/(b-a),0,1)

def _apply(a,m,axis):
    x=np.moveaxis(a,axis,-1)
    return np.moveaxis(x@m.T,-1,axis)

@dataclass
class InstrumentObservation:
    """Noise-free response, with separate detector sampling available.

    cube contains luminosity per observed voxel; input is the intrinsic
    PPV window luminosity, not all simulation-cell power.
    """
    cube: PPVCube
    source_luminosity: float
    after_spatial_luminosity: float
    psf_fwhm_pc: tuple
    lsf_fwhm_kms: float
    distance_pc: float | None
    source_instrumental_fwhm_kms: float
    viewing: object = None

    @property
    def spatial_lost_luminosity(self):
        return max(0.,self.source_luminosity-self.after_spatial_luminosity)

    @property
    def spectral_lost_luminosity(self):
        return max(0.,self.after_spatial_luminosity-self.cube.total_luminosity)

    @property
    def flux_cube(self):
        """Channel-integrated energy flux per spaxel, erg cm^-2 s^-1."""
        if self.distance_pc is None: raise ValueError("Distance is required for flux")
        return self.cube.luminosity_cube/(4*np.pi*(self.distance_pc*PC)**2)

    @property
    def horizontal_edges_arcsec(self):
        if self.distance_pc is None: raise ValueError("Distance is required for angular coordinates")
        return self.cube.horizontal_edges_pc/self.distance_pc*_ARCSEC_PER_RAD

    @property
    def vertical_edges_arcsec(self):
        if self.distance_pc is None: raise ValueError("Distance is required for angular coordinates")
        return self.cube.vertical_edges_pc/self.distance_pc*_ARCSEC_PER_RAD

@dataclass
class DetectorCounts:
    """Idealized detector electrons, not luminosity or calibrated flux."""
    expected_source: np.ndarray
    expected_background: np.ndarray
    electrons: np.ndarray | None
    exposure_s: float
    collecting_area_cm2: float
    throughput: float
    read_noise_e: float
    seed: int | None

def _pair(value,name):
    vals=np.asarray(value,float)
    if vals.ndim==0: vals=np.repeat(vals,2)
    if vals.shape!=(2,) or not np.isfinite(vals).all() or np.any(vals<0):
        raise ValueError(f"{name} must be nonnegative scalar or (horizontal,vertical)")
    return tuple(float(x) for x in vals)

def observe(cube, *, distance_pc=None, psf_fwhm_pc=None, psf_fwhm_arcsec=None,
            lsf_fwhm_kms=None, resolving_power=None, sky_edges_pc=None,
            pixel_scale_arcsec=None, velocity_edges_kms=None,
            allow_additional_lsf=False, max_cube_bytes=512*1024**2):
    """Convolve/rebin an existing PPV with separable Gaussian PSF and LSF.

    Input brightness/spectral density uniform inside each voxel; Gaussian
    transfer integrated over input and output bins (no point sampling).
    PSF scalar or horizontal/vertical FWHM (physical pc or angular arcsec).
    LSF FWHM in km/s or c/R (nonrelativistic narrow-line convention).
    Angular pixel sampling uses small-angle Euclidean geometry, centered on
    input field and covering its extent. Explicit uniform sky edges permit
    cropping/padding. Default output edges match input. Zero exterior;
    out-of-window flux is recorded, never renormalized. Existing pre-binning
    instrumental FWHM and extra LSF cannot be combined accidentally.
    Memory guard covers individual arrays, not total working memory.
    """
    if not isinstance(cube,PPVCube): raise TypeError("Expected PPVCube")
    if not isinstance(max_cube_bytes,(int,np.integer)) or max_cube_bytes<=0:
        raise ValueError("max_cube_bytes must be positive integer")
    dist=None if distance_pc is None else _positive(distance_pc,"distance_pc")
    if psf_fwhm_pc is not None and psf_fwhm_arcsec is not None: raise ValueError("Choose physical or angular PSF")
    if psf_fwhm_arcsec is not None:
        if dist is None: raise ValueError("Angular PSF requires distance_pc")
        psf=tuple(x*dist/_ARCSEC_PER_RAD for x in _pair(psf_fwhm_arcsec,"psf_fwhm_arcsec"))
    else: psf=_pair(0 if psf_fwhm_pc is None else psf_fwhm_pc,"psf_fwhm_pc")
    if lsf_fwhm_kms is not None and resolving_power is not None: raise ValueError("Choose LSF FWHM or resolving power")
    lsf=_C_KMS/_positive(resolving_power,"resolving_power") if resolving_power is not None else _positive(0 if lsf_fwhm_kms is None else lsf_fwhm_kms,"lsf_fwhm_kms",True)
    old=_positive(cube.instrumental_fwhm_kms,"source instrumental FWHM",True)
    if old>0 and lsf>0 and not allow_additional_lsf:
        raise ValueError("Source already has instrumental broadening; use a thermal-only cube or explicitly allow additional LSF")
    h=_uniform_edges(cube.horizontal_edges_pc,"input horizontal edges")
    v=_uniform_edges(cube.vertical_edges_pc,"input vertical edges")
    e=_edges(cube.velocity_edges_kms,"input velocity edges")
    a=np.asarray(cube.luminosity_cube,float)
    if a.shape!=(len(e)-1,len(v)-1,len(h)-1) or not np.isfinite(a).all() or np.any(a<0):
        raise ValueError("Invalid input luminosity cube")
    if sky_edges_pc is not None and pixel_scale_arcsec is not None: raise ValueError("Choose explicit edges or angular sampling")
    if pixel_scale_arcsec is not None:
        if dist is None: raise ValueError("Angular sampling requires distance_pc")
        pitch=_pair(pixel_scale_arcsec,"pixel_scale_arcsec")
        if min(pitch)<=0: raise ValueError("Pixel scale must be positive")
        def grid(x,p):
            step=p*dist/_ARCSEC_PER_RAD
            ratio=(x[-1]-x[0])/step
            if not np.isfinite(ratio) or ratio>max_cube_bytes//8: raise ValueError("Requested angular grid exceeds memory limit")
            n=max(1,int(np.ceil(ratio-1e-10)))
            return (x[0]+x[-1])/2+(np.arange(n+1)-n/2)*step
        hh,vv=grid(h,pitch[0]),grid(v,pitch[1])
    elif sky_edges_pc is not None:
        if len(sky_edges_pc)!=2: raise ValueError("Expected horizontal and vertical sky edges")
        hh,vv=(_uniform_edges(x,"output sky edges") for x in sky_edges_pc)
    else: hh,vv=h.copy(),v.copy()
    ee=e.copy() if velocity_edges_kms is None else _edges(velocity_edges_kms,"output velocity edges")
    # Check each intermediate and transfer matrix before allocation.
    nh,nv,ne=len(h)-1,len(v)-1,len(e)-1
    H,V,E=len(hh)-1,len(vv)-1,len(ee)-1
    if max(ne*nv*H,ne*V*H,E*V*H,H*nh,V*nv,E*ne)*8>max_cube_bytes:
        raise ValueError("Instrument response exceeds max_cube_bytes")
    total=float(a.sum())
    if not np.isfinite(total): raise ValueError("Nonfinite input luminosity")
    b=a.copy() if psf[0]==0 and np.array_equal(h,hh) else _apply(a,_matrix(h,hh,psf[0]/_FWHM_SIGMA),2)
    if psf[1]>0 or not np.array_equal(v,vv): b=_apply(b,_matrix(v,vv,psf[1]/_FWHM_SIGMA),1)
    spatial=float(b.sum())
    if lsf>0 or not np.array_equal(e,ee): b=_apply(b,_matrix(e,ee,lsf/_FWHM_SIGMA),0)
    if not np.isfinite(b).all() or np.any(b<0) or not np.isfinite(b.sum()): raise ValueError("Invalid response output")
    out=PPVCube(cube.ion,cube.wavelength,cube.los_axis,cube.horizontal_axis,cube.vertical_axis,
        hh*PC,vv*PC,ee,float((hh[1]-hh[0])*(vv[1]-vv[0])*PC**2),b,total,
        cube.los_sign,cube.thermal,float(np.hypot(old,lsf)))
    return InstrumentObservation(out,total,spatial,psf,lsf,dist,old,getattr(cube,"viewing",None))

def detector_counts(observation, *, exposure_s, collecting_area_cm2, throughput=1.,
                    background_e=0., read_noise_e=0., sample=False, seed=None):
    """Constant-throughput ideal detector; Poisson source+background plus Gaussian read noise.

    Expected source electrons use rest-wavelength photon energy; assumes
    narrow line, one electron per detected photon, no saturation/sky model.
    Background is expected electrons per output voxel (scalar or array).
    Read noise applies only to sampled counts; negative noisy values allowed.
    """
    if not isinstance(observation,InstrumentObservation): raise TypeError("Expected InstrumentObservation")
    exposure=_positive(exposure_s,"exposure_s")
    area=_positive(collecting_area_cm2,"collecting_area_cm2")
    eff=_positive(throughput,"throughput",True)
    if eff>1: raise ValueError("throughput cannot exceed one")
    read=_positive(read_noise_e,"read_noise_e",True)
    wave=_positive(observation.cube.wavelength,"wavelength")
    source=observation.flux_cube*exposure*area*eff*(wave*1e-8/_HC)
    background=np.broadcast_to(np.asarray(background_e,float),source.shape).copy()
    if not np.isfinite(background).all() or np.any(background<0) or not np.isfinite(source).all():
        raise ValueError("Invalid detector expectation")
    electrons=None
    if sample:
        rng=np.random.default_rng(seed)
        electrons=rng.poisson(source+background).astype(float)
        if read: electrons+=rng.normal(0,read,source.shape)
    return DetectorCounts(source,background,electrons,exposure,area,eff,read,seed)
