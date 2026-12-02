"""Conservative cell-center viewing geometry and finite-aperture IFU diagnostics."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .. import cie
from .model import _WEIGHTS
from .projection import _cell_power, project
from .readers._common import PC, KB
from .spectra import PPVCube, _AMU

@dataclass(frozen=True)
class ViewingGeometry:
    """Inclination from +z; azimuth from +x toward +y; roll from sky u toward v.

    u, v and LOS form a right-handed frame. At zero angles u=x,v=y,LOS=z.
    Observer lies on negative LOS; positive recession is v dot LOS.
    Origin is a Cartesian position in pc, not an angular pointing.
    """
    inclination_deg: float = 0.
    azimuth_deg: float = 0.
    roll_deg: float = 0.
    origin_pc: tuple = (0.,0.,0.)

    def __post_init__(self):
        a=np.asarray([self.inclination_deg,self.azimuth_deg,self.roll_deg],float)
        o=np.asarray(self.origin_pc,float)
        if not np.all(np.isfinite(a)) or not 0<=a[0]<=180 or o.shape!=(3,) or not np.all(np.isfinite(o)):
            raise ValueError("Invalid viewing angles or Cartesian origin")

    @property
    def basis(self):
        i,a,r=np.deg2rad([self.inclination_deg,self.azimuth_deg,self.roll_deg])
        u=np.array([np.cos(i)*np.cos(a),np.cos(i)*np.sin(a),-np.sin(i)])
        v=np.array([-np.sin(a),np.cos(a),0.])
        n=np.array([np.sin(i)*np.cos(a),np.sin(i)*np.sin(a),np.cos(i)])
        return np.stack([np.cos(r)*u+np.sin(r)*v,-np.sin(r)*u+np.cos(r)*v,n])

@dataclass
class ViewedPPVCube(PPVCube):
    """PPV cube with explicit 3-D viewing frame and sky-window luminosity accounting."""
    viewing: ViewingGeometry
    sky_luminosity: float

    @property
    def spatial_lost_luminosity(self):
        return max(0.,self.input_luminosity-self.sky_luminosity)

    @property
    def spectral_lost_luminosity(self):
        return max(0.,self.sky_luminosity-self.total_luminosity)

def _edges(values,name):
    e=np.array(values,dtype=float,copy=True)
    if e.ndim!=1 or len(e)<2 or not np.all(np.isfinite(e)) or np.any(np.diff(e)<=0):
        raise ValueError(f"{name} must be finite and strictly increasing")
    return e

def _uniform_edges(values,name):
    e=_edges(values,name)
    if not np.allclose(np.diff(e),e[1]-e[0],rtol=1e-8,atol=0):
        raise ValueError(f"{name} must be uniform")
    return e

def _bin(values,edges):
    i=np.searchsorted(edges,values,side="right")-1
    i[values==edges[-1]]=len(edges)-2
    return i

def view_ppv(line, velocity_edges_kms, *, viewing=None, pixel_size_pc=None,
             sky_edges_pc=None, los_sign=1, thermal=False,
             instrumental_fwhm_kms=0., max_cube_bytes=512*1024**2):
    """Project the cell centers onto an oblique uniform sky grid.

    The full luminosity of each cell is assigned to the sky pixel containing
    its projected center; this is conservative, not an exact voxel-footprint
    ray integral. Use pixel sizes comparable to simulation resolution and
    assess spatial convergence. Default edges cover the projected domain
    corners; alternatively pass (u_edges_pc,v_edges_pc). A cropped field
    reports spatial and spectral loss separately. Spectral deposition follows
    M10.5's half-open bins and bin-integrated Gaussian convention.
    """
    viewing=ViewingGeometry() if viewing is None else viewing
    if not isinstance(viewing,ViewingGeometry): raise TypeError("Expected ViewingGeometry")
    e=_edges(velocity_edges_kms,"velocity edges")
    fwhm=float(instrumental_fwhm_kms)
    if los_sign not in (-1,1) or not np.isfinite(fwhm) or fwhm<0:
        raise ValueError("Invalid LOS sign or instrumental FWHM")
    if not isinstance(max_cube_bytes,(int,np.integer)) or max_cube_bytes<=0:
        raise ValueError("max_cube_bytes must be a positive integer")
    # Preserve accepted geometry qualification (complete uniform Cartesian grid).
    m=project(line,axis="z")
    c=line.plasma.cells; power=_cell_power(line)
    origin=np.asarray(viewing.origin_pc); basis=viewing.basis
    pos=np.asarray(c.position_cm,dtype=float)/PC-origin[:,None]
    u,v,_=basis@pos
    if sky_edges_pc is not None:
        if pixel_size_pc is not None: raise ValueError("Specify pixel size or explicit sky edges, not both")
        if len(sky_edges_pc)!=2: raise ValueError("Expected u and v edges")
        he,ve=(_uniform_edges(x,"sky edges") for x in sky_edges_pc)
    else:
        pitch=float(min(w[0] for w in c.width_cm)/PC if pixel_size_pc is None else pixel_size_pc)
        if not np.isfinite(pitch) or pitch<=0: raise ValueError("pixel_size_pc must be finite and positive")
        # Include projected half-cell extents; center the output on projected domain.
        half=np.abs(basis[:2])@np.array([w[0]/(2*PC) for w in c.width_cm])
        extents=[(q.min()-d,q.max()+d) for q,d in zip((u,v),half)]
        counts=[max(1,int(np.ceil((hi-lo)/pitch-1e-10))) for lo,hi in extents]
        if counts[0]*counts[1]*(e.size-1)*8>max_cube_bytes:
            raise ValueError("PPV cube exceeds max_cube_bytes")
        he,ve=[(lo+hi)/2+(np.arange(n+1)-n/2)*pitch for (lo,hi),n in zip(extents,counts)]
    nh,nv=len(he)-1,len(ve)-1; nb=len(e)-1
    if nh*nv*nb*8>max_cube_bytes: raise ValueError("PPV cube exceeds max_cube_bytes")
    # Bin using precisely the exported physical sky edge convention.
    he_cm,ve_cm=he*PC,ve*PC
    he,ve=he_cm/PC,ve_cm/PC
    h=_bin(u,he); j=_bin(v,ve)
    inside=(h>=0)&(h<nh)&(j>=0)&(j<nv)
    sky=float(power[inside].sum())
    vel=np.asarray(c.velocity_cm_s,dtype=float)
    if vel.shape!=(3,power.size) or not np.all(np.isfinite(vel)): raise ValueError("Invalid cell velocities")
    speed=los_sign*(basis[2]@vel)/1e5
    sigma=np.full(power.shape,fwhm/np.sqrt(8*np.log(2)))
    if thermal:
        z,_,_=cie.ion_to_z_stage(line.ion)
        if not 0<z<len(_WEIGHTS): raise ValueError("Unsupported ion mass")
        t=np.asarray(c.temperature,float)
        if t.shape!=power.shape or not np.all(np.isfinite(t)) or np.any(t<0): raise ValueError("Invalid temperature")
        sigma=np.hypot(sigma,np.sqrt(KB*t/(_WEIGHTS[z]*_AMU))/1e5)
    if not np.all(np.isfinite(sigma)): raise ValueError("Nonfinite Gaussian dispersion")
    pixel=h+nh*j
    cube=np.zeros((nb,nv*nh))
    delta=inside&(sigma==0)&(power>0)
    b=_bin(speed[delta],e); good=(b>=0)&(b<nb)
    np.add.at(cube,(b[good],pixel[delta][good]),power[delta][good])
    active=inside&(sigma>0)&(power>0)
    if active.any():
        from scipy.special import ndtr
        s=speed[active]; sig=sigma[active]; p=power[active]; idx=pixel[active]
        for k in range(nb):
            lo=(e[k]-s)/sig; hi=(e[k+1]-s)/sig
            frac=np.where(lo>=0,ndtr(-lo)-ndtr(-hi),ndtr(hi)-ndtr(lo))
            cube[k]+=np.bincount(idx,weights=p*frac,minlength=nh*nv)
    if not np.all(np.isfinite(cube)) or not np.isfinite(cube.sum()): raise ValueError("Nonfinite PPV")
    return ViewedPPVCube(line.ion,line.matched_wavelength,"view","u","v",he_cm,ve_cm,e,
        float((he[1]-he[0])*(ve[1]-ve[0])*PC**2),cube.reshape(nb,nv,nh),
        m.total_luminosity,int(los_sign),bool(thermal),fwhm,viewing,sky)

@dataclass
class ChannelMap:
    """Integrated channel luminosity map, erg/s per sky pixel."""
    velocity_min_kms: float
    velocity_max_kms: float
    luminosity_map: np.ndarray

@dataclass
class MomentMaps:
    """Moment 0 luminosity, moment 1 mean velocity, moment 2 dispersion."""
    moment0: np.ndarray
    moment1: np.ndarray
    moment2: np.ndarray

def channel_map(cube, vmin_kms, vmax_kms):
    """Integrate a velocity interval; fractional bins assume constant spectral density."""
    lo,hi=float(vmin_kms),float(vmax_kms)
    if not np.isfinite(lo) or not np.isfinite(hi) or lo>=hi: raise ValueError("Invalid channel interval")
    e=cube.velocity_edges_kms
    w=np.maximum(0,np.minimum(e[1:],hi)-np.maximum(e[:-1],lo))/np.diff(e)
    return ChannelMap(lo,hi,np.einsum("v,vij->ij",w,cube.luminosity_cube))

def moment_maps(cube, *, min_luminosity=0.):
    """Bin-center moments; empty/below-threshold pixels have NaN kinematics.

    Moment 2 is standard deviation, not raw second moment. No sub-bin
    broadening correction or instrumental deconvolution.
    """
    threshold=float(min_luminosity)
    if not np.isfinite(threshold) or threshold<0: raise ValueError("Invalid threshold")
    a=cube.luminosity_cube; v=cube.velocity_centers_kms
    m0=a.sum(axis=0); good=(m0>0)&(m0>=threshold)
    mean=np.full(m0.shape,np.nan); sig=mean.copy()
    np.divide(np.einsum("v,vij->ij",v,a),m0,out=mean,where=good)
    # Accumulate centered variance, avoiding cancellation from raw moments.
    var=np.zeros_like(m0)
    for k,s in enumerate(v):
        var+=a[k]*np.where(good,(s-mean)**2,0.)
    np.divide(var,m0,out=sig,where=good)
    return MomentMaps(m0,mean,np.sqrt(sig))

def _clip(poly,axis,bound,greater):
    if not len(poly): return []
    out=[]
    prev=poly[-1]; pin=(prev[axis]>=bound if greater else prev[axis]<=bound)
    for cur in poly:
        cin=(cur[axis]>=bound if greater else cur[axis]<=bound)
        if cin!=pin:
            t=(bound-prev[axis])/(cur[axis]-prev[axis])
            out.append(prev+t*(cur-prev))
        if cin: out.append(cur)
        prev,pin=cur,cin
    return out

def _area(poly):
    if len(poly)<3:return 0.
    q=np.array(poly); q=q-q[0]
    return abs(float(np.dot(q[:,0],np.roll(q[:,1],-1))-np.dot(q[:,1],np.roll(q[:,0],-1))))/2

@dataclass
class SlitPV:
    """Rotated finite aperture PV, luminosity per position and velocity bin."""
    luminosity: np.ndarray
    position_edges_pc: np.ndarray
    velocity_edges_kms: np.ndarray
    pa_deg: float
    center_pc: tuple
    width_pc: float
    ion: str
    wavelength: float
    los_axis: str
    position_axis: str = "s"

    @property
    def total_luminosity(self): return float(self.luminosity.sum())

def slit_pv(cube, position_edges_pc, *, pa_deg=0., center_pc=(0.,0.), width_pc):
    """Exact area overlap of sky pixels with rotated rectangular slit bins.

    PA is measured from +vertical toward +horizontal (astronomical convention
    in a physical sky frame, not celestial RA/Dec); s=0 at center_pc (u,v).
    Position edges set finite length and sampling. Assumes uniform pixel
    brightness; no interpolation or nearest-neighbor slit approximation.
    """
    e=_edges(position_edges_pc,"slit position edges")
    center=np.asarray(center_pc,float); width=float(width_pc); pa=float(pa_deg)
    if center.shape!=(2,) or not np.all(np.isfinite(center)) or not np.isfinite(pa) or not np.isfinite(width) or width<=0:
        raise ValueError("Invalid slit geometry")
    theta=np.deg2rad(pa); s=np.array([np.sin(theta),np.cos(theta)]); t=np.array([np.cos(theta),-np.sin(theta)])
    he,ve=cube.horizontal_edges_pc,cube.vertical_edges_pc
    data=cube.luminosity_cube; out=np.zeros((data.shape[0],len(e)-1))
    for j,i in np.argwhere(np.any(data>0,axis=0)):
        corners=np.array([[he[i],ve[j]],[he[i+1],ve[j]],[he[i+1],ve[j+1]],[he[i],ve[j+1]]])-center
        poly=np.column_stack((corners@s,corners@t))
        poly=_clip(_clip(poly,1,-width/2,True),1,width/2,False)
        if len(poly)<3: continue
        a=np.asarray(poly)[:,0]; start=max(0,np.searchsorted(e,a.min(),side="right")-1)
        stop=min(len(e)-1,np.searchsorted(e,a.max(),side="left"))
        pixelarea=(he[i+1]-he[i])*(ve[j+1]-ve[j])
        for k in range(start,stop):
            area=_area(_clip(_clip(poly,0,e[k],True),0,e[k+1],False))
            if area>0: out[:,k]+=data[:,j,i]*min(1.,area/pixelarea)
    return SlitPV(out,e,cube.velocity_edges_kms,pa,tuple(center),width,cube.ion,cube.wavelength,cube.los_axis)
