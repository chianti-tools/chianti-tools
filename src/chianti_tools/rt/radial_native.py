"""M12.6g opt-in native direct radial march; accepted reference is unchanged.

Full diagnostics or group-only escape/closure. Geometry/opacity supplied in
CGS; two independent luminosity moments, no intra-group spectral evolution.
"""
from dataclasses import dataclass
import ctypes as ct
import operator
import numpy as np

from .native import _load
from .radial_transport import SphericalShellGrid, RadialPhotonResult, _finite_array
from .radial_opacity import PreparedIonicOpacity
from .energy import EnergyGrid, GroupedSED
from .state import PlasmaState

_PTR=ct.POINTER(ct.c_double)
class _Buffer(ct.Structure):
    _fields_=[("data",_PTR),("size",ct.c_uint64)]
class _Moment(ct.Structure):
    _fields_=[(n,_Buffer) for n in ("face","absorbed","mean_flux","escaped","absorbed_fraction","closure")]
class _Output(ct.Structure):
    _fields_=[("width",_Buffer),("volume",_Buffer),("tau",_Buffer),("photon",_Moment),("energy",_Moment)]

def _buf(a):
    return _Buffer(a.ctypes.data_as(_PTR),a.size) if a is not None else _Buffer()

def _lib(library):
    lib,_=_load(library)
    try:
        lib.ct_rt_radial_version.argtypes=[]
        lib.ct_rt_radial_version.restype=ct.c_int
        if lib.ct_rt_radial_version()!=1:raise RuntimeError("incompatible native radial ABI")
        lib.ct_rt_radial_march.argtypes=[ct.c_int64,ct.c_int64,_Buffer,_Buffer,_Buffer,_Buffer,ct.POINTER(_Output),ct.c_int32]
        lib.ct_rt_radial_march.restype=ct.c_int
    except AttributeError as e:
        raise RuntimeError("native radial ABI missing; build make -f Makefile.radial rt-radial OPENMP=1") from e
    return lib

def native_radial_status(library=None):
    """Discover optional additive ABI, without changing accepted RT status API."""
    try:
        lib=_lib(library);return {"available":True,"abi":1,"openmp":bool(lib.ct_rt_openmp_version())}
    except (RuntimeError,OSError) as e:return {"available":False,"reason":str(e)}

@dataclass(frozen=True)
class NativeMoment:
    face: np.ndarray | None
    absorbed: np.ndarray | None
    mean_flux: np.ndarray | None
    escaped: np.ndarray
    absorbed_fraction: np.ndarray
    closure: np.ndarray

@dataclass(frozen=True)
class NativeRadialResult:
    grid: SphericalShellGrid
    photon: NativeMoment
    energy: NativeMoment | None
    optical_depth: np.ndarray | None
    widths_cm: np.ndarray | None
    volumes_cm3: np.ndarray | None
    output_bytes: int

    def photons(self):
        """Convert full photon diagnostics into accepted result type, no copy."""
        if self.photon.face is None:raise ValueError("full diagnostics required")
        return RadialPhotonResult(self.grid,self.photon.face,self.photon.absorbed,self.optical_depth)

def _integer(value,name,lo,hi):
    if isinstance(value,(bool,np.bool_)):raise ValueError(f"invalid {name}")
    try:n=operator.index(value)
    except TypeError as e:raise ValueError(f"invalid {name}") from e
    if not lo<=n<=hi:raise ValueError(f"invalid {name}")
    return n

def transport_moments_native(grid,opacity_cm1,incident_photon_rate_s,incident_energy_erg_s=None,
                             *,threads=1,full=True,max_output_bytes=512*1024**2,library=None):
    """Direct march; full=True returns faces, absorption, mean flux, tau and
    geometry, otherwise just escaped, absorbed fraction and closure per group.
    Cap applies to native output arrays, not validated input copies. The
    native core allocates no dynamic work arrays. Input buffers are snapshots.
    No automatic fallback to NumPy or silently truncated diagnostics.
    """
    if not isinstance(grid,SphericalShellGrid):raise TypeError("expected SphericalShellGrid")
    if not isinstance(full,bool):raise ValueError("full must be boolean")
    threads=_integer(threads,"threads",1,1024)
    cap=_integer(max_output_bytes,"max_output_bytes",0,2**63-1)
    grid=SphericalShellGrid(grid.faces_cm)
    k=_finite_array(opacity_cm1,2,"opacity")
    q=_finite_array(incident_photon_rate_s,1,"incident photon luminosity")
    l=None if incident_energy_erg_s is None else _finite_array(incident_energy_erg_s,1,"incident energy luminosity")
    ns,ng=grid.nshells,q.size
    if k.shape!=(ns,ng) or (l is not None and l.shape!=q.shape):raise ValueError("radial moment dimensions mismatch")
    if np.any(k<0) or np.any(q<0) or (l is not None and np.any(l<0)):
        raise ValueError("negative opacity or luminosity")
    count=(2 if l is not None else 1)
    nbytes=8*(count*3*ng+(2*ns+ns*ng+count*((ns+1)*ng+2*ns*ng) if full else 0))
    if nbytes>cap:raise ValueError("native radial outputs exceed max_output_bytes")
    lib=_lib(library)
    def allocate(enabled):
        if not enabled:return None,_Moment()
        vals=([np.empty((ns+1,ng)),np.empty((ns,ng)),np.empty((ns,ng))] if full else [None]*3)+[np.empty(ng) for _ in range(3)]
        return NativeMoment(*vals),_Moment(*map(_buf,vals))
    p,po=allocate(True);e,eo=allocate(l is not None)
    w,v,t=(np.empty(ns),np.empty(ns),np.empty((ns,ng))) if full else (None,None,None)
    o=_Output(_buf(w),_buf(v),_buf(t),po,eo)
    rc=lib.ct_rt_radial_march(ns,ng,_buf(grid.faces_cm),_buf(k),_buf(q),_buf(l),ct.byref(o),threads)
    if rc:raise ValueError(f"native radial march rejected (status {rc})")
    for a in [w,v,t,*vars(p).values(),*(vars(e).values() if e else [])]:
        if a is not None:a.setflags(write=False)
    return NativeRadialResult(grid,p,e,t,w,v,nbytes)

def transport_ionic_native(prepared,shells,state,source,*,threads=1,opacity_backend="native",
                           full=True,max_output_bytes=512*1024**2,library=None):
    """Opt-in march of the accepted prepared local opacity and grouped source.
    Returns native direct moments, not species/secondary/deposition ledgers.
    The earlier reference energy/deposition path remains unchanged.
    """
    if not isinstance(prepared,PreparedIonicOpacity) or not isinstance(shells,SphericalShellGrid):
        raise TypeError("expected prepared opacity and spherical shells")
    if not isinstance(state,PlasmaState) or state.layout!=prepared.layout or state.temperature_K.shape!=(shells.nshells,):
        raise ValueError("plasma layout or shell count mismatch")
    if not isinstance(source,GroupedSED):raise TypeError("expected GroupedSED")
    if not np.array_equal(source.grid.edges_eV,prepared.grid.edges_eV):raise ValueError("source energy grid mismatch")
    source=GroupedSED(EnergyGrid(source.grid.edges_eV),source.luminosity_erg_s,source.photon_rate_s)
    k=prepared.opacity(state,backend=opacity_backend,threads=threads if opacity_backend=="native" else 1)
    return transport_moments_native(shells,k,source.photon_rate_s,source.luminosity_erg_s,
            threads=threads,full=full,max_output_bytes=max_output_bytes,library=library)
