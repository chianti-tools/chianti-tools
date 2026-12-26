"""Optional standalone native RT ABI foundation. No runtime compilation."""
import ctypes as ct
import hashlib
import operator
from pathlib import Path
import sys
import numpy as np
from .state import PlasmaState

_D = np.ctypeslib.ndpointer(dtype=np.float64, flags=('C_CONTIGUOUS','ALIGNED'))
_I = np.ctypeslib.ndpointer(dtype=np.int32, flags=('C_CONTIGUOUS','ALIGNED'))
_DW = np.ctypeslib.ndpointer(dtype=np.float64, flags=('C_CONTIGUOUS','ALIGNED','WRITEABLE'))
_IW = np.ctypeslib.ndpointer(dtype=np.int32, flags=('C_CONTIGUOUS','ALIGNED','WRITEABLE'))
_N = ct.c_int64


def _load(library=None):
    name = 'ctrt.dll' if sys.platform=='win32' else ('libctrt.dylib' if sys.platform=='darwin' else 'libctrt.so')
    path = Path(library).resolve() if library is not None else Path(__file__).resolve().parents[1]/'cpp'/name
    try:
        lib = ct.CDLL(str(path))
        lib.ct_rt_abi_version.argtypes=[]
        lib.ct_rt_abi_version.restype=ct.c_int
        if lib.ct_rt_abi_version()!=1:
            raise RuntimeError('Incompatible RT ABI')
        lib.ct_rt_openmp_version.argtypes=[]
        lib.ct_rt_openmp_version.restype=ct.c_int
        lib.ct_rt_validate_layout.argtypes=[_N,_N,_I]
        lib.ct_rt_validate_layout.restype=ct.c_int
        lib.ct_rt_electron_density.argtypes=[_N,_N,_N,_I,_D,_D,_D,_DW,_IW,ct.c_int32]
        lib.ct_rt_electron_density.restype=ct.c_int
    except (OSError,AttributeError) as exc:
        raise RuntimeError(f'RT library unavailable or incompatible: {path}; build make rt OPENMP=1 in the cpp directory') from exc
    return lib,path


def native_rt_status(library=None):
    """Report optional native ABI availability and its actual library digest."""
    try:
        lib,path=_load(library)
        omp=lib.ct_rt_openmp_version()
        caps=['layout_validation','supplied_fraction_electron_density']
        if hasattr(lib,'ct_rt_spectral_version'):
            lib.ct_rt_spectral_version.argtypes=[]
            lib.ct_rt_spectral_version.restype=ct.c_int
            if lib.ct_rt_spectral_version()==1 and all(hasattr(lib,n) for n in ('ct_rt_verner','ct_rt_opacity','ct_rt_spectral_rates','ct_rt_volume_rates','ct_rt_spectral_moment_rates','ct_rt_volume_moment_rates')):
                caps.extend(['verner_cross_sections','bound_free_opacity','spectral_absorption_and_primary_excess','volumetric_absorption_and_primary_excess','energy_moment_primary_excess'])
        if hasattr(lib,'ct_rt_equilibrium_version'):
            lib.ct_rt_equilibrium_version.argtypes=[]
            lib.ct_rt_equilibrium_version.restype=ct.c_int
            if lib.ct_rt_equilibrium_version()==1 and hasattr(lib,'ct_rt_equilibrium'):
                caps.append('supplied_rate_charge_neutral_equilibrium')
                if hasattr(lib,'ct_rt_cx_equilibrium'): caps.append('supplied_charge_exchange_network')
        if hasattr(lib,'ct_rt_cooling_version'):
            lib.ct_rt_cooling_version.argtypes=[]
            lib.ct_rt_cooling_version.restype=ct.c_int
            if lib.ct_rt_cooling_version()==1 and all(hasattr(lib,n) for n in ('ct_rt_cooling_evaluate','ct_rt_cooling_coefficients')):
                caps.append('modern_cooling_six_process')
        if all(hasattr(lib,n) for n in ('ct_rt_cooling_total_version','ct_rt_cooling_prepare','ct_rt_cooling_destroy','ct_rt_cooling_prepared_bytes','ct_rt_cooling_total')):
            lib.ct_rt_cooling_total_version.argtypes=[]
            lib.ct_rt_cooling_total_version.restype=ct.c_int
            if lib.ct_rt_cooling_total_version()==1:caps.append('modern_cooling_total_prepared')
        if all(hasattr(lib,k) for k in ('ct_rt_amr_version','ct_rt_amr_count','ct_rt_amr_fill','ct_rt_amr_columns','ct_rt_amr_tau')):
            lib.ct_rt_amr_version.argtypes=[];lib.ct_rt_amr_version.restype=ct.c_int
            if lib.ct_rt_amr_version()==1:caps.append('aligned_dyadic_sparse_ray_cache')
        if all(hasattr(lib,k) for k in ('ct_rt_fused_version','ct_rt_fused_transport','ct_rt_prepared_balance','ct_rt_pie_residual','ct_rt_bvh_paths','ct_rt_formal_path','ct_rt_emergent_march','ct_rt_scatter_sweep','ct_rt_voigt_args','ct_rt_voigt_scale')):
            lib.ct_rt_fused_version.argtypes=[];lib.ct_rt_fused_version.restype=ct.c_int
            if lib.ct_rt_fused_version()==1:caps.extend(['fused_direct_rate_transport','prepared_balance','native_pie_residual','native_bvh','native_formal_march','native_emergent_march','native_slab_sweep','native_voigt_preparation'])
        return dict(available=True,abi=1,openmp=bool(omp),openmp_version=omp,
                    library_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),capabilities=caps)
    except (RuntimeError,OSError) as exc:
        return dict(available=False,reason=str(exc))


def electron_density(state: PlasmaState, *, threads=1, library=None):
    """Compute charge-neutral electron contribution of supplied ion fractions.

    No equilibrium solve, implicit extra elements or fallback on missing native
    library. Output is cm^-3. Invalid or overflowing values raise; caller
    should explicitly mask unsupported cells before constructing PlasmaState.
    """
    if not isinstance(state,PlasmaState):
        raise TypeError('state must be PlasmaState')
    if isinstance(threads,(bool,np.bool_)):
        raise ValueError('threads must be an integer in 1..1024')
    try:
        threads=operator.index(threads)
    except TypeError as exc:
        raise ValueError('threads must be an integer in 1..1024') from exc
    if not 1<=threads<=1024:
        raise ValueError('threads must be an integer in 1..1024')
    lib,_=_load(library)
    z=np.asarray(state.layout.atomic_numbers,dtype=np.int32)
    ne=np.empty(state.temperature_K.size,dtype=np.float64)
    status=np.empty(ne.size,dtype=np.int32)
    # Recheck extents at the native boundary; NumPy metadata is mutable even
    # for read-only arrays. Never send an undersized buffer to the C ABI.
    if state.abundance_per_H.shape!=(z.size,) or state.hydrogen_density_cm3.shape!=(ne.size,) or state.fractions.shape!=(ne.size,state.layout.nstages):
        raise ValueError('plasma array dimensions changed after construction')
    rc=lib.ct_rt_electron_density(ne.size,z.size,state.layout.nstages,z,
        state.abundance_per_H,state.hydrogen_density_cm3,state.fractions,ne,status,threads)
    if rc:
        raise ValueError(f'RT native state call rejected (code {rc})')
    bad=np.flatnonzero(status)
    if bad.size:
        raise ValueError(f'RT state invalid at cell {bad[0]} (status {status[bad[0]]})')
    return ne
