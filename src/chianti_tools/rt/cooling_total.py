"""Exact total-only warm cooling with an owned native prepared table.

M12.5k.6 snapshots the supplied nodes and precomputes logarithms; it does
not interpolate pre-summed coefficients or replace any accepted physics.
"""
from dataclasses import dataclass
import ctypes as ct
import operator
import threading
from types import MappingProxyType
import weakref
import numpy as np
from .native import _N, _D, _DW
from .cooling_native import _bind, _U
from .cooling_table import ModernCoolingNodes, WARM_LAYOUT
from .state import PlasmaState


@dataclass(frozen=True)
class ModernCoolingTotal:
    """Total electron thermal loss (erg cm^-3 s^-1) and ne (cm^-3).

    Static coverage masks and atomic provenance remain attached. Dynamic
    masks and process-resolved outputs are deliberately omitted; use the
    six-process evaluator when those diagnostics are needed.
    """
    total_cooling: np.ndarray
    electron_density_cm3: np.ndarray
    missing_cel: np.ndarray
    partial_cel: np.ndarray
    missing_moment: np.ndarray
    total_override: np.ndarray
    source_sha256: object
    method: str
    layout: object
    backend: str = 'native'


def _snapshot(a):
    return np.frombuffer(a.tobytes(),dtype=a.dtype).reshape(a.shape)


class PreparedModernCoolingTable:
    """Owned native snapshot. Reuse across time steps; close explicitly.

    Caller verifies atomic provenance before preparing. Manufactured nodes
    are also supported; preparation is not a scientific certification.
    Python evaluation on one handle is serialized against close. C callers
    may evaluate concurrently using separate output buffers, before destroy.
    """
    def __init__(self,nodes,*,method='log_log',library=None):
        if not isinstance(nodes,ModernCoolingNodes) or nodes.layout!=WARM_LAYOUT:
            raise ValueError('require warm ModernCoolingNodes')
        # Revalidate immutable-array contracts, including static masks, before
        # the one-time native snapshot. Read-only NumPy flags alone do not
        # prevent the owner changing shape or re-enabling writes.
        nodes=ModernCoolingNodes(*(getattr(nodes,k) for k in ('temperature_K','coefficients','missing_cel','partial_cel','missing_moment','total_override','mao_used','gaunt_outside')),nodes.source_sha256)
        lib,args=_bind(nodes,method,library)
        try:
            lib.ct_rt_cooling_total_version.argtypes=[]
            lib.ct_rt_cooling_total_version.restype=ct.c_int
            if lib.ct_rt_cooling_total_version()!=1:raise RuntimeError('incompatible total cooling ABI')
            lib.ct_rt_cooling_prepare.argtypes=[_N,_D,_D,_U,_U,_D,_D,ct.c_int32,ct.POINTER(ct.c_void_p)]
            lib.ct_rt_cooling_prepare.restype=ct.c_int
            lib.ct_rt_cooling_destroy.argtypes=[ct.c_void_p];lib.ct_rt_cooling_destroy.restype=None
            lib.ct_rt_cooling_prepared_bytes.argtypes=[ct.c_void_p];lib.ct_rt_cooling_prepared_bytes.restype=ct.c_uint64
            lib.ct_rt_cooling_total.argtypes=[ct.c_void_p,_N,_D,_D,_D,_D,_DW,_DW,ct.c_int32]
            lib.ct_rt_cooling_total.restype=ct.c_int
        except AttributeError as exc:raise RuntimeError('total cooling unavailable; rebuild libctrt') from exc
        self._lock=threading.RLock();self._lib=lib
        self._layout=nodes.layout;self._method=method
        self._static=tuple(_snapshot(getattr(nodes,k)) for k in ('missing_cel','partial_cel','missing_moment','total_override'))
        self._source=MappingProxyType(dict(nodes.source_sha256))
        ptr=ct.c_void_p();rc=lib.ct_rt_cooling_prepare(*args,ct.byref(ptr))
        if rc or not ptr.value:raise ValueError(f'native cooling preparation rejected (code {rc})')
        self._ptr=ptr
        self._finalizer=weakref.finalize(self,lib.ct_rt_cooling_destroy,ptr)

    @property
    def closed(self):
        return not self._finalizer.alive

    @property
    def owned_native_bytes(self):
        """Native object and vector capacity bytes, excluding allocator overhead."""
        with self._lock:
            return 0 if self.closed else int(self._lib.ct_rt_cooling_prepared_bytes(self._ptr))

    def close(self):
        """Release native memory. Idempotent; subsequent evaluation raises."""
        with self._lock:self._finalizer()

    def __enter__(self):
        if self.closed:raise RuntimeError('prepared cooling table is closed')
        return self

    def __exit__(self,*exc):
        self.close()

    def __reduce_ex__(self,protocol):
        raise TypeError('native cooling handles cannot be copied or pickled')

    def evaluate(self,plasma,*,threads=1):
        """Evaluate exact process-interpolated total without process arrays."""
        if not isinstance(plasma,PlasmaState) or plasma.layout!=self._layout:
            raise ValueError('plasma and cooling layouts differ')
        if isinstance(threads,(bool,np.bool_)):raise ValueError('invalid threads')
        try:threads=operator.index(threads)
        except TypeError as exc:raise ValueError('invalid threads') from exc
        if not 1<=threads<=1024:raise ValueError('threads must be in 1..1024')
        t,h,a,f=plasma.temperature_K,plasma.hydrogen_density_cm3,plasma.abundance_per_H,plasma.fractions
        n=t.size
        if not n or t.shape!=(n,) or h.shape!=(n,) or a.shape!=(10,) or f.shape!=(n,112):raise ValueError('invalid plasma dimensions')
        with self._lock:
            if self.closed:raise RuntimeError('prepared cooling table is closed')
            ne=np.empty(n);total=np.empty(n)
            rc=self._lib.ct_rt_cooling_total(self._ptr,n,t,h,a,f,ne,total,threads)
            if rc:raise ValueError(f'native total cooling evaluation rejected (code {rc})')
        ne.setflags(write=False);total.setflags(write=False)
        return ModernCoolingTotal(total,ne,*self._static,self._source,self._method,self._layout)


def prepare_modern_cooling_total(nodes,*,method='log_log',library=None):
    """Prepare reusable exact native total-only cooling handle."""
    return PreparedModernCoolingTable(nodes,method=method,library=library)


def evaluate_modern_cooling_total(nodes,plasma,*,method='log_log',backend='native',threads=1,library=None):
    """Convenience one-shot native evaluation. For repeated calls prepare once."""
    if backend!='native':raise ValueError('total-only backend must be native')
    with prepare_modern_cooling_total(nodes,method=method,library=library) as table:
        return table.evaluate(plasma,threads=threads)
