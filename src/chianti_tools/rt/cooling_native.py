"""Native fused warm cooling. Guard cutoffs encode the qualified NumPy
binary64 policy predicate exactly, including the rounded Gaunt boundary.
The C ABI consumes these data; it does not depend on Python at runtime.
"""
import ctypes as ct
import operator
import numpy as np
from .native import _load, _D, _DW, _N
from .cooling_interpolation import METHODS, _policy_at, _transition_boundary, _MAX_GUARD_GAP

_U = np.ctypeslib.ndpointer(dtype=np.uint8, flags=('C_CONTIGUOUS','ALIGNED'))
_P = ct.POINTER(ct.c_uint8)


def _cutoffs(nodes, kind):
    t=nodes.temperature_K; m=getattr(nodes,kind)
    out=np.full((len(t)-1,112),np.nan)
    for i,j in np.argwhere(m[1:]!=m[:-1]):
        left,right=t[i],t[i+1]
        try:
            _transition_boundary(kind,j,left,right)
        except ValueError:
            continue
        if ((right-left)/left>_MAX_GUARD_GAP or
            _policy_at(kind,j,left)!=m[i,j] or _policy_at(kind,j,right)!=m[i+1,j]):
            continue
        # Positive binary64 values have monotonically ordered uint64 bits.
        lo=int(left.view(np.uint64)); hi=int(right.view(np.uint64))
        while hi-lo>1:
            mid=(hi+lo)//2; x=np.uint64(mid).view(np.float64)
            if _policy_at(kind,j,x)==m[i,j]: lo=mid
            else: hi=mid
        out[i,j]=np.uint64(hi).view(np.float64)
    return out


def _bind(nodes,method,library):
    from .cooling_table import ModernCoolingNodes
    if not isinstance(nodes,ModernCoolingNodes): raise TypeError('expected ModernCoolingNodes')
    if method not in METHODS: raise ValueError('unknown interpolation method')
    t=nodes.temperature_K; c=nodes.coefficients; m=nodes.mao_used; g=nodes.gaunt_outside
    if (t.ndim!=1 or len(t)<2 or c.shape!=(len(t),112,6) or m.shape!=(len(t),112) or g.shape!=m.shape or m.dtype!=np.bool_ or g.dtype!=np.bool_):
        raise ValueError('invalid native table dimensions')
    lib,_=_load(library)
    try:
        lib.ct_rt_cooling_version.argtypes=[];lib.ct_rt_cooling_version.restype=ct.c_int
        if lib.ct_rt_cooling_version()!=1: raise RuntimeError('incompatible native cooling ABI')
        common=[_N,_D,_D,_U,_U,_D,_D,ct.c_int32]
        lib.ct_rt_cooling_evaluate.argtypes=common+[_N,_D,_D,_D,_D,_DW,_DW,_DW,_P,_P,ct.c_int32]
        lib.ct_rt_cooling_evaluate.restype=ct.c_int
        lib.ct_rt_cooling_coefficients.argtypes=common+[ct.c_double,_DW,_P,_P]
        lib.ct_rt_cooling_coefficients.restype=ct.c_int
    except AttributeError as exc: raise RuntimeError('native cooling unavailable; rebuild libctrt') from exc
    return lib,(len(t),t,c,m.view(np.uint8),g.view(np.uint8),_cutoffs(nodes,'mao_used'),_cutoffs(nodes,'gaunt_outside'),METHODS.index(method))


def native_modern_cooling_coefficients(nodes,temperature_K,*,method='log_log',library=None):
    """Diagnostic single-temperature native coefficients and dynamic masks."""
    lib,args=_bind(nodes,method,library)
    c=np.empty((112,6));m=np.empty(112,bool);g=np.empty(112,bool)
    rc=lib.ct_rt_cooling_coefficients(*args,float(temperature_K),c,m.ctypes.data_as(_P),g.ctypes.data_as(_P))
    if rc: raise ValueError(f'native cooling coefficients rejected (code {rc})')
    for x in (c,m,g): x.setflags(write=False)
    return c,m,g


def _evaluate_native(nodes,plasma,method,chunk_size,return_dynamic_masks,threads,library):
    from .cooling_evaluation import ModernCoolingEvaluation
    if isinstance(threads,(bool,np.bool_)): raise ValueError('invalid threads')
    try: threads=operator.index(threads)
    except TypeError as exc: raise ValueError('invalid threads') from exc
    if not 1<=threads<=1024: raise ValueError('threads must be in 1..1024')
    lib,args=_bind(nodes,method,library)
    t=plasma.temperature_K; h=plasma.hydrogen_density_cm3; a=plasma.abundance_per_H; f=plasma.fractions;n=t.size
    ne=np.empty(n);p=np.empty((n,6));total=np.empty(n)
    m=np.empty((n,112),bool) if return_dynamic_masks else None;g=np.empty_like(m) if m is not None else None
    rc=lib.ct_rt_cooling_evaluate(*args,n,t,h,a,f,ne,p,total,m.ctypes.data_as(_P) if m is not None else None,g.ctypes.data_as(_P) if g is not None else None,threads)
    if rc: raise ValueError(f'native cooling evaluation rejected (code {rc})')
    for x in (ne,p,total,m,g):
        if x is not None:x.setflags(write=False)
    return ModernCoolingEvaluation(total,p,ne,nodes.missing_cel,nodes.partial_cel,nodes.missing_moment,nodes.total_override,m,g,nodes.source_sha256,method,nodes.layout,nodes.processes,chunk_size,'native')
