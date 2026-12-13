"""Fixed-temperature low-density combined equilibrium (M12.4 candidate).

All rates are supplied explicitly. Charge q is the ionic charge, not the
number of bound electrons. No hidden ionization seed, clipping, missing-rate
fallback, thermal balance, or inferred secondary energy prescription.
The native solver supports adjacent downward transitions and arbitrary upward
jumps within one element. A jump is a transition rate, not an extra absorption.
"""
from __future__ import annotations
from dataclasses import dataclass
import ctypes as ct
import numpy as np
from .state import IonLayout, PlasmaState, _array, _integer
from .native import _load, _N, _I, _D, _DW, _IW
from .spectral import _threads


@dataclass(frozen=True)
class EquilibriumResult:
    """Chunk-local fixed-temperature solution and numerical diagnostics."""
    state: PlasmaState
    electron_density_cm3: np.ndarray
    relative_charge_error: np.ndarray
    iterations: np.ndarray
    model: str
    stationarity_residual: np.ndarray | None = None


def solve_equilibrium(layout, temperature_K, hydrogen_density_cm3, abundance_per_H,
                      collisional_cm3_s, recombination_cm3_s, *,
                      photoionization_s, upward_jumps=(), jump_rates_s=None,
                      tolerance=1e-11, temperature_origin='hydro', threads=1,
                      library=None, charge_exchange_reactions=(),
                      charge_exchange_cm3_s=None, cx_damping=0.2, cx_maxiter=2000,
                      secondary_ionization_s=None):
    """Solve supplied-rate CIE+PIE at fixed T and nH with charge neutrality.

    Rates are (cell,stage) or (stage,) arrays in packed charge order. C[q]
    is q->q+1 (cm3/s), alpha[q] q->q-1 (cm3/s), and photo[q] is an
    adjacent transition (s^-1), NOT automatically a total absorption event.
    Bare C/photo and neutral alpha must be zero; positive alpha is required
    for every charged stage. ``upward_jumps`` is a sequence of (Z,q_from,q_to)
    with q_to >= q_from+2. ``jump_rates_s`` contains their additional
    transition frequencies, shape (cell,njump) or (njump,). A caller must
    subtract multi-electron branches from the adjacent photo rate. The
    solver does not infer branches from a primary energy moment. Optional CX
    reactions (Z_rec,q_rec,Z_ion,q_ion) use supplied two-body coefficients;
    optional secondary frequencies are externally supplied, not inferred.

    Dark cells use the positive-electron collisional branch (or its neutral
    limit), not the mathematically degenerate fully neutral zero-electron
    solution. Unsupported states, vacuum, negative/invalid rates and failed
    roots raise; mask vacuum externally. No runtime ChiantiPy dependency.
    """
    if not isinstance(layout,IonLayout): raise TypeError('layout must be IonLayout')
    t=_array(temperature_K,1,'temperature_K'); nh=_array(hydrogen_density_cm3,1,'hydrogen_density_cm3')
    a=_array(abundance_per_H,1,'abundance_per_H'); nc=t.size; ns=layout.nstages
    if nh.shape!=t.shape or a.shape!=(len(layout.atomic_numbers),) or np.any(t<=0) or np.any(nh<=0) or np.any(a<0) or a[0]!=1:
        raise ValueError('require positive T,nH, matching abundance array with H=1; mask vacuum separately')
    def packed(values,n,name):
        v=np.asarray(values,dtype=float)
        if v.shape==(n,): v=np.broadcast_to(v,(nc,n))
        if v.shape!=(nc,n) or np.any(~np.isfinite(v)) or np.any(v<0): raise ValueError(f'invalid {name} shape or values')
        return np.ascontiguousarray(v)
    c=packed(collisional_cm3_s,ns,'collisional coefficients'); r=packed(recombination_cm3_s,ns,'recombination coefficients'); g=packed(photoionization_s,ns,'adjacent photo rates')
    if secondary_ionization_s is not None:
        g=g+packed(secondary_ionization_s,ns,"supplied secondary ionization frequencies")
    lo=[]; hi=[]; seen=set()
    for Z,q,u in upward_jumps:
        Z,q,u=map(_integer,(Z,q,u))
        if (Z,q,u) in seen or not 0<=q<u-1<Z: raise ValueError('invalid or duplicate upward jump')
        seen.add((Z,q,u));lo.append(layout.stage_index(Z,q));hi.append(layout.stage_index(Z,u))
    nj=len(lo)
    if nj and jump_rates_s is None: raise ValueError('explicit jump rates required')
    if not nj and jump_rates_s is not None: raise ValueError('jump rates supplied without jump channels')
    j=packed(jump_rates_s,nj,'jump frequencies') if nj else np.empty((nc,0))
    lo=np.asarray(lo,dtype=np.int32);hi=np.asarray(hi,dtype=np.int32)
    f=np.empty((nc,ns));ne=np.empty(nc);err=np.empty(nc);it=np.empty(nc,np.int32);status=np.empty(nc,np.int32)
    lib,_=_load(library)
    try:
        lib.ct_rt_equilibrium_version.argtypes=[];lib.ct_rt_equilibrium_version.restype=ct.c_int
        if lib.ct_rt_equilibrium_version()!=1: raise RuntimeError('incompatible equilibrium extension')
        fun=lib.ct_rt_equilibrium
    except AttributeError as exc: raise RuntimeError('rebuild libctrt: make rt OPENMP=1') from exc
    common=(nc,len(a),ns,np.asarray(layout.atomic_numbers,dtype=np.int32),a,nh,c,r,g,nj,lo,hi,j)
    prefix=[_N,_N,_N,_I,_D,_D,_D,_D,_D,_N,_I,_I,_D]
    suffix=[_DW,_DW,_DW,_IW,_IW,ct.c_int32]
    rec=[];ion=[];seen=set()
    for zr,qr,zi,qi in charge_exchange_reactions:
        zr,qr,zi,qi=map(_integer,(zr,qr,zi,qi))
        key=(zr,qr,zi,qi)
        if key in seen or zr==zi or not 0<qr<=zr or not 0<=qi<zi:
            raise ValueError('invalid or duplicate charge-exchange reaction')
        seen.add(key);rec.append(layout.stage_index(zr,qr));ion.append(layout.stage_index(zi,qi))
    nr=len(rec)
    if nr:
        cx=packed(charge_exchange_cm3_s,nr,'charge exchange coefficients')
        if not 0<cx_damping<=1 or not 1<=_integer(cx_maxiter)<=100000: raise ValueError('invalid CX iteration controls')
        fun=lib.ct_rt_cx_equilibrium
        fun.argtypes=prefix+[_N,_I,_I,_D,ct.c_double,ct.c_double,ct.c_int32]+suffix
        fun.restype=ct.c_int
        rc=fun(*common,nr,np.asarray(rec,np.int32),np.asarray(ion,np.int32),cx,float(tolerance),float(cx_damping),cx_maxiter,f,ne,err,it,status,_threads(threads))
    else:
        if charge_exchange_cm3_s is not None: raise ValueError('CX coefficients without reactions')
        fun.argtypes=prefix+[ct.c_double]+suffix;fun.restype=ct.c_int
        rc=fun(*common,float(tolerance),f,ne,err,it,status,_threads(threads))
    if rc: raise ValueError(f'native equilibrium call rejected (code {rc})')
    failed=np.flatnonzero(status)
    if failed.size: raise ValueError(f'equilibrium failed at cell {failed[0]} (status {status[failed[0]]})')
    # Independently verify charge in the returned, representable fractions.
    charge=np.concatenate([a[i]*np.arange(z+1,dtype=float) for i,z in enumerate(layout.atomic_numbers)])
    predicted=nh*np.sum(f*charge,axis=1)
    error=np.divide(np.abs(predicted-ne),np.maximum(predicted,ne),out=np.zeros_like(ne),where=np.maximum(predicted,ne)>0)
    if not np.isfinite(error).all() or np.any(error>max(20*tolerance,5e-13)):
        raise ValueError('charge neutrality cannot be represented in returned fractions')
    stationarity=err.copy() if nr else None
    if nr: err=error
    else: err=np.maximum(err,error)
    if stationarity is not None: stationarity.setflags(write=False)
    for ar in (ne,err,it): ar.setflags(write=False)
    state=PlasmaState(layout,t,nh,a,f,temperature_origin=temperature_origin)
    model='adjacent'+('_plus_supplied_upward_jumps' if nj else '')+('_plus_CX' if nr else '')+('_plus_supplied_secondary' if secondary_ionization_s is not None else '')
    return EquilibriumResult(state,ne,err,it,model,stationarity)


def equilibrium_from_radiation(table, temperature_K, hydrogen_density_cm3,
                               abundance_per_H, kernels, field, *,
                               assume_single_ionization=False, threads=1,
                               library=None):
    """Opt-in single-ionization approximation with accepted M12.3 kernels.

    This maps *every* absorption to one additional charge. It is not a
    qualified inner-shell/Auger model. Supply explicit jump-resolved rates
    to solve_equilibrium for multi-electron ionization instead.
    """
    if assume_single_ionization is not True:
        raise ValueError('explicitly opt in to single ionization; absorption is not charge branching')
    if table.layout!=kernels.layout: raise ValueError('rate-table and spectral layout mismatch')
    c,recomb=table.evaluate_balance(temperature_K)
    g,_=kernels.rates(field,threads=threads,library=library)
    return solve_equilibrium(table.layout,temperature_K,hydrogen_density_cm3,
        abundance_per_H,c,recomb,photoionization_s=g,threads=threads,library=library)
