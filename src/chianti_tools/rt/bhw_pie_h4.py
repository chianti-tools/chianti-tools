"""Opt-in native whole-cell feedback kernel; old solver remains unchanged."""
import ctypes as ct
import numpy as np
from .native import _load,_N,_I,_D,_DW,_IW
from .spectral import _threads
from .state import PlasmaState
from .bhw_pie import PopulationResult,require

def solve_batch_h4(table,t,nh,abund,dilution,rad,cx,*,threads=1,library=None,
                   schedule='static',grain=16,maxiter=100):
    if library is None: raise ValueError('explicit H4 library required')
    lay=table.layout; ns=lay.nstages
    def arr(v,shape):
        a=np.ascontiguousarray(v,dtype=np.float64)
        require(a.shape==shape and np.isfinite(a).all() and np.all(a>=0),'invalid H4 input')
        return a
    t=np.asarray(t,float);n=len(t)
    require(1<=n<=8192 and lay==rad.layout and t.ndim==1,'H4 batch/layout')
    t=arr(t,(n,));nh=arr(nh,(n,));d=arr(dilution,(n,))
    a=arr(abund,(len(lay.atomic_numbers),))
    require(np.all(t>0)&np.all(nh>0)&np.all(d>0) and a[0]==1,'positive hydro state')
    c,r=table.evaluate_balance(t);c=arr(c,(n,ns));r=arr(r,(n,ns))
    g,j=rad.rates(d);g=arr(g,(n,ns));j=arr(j,(n,len(rad.jumps)))
    lo=np.array([lay.stage_index(z,q) for z,q,u in rad.jumps],np.int32)
    hi=np.array([lay.stage_index(z,u) for z,q,u in rad.jumps],np.int32)
    require(len(set(rad.jumps))==len(rad.jumps) and all(u>=q+2 for z,q,u in rad.jumps),'jump layout')
    keys=();outside=invalid=0
    if cx is not None:
        keys,k,_,di=cx.evaluate(lay,t,outside='zero',invalid='zero',return_diagnostics=True)
        outside=int(np.count_nonzero(~di['within_fit_range']));invalid=int(np.count_nonzero(di['invalid_fit']))
    else:k=np.empty((n,0))
    k=arr(k,(n,len(keys)))
    rec=np.array([lay.stage_index(zr,qr) for zr,qr,zi,qi in keys],np.int32)
    ion=np.array([lay.stage_index(zi,qi) for zr,qr,zi,qi in keys],np.int32)
    dep=rad.deposition;x=arr(dep.ionized_fraction,(len(dep.ionized_fraction),))
    require(dep.ionized_outside=='clip' and 2<=len(x)<=64 and np.all(np.diff(x)>0) and x[-1]<1,'H4 FS10 policy')
    ch=arr(rad.channels,(len(x),ns,3))
    require(schedule in ('static','dynamic','guided') and 1<=grain<=8192 and 1<=maxiter<=100,'H4 controls')
    f=np.empty((n,ns));ne=np.empty(n);res=np.empty(n);err=np.empty(n);re=np.empty(n)
    steps=np.empty(n,np.int32);status=np.empty(n,np.int32)
    lib,_=_load(library);lib.ct_rt_bhw_h4_version.restype=ct.c_int
    require(lib.ct_rt_bhw_h4_version()==1,'H4 ABI')
    fn=lib.ct_rt_bhw_h4;fn.restype=ct.c_int
    fn.argtypes=[_N,_N,_N,_I,_D,_D,_D,_D,_D,_D,_N,_I,_I,_D,_N,_I,_I,_D,
                 _N,_D,_D,ct.c_double,_DW,_DW,_DW,_DW,_DW,_IW,_IW,
                 ct.c_int32,ct.c_int32,ct.c_int32,ct.c_int32]
    rc=fn(n,len(a),ns,np.array(lay.atomic_numbers,np.int32),a,nh,c,r,d,g,len(lo),lo,hi,j,
          len(rec),rec,ion,k,len(x),x,ch,dep.reference_helium_per_H,
          f,ne,res,err,re,steps,status,maxiter,_threads(threads),('static','dynamic','guided').index(schedule),grain)
    require(rc==0,f'H4 native rejected: {rc}')
    failed=np.flatnonzero(status)
    require(not len(failed),f'H4 cell failure: {[(int(i),int(status[i])) for i in failed[:8]]}')
    state=PlasmaState(lay,t,nh,a,f,temperature_origin='hydro')
    require(np.all(np.isfinite(ne)&(ne>0)) and np.all(np.isfinite(res)&(res<=1e-9)) and
            np.all(np.isfinite(re)&(re<=1e-9)) and np.all(np.isfinite(err)&(err<=2e-10)),'H4 numerical closure')
    # Independently check returned charge and unchanged input T.
    pred=nh*np.sum(f*np.concatenate([a[i]*np.arange(z+1) for i,z in enumerate(lay.atomic_numbers)]),axis=1)
    require(np.all(np.abs(pred-ne)/np.maximum(pred,ne)<=2e-10) and np.array_equal(state.temperature_K,t),'H4 charge/T')
    return PopulationResult(f,ne,res,err,re,steps,rad.missing_fraction(state),outside,invalid)
