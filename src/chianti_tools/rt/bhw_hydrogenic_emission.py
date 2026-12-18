"""Read-only hydrogenic Case A emissivity synthesis, component coverage explicit."""
from dataclasses import dataclass
import numpy as np
from .state import IonLayout
from .hydrogenic_data import require

LINES=(("Halpha",1,3,2),("Hbeta",1,4,2),("Hgamma",1,5,2),("Lya",1,2,1),
       ("HeII1640",2,3,2),("HeII4686",2,4,3))
COMPONENTS=("RR","impact")
# 0 unsupported, 1 externally benchmarked node, 2 finite model node,
# 5/6 sampled C7 interpolation, 7/8 C8 additional finite model node/interp.
def extra_eval(row,t):
    t=np.asarray(t,float);x=np.asarray(row["T_K"]);v=np.asarray(row["coefficient"]);ok=np.asarray(row["intervals"],bool)
    out=np.full(t.shape,np.nan);s=np.zeros(t.shape,np.uint8)
    j=np.searchsorted(x,t);safe=np.minimum(j,len(x)-1)
    q=(j<len(x))&np.isfinite(t)&(x[safe]==t)
    out[q]=v[safe[q]];s[q]=7
    lo=np.clip(j-1,0,len(x)-2)
    q=~q&np.isfinite(t)&(j>0)&(j<len(x))&ok[lo]
    i=lo[q];w=np.log(t[q]/x[i])/np.log(x[i+1]/x[i])
    out[q]=np.exp((1-w)*np.log(v[i])+w*np.log(v[i+1]));s[q]=8
    return out,s

def synthesize(t,nh,ne,fractions,volume,layout,abundance,table,extension=None,*,allow_finite_model=False):
    """Return emissivity [cell,line,component] and provenance statuses.
    All supplied cells have frozen populations; unsupported coefficients stay NaN.
    No density extrapolation of SH95 tables: finite low-density model only;
    external label means reference at ne=100, not a density-dependent model.
    """
    t,nh,ne,vol=map(lambda a:np.asarray(a,float),(t,nh,ne,volume))
    f=np.asarray(fractions,float);ab=np.asarray(abundance,float)
    n=len(t)
    require(t.shape==nh.shape==ne.shape==vol.shape==(n,) and f.shape==(n,layout.nstages),"population shape")
    require(ab.shape==(len(layout.atomic_numbers),) and ab[0]==1 and np.all(ab>0) and np.isfinite(ab).all(),"abundance")
    require(all(np.isfinite(a).all() for a in (t,nh,ne,vol,f)) and np.all(t>0) and np.all(nh>0) and np.all(ne>=0) and np.all(vol>0) and np.all(f>=0),"state")
    for i,j in zip(layout.offsets[:-1],layout.offsets[1:]):require(np.allclose(f[:,i:j].sum(1),1,atol=2e-10,rtol=0),"fractions")
    value=np.full((n,len(LINES),2),np.nan);status=np.zeros(value.shape,np.uint8)
    for k,(_,z,u,l) in enumerate(LINES):
        for j,proc in enumerate(COMPONENTS):
            key=f"Z{z}/A/{proc}/{u}-{l}"
            q,s=table.evaluate(key,t,interpolate=True)
            if allow_finite_model and extension and key in extension and proc=="RR":
                ee,ss=extra_eval(extension[key],t)
                use=(s==0)&(ss>0);q[use]=ee[use];s[use]=ss[use]
            permitted=np.isin(s,[1,5,2,6,7,8] if allow_finite_model else [1,5])
            # Reference density 100 cm^-3 is not a density-dependent solution.
            # Only the scoped spontaneous low-density regime ne<=100 is used.
            permitted &= ne<=100.
            # For He II the recombining parent is He III, never He II.
            parent=nh*ab[layout.atomic_numbers.index(z)]*f[:,layout.stage_index(z,z if proc=="RR" else z-1)]
            value[permitted,k,j]=ne[permitted]*parent[permitted]*q[permitted]
            status[permitted,k,j]=s[permitted]
    require(np.array_equal(np.isfinite(value),status>0) and np.all(value[status>0]>=0),"emissivity domain")
    return value,status

def accumulate(ids,volume,value,status,power,known_volume,known_count):
    """Add supported component only; callers retain coverage independently."""
    require(value.shape==status.shape and len(ids)==len(volume)==len(value),"aggregation shape")
    for k in range(value.shape[1]):
        for j in range(value.shape[2]):
            q=status[:,k,j]>0
            np.add.at(power[:,k,j],ids[q],value[q,k,j]*volume[q])
            np.add.at(known_volume[:,k,j],ids[q],volume[q])
            np.add.at(known_count[:,k,j],ids[q],1)

def project(power,known_volume,edges):
    """Intrinsic isotropic surface brightness and geometric coverage, no RT."""
    n=power.shape[0];require(power.shape[:3]==(n,n,n) and known_volume.shape==power.shape,"cube")
    width=[np.diff(e) for e in edges]
    result={}
    for axis,los in enumerate("xyz"):
        h,v=[i for i in range(3) if i!=axis]
        area=width[h][:,None]*width[v][None,:]
        pv=power.sum(axis=axis);kv=known_volume.sum(axis=axis)
        shape=area.shape+(1,)*(pv.ndim-2);a=area.reshape(shape)
        intensity=np.where(kv>0,pv/(4*np.pi*a),np.nan)
        result[los]=(intensity,kv/(a*width[axis].sum()),pv)
    return result
