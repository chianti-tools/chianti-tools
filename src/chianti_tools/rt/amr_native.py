"""M12.10.7 opt-in aligned dyadic direct-ray acceleration.

Full cubical lattice <=64 per axis, source/targets on or inside box;
no arbitrary native AMR, vacuum holes, spectral approximations or opacity
pruning. The physical leaves are not refined to the locator resolution.
MPI callers own target rows; the compact locator and ionic state replicate.
"""
from dataclasses import dataclass
import ctypes as ct
import hashlib, json, os, operator, tempfile, zipfile
from pathlib import Path
import numpy as np
from .native import _load
from .bhw_adaptive_shielding import row_locator
from .bhw_coarsen import flatten

SCHEMA="m12107-aligned-rays-v1"
D=np.ctypeslib.ndpointer(dtype=np.float64,flags=("C_CONTIGUOUS","ALIGNED"))
I=np.ctypeslib.ndpointer(dtype=np.int64,flags=("C_CONTIGUOUS","ALIGNED"))
J=np.ctypeslib.ndpointer(dtype=np.int32,flags=("C_CONTIGUOUS","ALIGNED"))
N=ct.c_int64
T=ct.c_int

def _lib(library):
    l,_=_load(library)
    try:
        l.ct_rt_amr_version.argtypes=[];l.ct_rt_amr_version.restype=T
        if l.ct_rt_amr_version()!=1:raise RuntimeError("incompatible aligned ray ABI")
        funcs={
            'threads':[T],
            'count':[T,N,N,J,D,D,D,D,I,T],
            'fill':[T,N,N,J,D,D,D,D,I,N,J,D,T],
            'columns':[N,N,N,N,I,J,D,D,D,T],
            'tau':[N,N,N,N,N,I,I,J,D,D,D,T],
        }
        for k,args in funcs.items():
            f=getattr(l,'ct_rt_amr_'+k);f.argtypes=args;f.restype=T
    except AttributeError as e:raise RuntimeError("build rt-radial with M12.10.7 sources") from e
    return l

def _int(x,lo,hi,name):
    if isinstance(x,(bool,np.bool_)):raise ValueError(name)
    try:x=operator.index(x)
    except TypeError as e:raise ValueError(name) from e
    if not lo<=x<=hi:raise ValueError(name)
    return x

def _double(x,nd,name,nonnegative=False):
    a=np.asarray(x,np.float64,order='C')
    if a.ndim!=nd or not np.isfinite(a).all() or (nonnegative and np.any(a<0)):
        raise ValueError(name)
    return a

def _hash(*arrays):
    h=hashlib.sha256(SCHEMA.encode())
    for a in arrays:
        a=np.ascontiguousarray(a)
        h.update(str((a.dtype.str,a.shape)).encode());h.update(a.tobytes())
    return h.hexdigest()

def _ro(a):
    a=np.array(a,copy=True,order='C');a.setflags(write=False);return a

def _check(rc,what):
    if rc:raise ValueError(f"native {what} failed ({rc})")

def actual_threads(threads,library=None):
    return int(_lib(library).ct_rt_amr_threads(_int(threads,1,1024,"threads")))

def locator_for_mesh(mesh):
    """Exact complete dyadic cubical root, row order as in the leaf mesh."""
    if mesh.coverage_fraction!=1 or not mesh.nleaf or not np.all(mesh.root_shape==mesh.root_shape[0]):
        raise ValueError("native aligned rays require complete cubical root")
    base=int(mesh.root_shape[0]);n=base<<int(mesh.levels.max())
    if n>64 or n&(n-1):raise ValueError("native locator limited to dyadic side <=64")
    side=base*(1<<mesh.levels);ids=np.empty(mesh.nleaf,np.int64)
    for s in np.unique(side):
        use=side==s;ids[use]=flatten(mesh.indices[use],int(s))
    return row_locator(side,ids,n)

@dataclass(frozen=True,eq=False)
class RayCache:
    key:str
    nleaf:int
    offsets:np.ndarray
    rows:np.ndarray
    lengths_cm:np.ndarray
    max_length_error:float
    @property
    def nrays(self):return len(self.offsets)-1
    @property
    def nbytes(self):return self.offsets.nbytes+self.rows.nbytes+self.lengths_cm.nbytes
    @property
    def segments(self):return len(self.rows)
    def save(self,path):
        """Atomic commit; all payload bytes covered by a digest."""
        path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
        fd,tmp=tempfile.mkstemp(prefix=path.name+'.',suffix='.tmp',dir=path.parent)
        try:
            with os.fdopen(fd,'wb') as out:
                np.savez(out,key=self.key,offsets=self.offsets,rows=self.rows,lengths=self.lengths_cm,
                         sha256=_hash(self.offsets,self.rows,self.lengths_cm))
                out.flush();os.fsync(out.fileno())
            os.replace(tmp,path)
        finally:
            if os.path.exists(tmp):os.unlink(tmp)

def _geometry(locator,left,right,origin,targets,nleaf):
    x=np.asarray(locator)
    if x.ndim!=3 or len(set(x.shape))!=1 or not 1<=x.shape[0]<=64 or x.shape[0]&(x.shape[0]-1) or x.dtype.kind not in 'iu':
        raise ValueError("aligned locator")
    nleaf=_int(nleaf,1,2**31-1,"nleaf")
    if x.min()<0 or x.max()>=nleaf:raise ValueError("locator ownership")
    loc=np.asarray(x,dtype=np.int32,order='C')
    lo,hi,o=[_double(y,1,'box') for y in (left,right,origin)]
    pts=_double(targets,2,'targets')
    if any(y.shape!=(3,) for y in (lo,hi,o)) or pts.shape[1]!=3 or np.any(hi<=lo) or np.any(o<lo) or np.any(o>hi) or np.any(pts<lo) or np.any(pts>hi):
        raise ValueError("invalid interior ray geometry")
    return loc,lo,hi,o,pts,nleaf

def _validated(key,nleaf,off,rows,ds,points,origin,cap,maxseg):
    if off.dtype!=np.int64 or rows.dtype!=np.int32 or ds.dtype!=np.float64 or off.shape!=(len(points)+1,) or rows.ndim!=1 or ds.shape!=rows.shape or off[0]!=0 or off[-1]!=len(rows):
        raise ValueError("cache array identity")
    if (len(rows)>maxseg or off.nbytes+rows.nbytes+ds.nbytes>cap or np.any(off[1:]<=off[:-1]) or
        np.any(rows<0) or np.any(rows>=nleaf) or not np.all(np.isfinite(ds)&(ds>0))):
        raise ValueError("cache geometry or budget")
    if len(points):
        length=np.linalg.norm(points-origin,axis=1)
        if np.any(length<=0):raise ValueError("zero ray")
        err=float(np.max(np.abs(np.add.reduceat(ds,off[:-1])/length-1)))
        if not np.isfinite(err) or err>2e-12:raise ValueError("cache ray closure")
    else:err=0.
    return RayCache(key,nleaf,_ro(off),_ro(rows),_ro(ds),err)

def build_ray_cache(locator,left,right,origin,targets,nleaf,*,threads=1,library=None,
                    cache_dir=None,max_cache_bytes=256*1024**2,max_segments=5_000_000):
    """Create/reuse exact CSR geometry. Cache key includes all target positions,
    ordering, locator row IDs, physical edges and source, independent of state.
    Corrupt/stale entries fail closed. Budget includes CSR, not input or copies.
    """
    threads=_int(threads,1,1024,"threads");cap=_int(max_cache_bytes,8,2**63-1,"cache budget")
    maxseg=_int(max_segments,0,2**63-1,"segment budget")
    loc,lo,hi,o,pts,nleaf=_geometry(locator,left,right,origin,targets,nleaf)
    key=_hash(loc,lo,hi,o,pts,np.array(nleaf,np.int64))
    path=None if cache_dir is None else Path(cache_dir)/(key+'.npz')
    if path is not None and path.exists():
        if path.stat().st_size>cap+8192:raise ValueError("cache file budget")
        with zipfile.ZipFile(path) as f:
            if any(i.compress_type!=zipfile.ZIP_STORED for i in f.infolist()) or sum(i.file_size for i in f.infolist())>cap+8192:
                raise ValueError("unexpected cache encoding")
        with np.load(path,allow_pickle=False) as z:
            off,rows,ds=z['offsets'],z['rows'],z['lengths']
            if str(z['key'])!=key or str(z['sha256'])!=_hash(off,rows,ds):raise ValueError("geometry cache checksum")
        return _validated(key,nleaf,off,rows,ds,pts,o,cap,maxseg)
    if 8*(len(pts)+1)>cap:raise ValueError("cache offset budget")
    lib=_lib(library);counts=np.empty(len(pts),np.int64)
    _check(lib.ct_rt_amr_count(len(loc),nleaf,len(pts),loc,lo,hi,o,pts,counts,threads),"ray count")
    off=np.r_[np.int64(0),np.cumsum(counts,dtype=np.int64)]
    total=int(off[-1])
    if total>maxseg or off.nbytes+12*total>cap:raise ValueError("ray cache budget")
    rows=np.empty(total,np.int32);ds=np.empty(total,np.float64)
    _check(lib.ct_rt_amr_fill(len(loc),nleaf,len(pts),loc,lo,hi,o,pts,off,total,rows,ds,threads),"ray fill")
    c=_validated(key,nleaf,off,rows,ds,pts,o,cap,maxseg)
    if path is not None:c.save(path)
    return c

@dataclass(frozen=True,eq=False)
class SparseOpacity:
    """Lossless nonzero runs along each ion's frequency row."""
    nion:int
    ngroup:int
    ion_offsets:np.ndarray
    run_offsets:np.ndarray
    starts:np.ndarray
    values:np.ndarray
    @classmethod
    def from_dense(cls,sigma):
        x=_double(sigma,2,"opacity",True)
        if min(x.shape)<1 or x.shape[1]>2**31-1:raise ValueError("opacity shape")
        ion=[0];run=[0];starts=[];values=[]
        for row in x:
            flags=np.r_[False,row!=0,False]
            a=np.flatnonzero(~flags[:-1]&flags[1:]);b=np.flatnonzero(flags[:-1]&~flags[1:])
            for i,j in zip(a,b):
                starts.append(i);values.append(row[i:j]);run.append(run[-1]+j-i)
            ion.append(len(starts))
        return cls(*x.shape,_ro(np.array(ion,np.int64)),_ro(np.array(run,np.int64)),
                   _ro(np.array(starts,np.int32)),_ro(np.concatenate(values) if values else np.empty(0)))
    @property
    def nbytes(self):return sum(x.nbytes for x in (self.ion_offsets,self.run_offsets,self.starts,self.values))
    @property
    def dense_bytes(self):return 8*self.nion*self.ngroup

def iter_transport(cache,density,opacity,*,threads=1,library=None,batch_size=256,max_batch_bytes=64*1024**2):
    """Yield bounded (local slice, ionic columns, group tau) arrays.
    No rank-wide spectral arrays allocated. Output buffer cost = 8*(ni+ng)
    per ray, plus offsets. Density and opacity shared across local batches.
    """
    if not isinstance(cache,RayCache) or not isinstance(opacity,SparseOpacity):raise TypeError("cache and sparse opacity")
    threads=_int(threads,1,1024,"threads");batch=_int(batch_size,1,2**31-1,"batch size")
    budget=_int(max_batch_bytes,1,2**63-1,"batch budget")
    # Public dataclasses can be instantiated directly: validate all buffer
    # extents before entering the pointer ABI, not just constructor paths.
    if (cache.offsets.ndim!=1 or not len(cache.offsets) or cache.rows.ndim!=1 or
        cache.lengths_cm.shape!=cache.rows.shape or cache.offsets[0]!=0 or cache.offsets[-1]!=len(cache.rows) or
        np.any(np.diff(cache.offsets)<=0) or cache.nleaf<1):
        raise ValueError("invalid ray cache extents")
    if (opacity.nion<1 or opacity.ngroup<1 or opacity.ion_offsets.shape!=(opacity.nion+1,) or
        opacity.starts.ndim!=1 or opacity.run_offsets.shape!=(len(opacity.starts)+1,) or
        opacity.values.ndim!=1 or not np.all(np.isfinite(opacity.values)&(opacity.values>0))):
        raise ValueError("invalid sparse opacity extents")
    d=_double(density,2,"ionic density",True)
    if d.shape!=(cache.nleaf,opacity.nion):raise ValueError("density/cache/opacity shape")
    bytes_per=8*(opacity.nion+opacity.ngroup+1)
    batch=min(batch,(budget-8)//bytes_per)
    if batch<1:raise ValueError("spectral batch budget")
    lib=_lib(library)
    for first in range(0,cache.nrays,batch):
        last=min(first+batch,cache.nrays);nr=last-first
        a,b=map(int,cache.offsets[[first,last]])
        off=cache.offsets[first:last+1]-a
        col=np.empty((nr,opacity.nion));tau=np.empty((nr,opacity.ngroup))
        _check(lib.ct_rt_amr_columns(nr,cache.nleaf,opacity.nion,b-a,off,cache.rows[a:b],cache.lengths_cm[a:b],d,col,threads),"column")
        _check(lib.ct_rt_amr_tau(nr,opacity.nion,opacity.ngroup,len(opacity.starts),len(opacity.values),opacity.ion_offsets,opacity.run_offsets,opacity.starts,opacity.values,col,tau,threads),"sparse optical depth")
        yield slice(first,last),col,tau
