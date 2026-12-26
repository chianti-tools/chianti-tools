"""M12.10.7a opt-in prepared CPU kernels, no change to scientific inputs.

Prepared buffers are private snapshots (geometry, kernels, source).
Mutable density and batch outputs remain caller/rank-owned. The returned
views from FusedTransport.batch are valid until its next call; copy to retain.
No implicit global spectra, no secondary/CX feedback inference.
"""
import ctypes as ct
import numpy as np
from .amr_native import _double,_ro,_int,_check,D,I,J,N,T,SparseOpacity,RayCache
from .native import _load

U=np.ctypeslib.ndpointer(dtype=np.uint8,flags=('C_CONTIGUOUS','ALIGNED'))
LD=np.ctypeslib.ndpointer(dtype=np.longdouble,flags=('C_CONTIGUOUS','ALIGNED'))
P=ct.c_void_p

def _bind(lib,name,args):
    try:f=getattr(lib,name)
    except AttributeError as e:raise RuntimeError('build M12.10.7a rt-radial OPENMP=1') from e
    f.argtypes=args;f.restype=T
    return f

def _lib(library):
    l,_=_load(library)
    if _bind(l,'ct_rt_fused_version',[])()!=1:raise RuntimeError('incompatible fused ABI')
    return l

def _threads(threads):return _int(threads,1,1024,'threads')

def _sparse_arrays(x):return (x.ion_offsets,x.run_offsets,x.starts,x.values)

class FusedTransport:
    """Private immutable CSR and lossless opacity runs, reusable rank workspace.

    budget covers owned snapshots, scratch and outputs (not caller-owned
    inputs or Python allocator overhead). spectra=False is rates-only.
    """
    def __init__(self,cache,sigma,branch_sigma,source,area,*,library=None,threads=1,
                 batch_size=128,spectra=False,max_bytes=256*1024**2):
        if not isinstance(cache,RayCache):raise TypeError('RayCache required')
        self.threads=_threads(threads);self.batch_size=_int(batch_size,1,2**31-1,'batch')
        self.nleaf=cache.nleaf
        if (cache.offsets.ndim!=1 or not len(cache.offsets) or cache.rows.ndim!=1 or cache.lengths_cm.shape!=cache.rows.shape
            or cache.offsets[0]!=0 or cache.offsets[-1]!=len(cache.rows) or np.any(np.diff(cache.offsets)<=0)
            or np.any(cache.rows<0) or np.any(cache.rows>=cache.nleaf) or not np.all(np.isfinite(cache.lengths_cm)&(cache.lengths_cm>0))):
            raise ValueError('invalid CSR')
        self._off=_ro(np.asarray(cache.offsets,np.int64));self._rows=_ro(np.asarray(cache.rows,np.int32));self._ds=_ro(np.asarray(cache.lengths_cm,np.float64))
        self.nrays=cache.nrays;self._op=SparseOpacity.from_dense(sigma);self._branch=SparseOpacity.from_dense(branch_sigma)
        self.nion=self._op.nion;self.ngroup=self._op.ngroup;self.nbranch=self._branch.nion
        if self._branch.ngroup!=self.ngroup:raise ValueError('branch group mismatch')
        self._area=_ro(_double(area,1,'area',True));self._q=_ro(_double(source.photon_rate_s,1,'source photon',True));self._e=_ro(_double(source.luminosity_erg_s,1,'source energy',True))
        if (self._area.shape!=(self.nrays,) or np.any(self._area<=0) or self._q.shape!=(self.ngroup,) or self._e.shape!=self._q.shape):
            raise ValueError('source/area mismatch')
        self.spectra=bool(spectra)
        owned=sum(a.nbytes for a in (self._off,self._rows,self._ds,self._area,self._q,self._e))+self._op.nbytes+self._branch.nbytes
        scratch=8*self.threads*(self.nion+2*self.ngroup)
        per=8*(self.nbranch+2+(3*self.ngroup if self.spectra else 0))
        cap=_int(max_bytes,1,2**63-1,'workspace budget')
        if cap<owned+scratch+per:raise ValueError('fused workspace budget exceeded')
        self.batch_size=min(self.batch_size,(cap-owned-scratch)//per)
        self._scratch=np.empty((self.threads,self.nion+2*self.ngroup))
        self._rate=np.empty((self.batch_size,self.nbranch));self._closure=np.empty((self.batch_size,2))
        self._spec=tuple(np.empty((self.batch_size,self.ngroup)) for _ in range(3)) if self.spectra else ()
        self.owned_bytes=owned+scratch+per*self.batch_size
        self.batch_output_bytes=per*self.batch_size
        self._func=_bind(_lib(library),'ct_rt_fused_transport',[N,N,N,N,N,N,N,I,J,D,D,I,I,J,D,I,I,J,D,D,D,D,D,D,D,P,P,P,T,T])
    def iter_batches(self,density):
        d=_double(density,2,'ionic density',True)
        if d.shape!=(self.nleaf,self.nion):raise ValueError('density shape')
        ptr=[a.ctypes.data for a in self._spec] if self.spectra else [None]*3
        for first in range(0,self.nrays,self.batch_size):
            last=min(first+self.batch_size,self.nrays);n=last-first
            _check(self._func(first,last,self.nrays,self.nleaf,self.nion,self.ngroup,self.nbranch,self._off,self._rows,self._ds,d,
                *_sparse_arrays(self._op),*_sparse_arrays(self._branch),self._q,self._e,self._area,self._scratch,self._rate,self._closure,*ptr,int(self.spectra),self.threads),'fused RT')
            if np.max(self._closure[:n],initial=0)>2e-12:raise ValueError('fused direct moment closure')
            yield slice(first,last),self._rate[:n],self._closure[:n],tuple(a[:n] for a in self._spec)

class PreparedBalance:
    """Precompute logs once; interpolate bounded C, RR, DR and TR in native code."""
    def __init__(self,table,*,threads=1,library=None):
        self._t=_ro(table.temperature_K);self._ln=_ro(np.log(self._t))
        total=table.total_recombination_cm3_s
        if total is None:total=np.zeros_like(table.collisional_cm3_s)
        self._tables=_ro(np.stack((table.collisional_cm3_s,table.rr_cm3_s,table.dr_cm3_s,total)))
        self._logs=_ro(np.log(self._tables,where=self._tables>0,out=np.zeros_like(self._tables)))
        self._tr=_ro(np.asarray(np.any(total>0,axis=0),np.uint8))
        self.ns=table.layout.nstages;self.threads=_threads(threads)
        self._func=_bind(_lib(library),'ct_rt_prepared_balance',[N,N,N,D,D,D,D,U,D,D,D,T])
        self.owned_bytes=sum(a.nbytes for a in (self._t,self._ln,self._tables,self._logs,self._tr))
    def evaluate_balance(self,t):
        t=_double(t,1,'temperature')
        if np.any(t<self._t[0]) or np.any(t>self._t[-1]):raise ValueError('temperature outside rate table')
        c=np.empty((len(t),self.ns));r=np.empty_like(c)
        _check(self._func(len(self._t),self.ns,len(t),self._t,self._ln,self._tables,self._logs,self._tr,t,c,r,self.threads),'prepared rates')
        return c,r

class PreparedResidual:
    """Native long-double diagnostic for direct adjacent plus supplied jumps."""
    def __init__(self,layout,jumps,*,threads=1,library=None):
        self.ns=layout.nstages;self._off=_ro(np.asarray(layout.offsets,np.int64))
        self._jl=_ro(np.array([layout.stage_index(z,q) for z,q,u in jumps],np.int32))
        self._jh=_ro(np.array([layout.stage_index(z,u) for z,q,u in jumps],np.int32))
        self._je=_ro(np.array([layout.atomic_numbers.index(z) for z,q,u in jumps],np.int32))
        if any(q>=u-1 for z,q,u in jumps) or len(set(jumps))!=len(jumps):raise ValueError('invalid jumps')
        self.threads=_threads(threads);self.nel=len(layout.atomic_numbers)
        if np.dtype(np.longdouble).itemsize!=ct.sizeof(ct.c_longdouble):raise RuntimeError('long double ABI mismatch')
        self._scratch=np.empty((self.threads,self.ns+self.nel),np.longdouble)
        self._func=_bind(_lib(library),'ct_rt_pie_residual',[N,N,N,N,I,J,J,J,D,D,D,D,D,D,LD,D,T])
    def evaluate(self,f,ne,c,r,photo,jumps):
        f,c,r,photo,jumps=[_double(a,2,'residual input',True) for a in (f,c,r,photo,jumps)]
        ne=_double(ne,1,'ne',True);n=len(ne)
        if any(x.shape!=(n,self.ns) for x in (f,c,r,photo)) or jumps.shape!=(n,len(self._jl)):raise ValueError('residual dimensions')
        out=np.empty(n)
        _check(self._func(n,self.ns,self.nel,len(self._jl),self._off,self._jl,self._jh,self._je,f,ne,c,r,photo,jumps,self._scratch,out,self.threads),'PIE residual')
        return out

def formal_path_native(tau,incident,emitted=None,*,library=None,threads=1):
    t=_double(tau,2,'tau',True);i=_double(incident,1,'incident',True)
    if i.shape!=(t.shape[1],):raise ValueError('incident shape')
    j=np.empty(0) if emitted is None else _double(emitted,2,'emitted',True)
    if emitted is not None and j.shape!=t.shape:raise ValueError('emitted shape')
    out,removed,cl=(np.empty_like(i) for k in range(3))
    f=_bind(_lib(library),'ct_rt_formal_path',[N,N,D,D,D,T,D,D,D,T])
    _check(f(*t.shape,t,i,j,int(emitted is not None),out,removed,cl,_threads(threads)),'formal path')
    return out,removed,cl

def emergent_march_native(tau,ok,emitted,incident,*,library=None,threads=1):
    t=_double(tau,2,'tau',True);e=_double(emitted,3,'emission',True);i=_double(incident,1,'incident',True)
    m=np.asarray(ok)
    if m.dtype.kind!='b' or m.shape!=t.shape or e.shape[0]!=len(t) or e.shape[2]!=t.shape[1] or i.shape!=(t.shape[1],) or e.shape[1]<1:raise ValueError('emergent dimensions')
    m=np.ascontiguousarray(m,dtype=np.uint8);cur=np.empty(e.shape[1:]);absorb=np.empty_like(cur)
    f=_bind(_lib(library),'ct_rt_emergent_march',[N,N,N,D,U,D,D,D,D,T])
    _check(f(*e.shape,t,m,e,i,cur,absorb,_threads(threads)),'emergent march')
    return cur,absorb

class NativeSlabSweep:
    """Prepared slab arrays; no repeated gather of boundary columns."""
    def __init__(self,mu,d,t,atten,phi,beta,left,right,*,library=None,threads=1):
        self.mu=_double(mu,1,'mu');self.t=_double(t,3,'tau',True)
        a,n,g=self.t.shape;self.shape=(a,n,g)
        self.d=_double(d,3,'slant length',True)
        self.atten,self.phi,self.beta=[_double(x,3,'factor',True) for x in (atten,phi,beta)]
        self.left,self.right=[_double(x,2,'boundary',True) for x in (left,right)]
        if self.mu.shape!=(a,) or np.any(self.mu==0) or self.d.shape!=(a,n,1) or any(x.shape!=self.t.shape for x in (self.atten,self.phi,self.beta)) or self.left.shape!=(a,g) or self.right.shape!=(a,g):raise ValueError('slab shape')
        self.threads=_threads(threads)
        self.fun=_bind(_lib(library),'ct_rt_scatter_sweep',[N,N,N,D,D,D,D,D,D,D,D,D,D,D,T])
    def sweep(self,source,faces,avg):
        q=_double(source,3,'source',True);a,n,g=self.shape
        if q.shape!=self.shape or avg.shape!=q.shape or faces.shape!=(a,n+1,g) or not faces.flags.writeable or not avg.flags.writeable:raise ValueError('slab output shape')
        _check(self.fun(a,n,g,self.mu,self.d,self.t,self.atten,self.phi,self.beta,q,self.left,self.right,faces,avg,self.threads),'angular sweep')

class NativeLeafIndex:
    """Prepared flat BVH from an existing validated LeafIndex.

    Native count and fill run over ray batches, with deterministic ordering.
    Python builds the median-split tree and verifies the final vacuum ledger.
    No dense finest-grid locator, no tolerance nudging.
    """
    def __init__(self,index,*,threads=1,library=None):
        from .amr_geometry import LeafIndex
        if not isinstance(index,LeafIndex):raise TypeError('LeafIndex')
        self.index=index;self.mesh=index.mesh;self.threads=_threads(threads)
        bounds=[];meta=[];rows=[]
        def flatten(node):
            j=len(bounds);bounds.append(np.r_[node.lo,node.hi]);meta.append(None)
            if node.rows is None:
                l=flatten(node.left);r=flatten(node.right);meta[j]=[l,r,-1,-1]
            else:
                k=len(rows);rows.extend(node.rows.tolist());meta[j]=[-1,-1,k,len(rows)]
            return j
        if index.root is not None:flatten(index.root)
        self._bounds=_ro(np.array(bounds,float).reshape(-1,6));self._meta=_ro(np.array(meta,np.int64).reshape(-1,4));self._rows=_ro(np.array(rows,np.int64))
        self._lo=_ro(self.mesh.left_cm);self._hi=_ro(self.mesh.right_cm);self._ids=_ro(np.asarray(self.mesh.ids,np.int64))
        self._fun=_bind(_lib(library),'ct_rt_bvh_paths',[N,N,N,D,I,I,D,D,I,D,N,I,I,I,D,D,I,T,T])
    def trace_many(self,rays,*,max_segments=5_000_000,max_bytes=256*1024**2):
        from .amr_rays import Ray,_slab,_assemble_path
        rays=tuple(rays)
        if any(not isinstance(r,Ray) for r in rays):raise TypeError('Ray required')
        cap=_int(max_segments,1,2**63-1,'segments');budget=_int(max_bytes,1,2**63-1,'ray budget')
        a=np.array([np.r_[r.origin_cm,r.direction,r.start_cm,r.stop_cm] for r in rays],float).reshape(-1,8)
        count=np.empty(len(rays),np.int64);stats=np.empty((len(rays),2),np.int64)
        common=(len(rays),len(self._meta),len(self._lo),self._bounds,self._meta,self._rows,self._lo,self._hi,self._ids,a,cap)
        off=np.zeros(len(rays)+1,np.int64);rows=np.empty(0,np.int64);en=np.empty(0);ex=np.empty(0)
        _check(self._fun(*common,off,count,rows,en,ex,stats,0,self.threads),'BVH count')
        np.cumsum(count,out=off[1:]);n=int(off[-1])
        if n>cap or n<0 or n*24+off.nbytes+a.nbytes+stats.nbytes+count.nbytes>budget:raise ValueError('BVH output budget')
        rows=np.empty(n,np.int64);en=np.empty(n);ex=np.empty(n)
        _check(self._fun(*common,off,count,rows,en,ex,stats,1,self.threads),'BVH fill')
        return [_assemble_path(self.mesh,r,rows[off[i]:off[i+1]],en[off[i]:off[i+1]],ex[off[i]:off[i+1]],
                _slab(self.mesh.domain_left_cm,self.mesh.domain_right_cm,r),*map(int,stats[i])) for i,r in enumerate(rays)]
    def trace(self,ray,**kwargs):return self.trace_many([ray],**kwargs)[0]

def voigt_opacity_native(path,grid,line,*,library=None,threads=1,max_tile_bytes=32*1024**2):
    """Native core-grid checks, complex argument preparation and scaling.
    Use the same compiled SciPy Faddeeva evaluation on bounded tiles, with
    no new approximation or change to supported-population masks.
    """
    from scipy.special import wofz
    from .amr_spectral import H_EV_S,SIGMA_NU
    ok,c,b,n=line.line._profile(path)
    e=np.asarray(grid.edges_eV,float);mid=np.sqrt(e[:-1])*np.sqrt(e[1:]);g=len(mid)
    out=np.zeros((len(path.rows),g))
    cap=_int(max_tile_bytes,1,2**63-1,'Voigt tile budget')
    batch=cap//(24*g)
    if batch<1:raise ValueError('Voigt tile budget')
    l=_lib(library);threads=_threads(threads)
    args=_bind(l,'ct_rt_voigt_args',[N,N,D,D,D,D,ct.c_double,D,T])
    scale=_bind(l,'ct_rt_voigt_scale',[N,N,D,D,D,ct.c_double,D,T])
    active=np.flatnonzero(ok&(n>0))
    for first in range(0,len(active),batch):
        ix=active[first:first+batch];cc=np.ascontiguousarray(c[ix]);bb=np.ascontiguousarray(b[ix]);nn=np.ascontiguousarray(n[ix])
        z=np.empty((len(ix),g),np.complex128)
        _check(args(len(ix),g,e,mid,cc,bb,H_EV_S*line.damping_s/(4*np.pi),z.view(np.float64),threads),'Voigt core grid or arguments')
        wofz(z,out=z)
        coef=np.empty(z.shape)
        _check(scale(len(ix),g,z.view(np.float64),nn,bb,line.line.transition.f_lu*SIGMA_NU*H_EV_S/np.sqrt(np.pi),coef,threads),'Voigt scale')
        out[ix]=coef
    return out,ok
