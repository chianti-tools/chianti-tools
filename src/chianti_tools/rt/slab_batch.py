"""M12.13.6: bounded independent static prescribed-redistribution columns.

POSIX single-writer, content-checked per-column commits. No cross-column
radiation, arbitrary AMR geometry, MPI, hydro update or inferred physical
scattering process. Caller-owned inputs are not included in workspace cap.
"""
from dataclasses import dataclass
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import platform
import sys
import tempfile
import time
import numpy as np
from .amr_geometry import LeafMesh, LeafIndex
from .amr_rays import Ray, trace_ray
from .amr_transfer import CellField
from .frequency_redistribution import RedistributionKernel
from .energy import EnergyGrid
from .radiation_force import redistribution_slab_force
from .resonant_scattering import _int

SCOPE = "independent static uniform slab columns, prescribed noncoherent transfer and force; no cross-column coupling"
SCHEMA = 1
MAX_COLUMNS = 10000
MAX_LAYERS = 4096
MAX_WORKERS = 32
ENERGY_KEYS = ("incoming_energy_flux","left_escape_energy_flux","right_escape_energy_flux",
    "intrinsic_emitted_energy_flux","true_absorbed_energy_flux","scattering_removed_energy_flux",
    "scattering_emitted_energy_flux","reprocessed_emitted_energy_flux",
    "absorption_retained_energy_flux","scattering_exchange_energy_flux")
CLOSURE_KEYS = ("relative_local_photon_closure","relative_global_photon_closure",
    "relative_local_energy_closure","relative_global_energy_closure","relative_external_energy_closure",
    "relative_external_photon_closure","relative_scatter_photon_closure")
FORCE_KEYS = ("relative_local_momentum_closure","relative_global_momentum_closure",
    "relative_local_vector_closure","relative_global_vector_closure","relative_external_bolometric_momentum_closure")


def _json(x):
    return json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False).encode()


def _sha(x):
    return hashlib.sha256(x).hexdigest()


def _file_sha(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for c in iter(lambda:f.read(1024*1024),b""):h.update(c)
    return h.hexdigest()


def _array(x, shape, name):
    a=np.asarray(x,dtype="<f8")
    if a.shape!=shape or not np.isfinite(a).all() or np.any(a<0):
        raise ValueError("complete nonnegative "+name+" required")
    # Immutable bytes owner, not merely an ndarray writeable flag.
    return np.frombuffer(a.tobytes(order="C"),dtype="<f8").reshape(shape)


def _hash_array(a):
    return [_sha(a.tobytes(order="C")),list(a.shape)]


@dataclass(frozen=True,eq=False)
class SlabColumn:
    """One independent +x slab with equal layer widths, in physical cm.

    Coefficients [cm^-1], emission [photons cm^-3 s^-1 group^-1],
    hemispheric boundary photon intensity [photons cm^-2 s^-1 sr^-1 group^-1].
    No implicit area, shared-cell ownership, or contribution from other columns.
    """
    column_id: str
    length_cm: float
    absorption_cm1: np.ndarray
    scattering_cm1: np.ndarray
    emission: np.ndarray
    left: np.ndarray
    right: np.ndarray

    def __post_init__(self):
        if not isinstance(self.column_id,str) or not self.column_id or len(self.column_id)>128:
            raise ValueError("nonempty bounded column ID required")
        length=float(self.length_cm)
        if not np.isfinite(length) or length<=0:raise ValueError("positive slab length")
        a=np.asarray(self.absorption_cm1)
        if a.ndim!=2 or not 1<=a.shape[0]<=MAX_LAYERS or not 1<=a.shape[1]<=512:
            raise ValueError("bounded layer/group shape")
        for name in ("absorption_cm1","scattering_cm1","emission","left","right"):
            object.__setattr__(self,name,_array(getattr(self,name),a.shape if name not in ("left","right") else (a.shape[1],),name))
        object.__setattr__(self,"length_cm",length)

    def identity(self):
        return _sha(_json([self.column_id,self.length_cm,*[_hash_array(getattr(self,n)) for n in
            ("absorption_cm1","scattering_cm1","emission","left","right")]]))


def _kernel_identity(k):
    return _sha(_json([k.exchange_model,k.provenance,*[_hash_array(np.asarray(x,dtype="<f8")) for x in
        (k.grid.edges_eV,k.representative_eV,k.scatter,k.reprocess)]]))


def runtime_source_identity():
    """Hash actual package Python implementation, not a caller's label."""
    root=Path(__file__).resolve().parents[1]
    entries=[(str(p.relative_to(root)),_file_sha(p)) for p in sorted(root.rglob("*.py")) if p.is_file()]
    return _sha(_json(entries))


def _runtime_identity(lib):
    import scipy
    return dict(source_sha256=runtime_source_identity(),library_sha256=_file_sha(lib),
        python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
        platform=platform.platform(),machine=platform.machine(),
        thread_environment={k:os.environ.get(k) for k in ("OMP_NUM_THREADS","OMP_DYNAMIC","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS")})


def estimate_column_bytes(n,g,o):
    """Conservative owned-array estimate (transport + force + geometry/IPC).
    Excludes caller inputs, interpreter, shared libraries and allocator RSS.
    """
    return 8*((400+50*o)*(n+1)*g+12*g*g+512*n)+2*1024**2


def _rss_bytes():
    # Linux ru_maxrss is KiB; macOS is bytes.
    import resource
    v=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(v if sys.platform=="darwin" else v*1024)


def _solve(task):
    job,k,order,tolerance,max_iterations,cap,lib,threads=task
    n,g=job.absorption_cm1.shape
    m=LeafMesh.uniform([0,0,0],[job.length_cm,1,1],[n,1,1])
    p=trace_ray(LeafIndex(m),Ray([0,.5,.5],[1,0,0],job.length_cm))
    z=redistribution_slab_force(p,k,true_absorption=CellField(m,job.absorption_cm1),
        scattering=CellField(m,job.scattering_cm1),intrinsic_emission=CellField(m,job.emission),
        left_photon_intensity=job.left,right_photon_intensity=job.right,static_frame=True,
        order=order,tolerance=tolerance,max_iterations=max_iterations,max_bytes=cap,
        backend="native",library=lib,threads=threads)
    t=z["transport"]
    # Compact spectral per-column output, no angular intensity cube retained.
    result=dict(column_id=job.column_id,iterations=int(t["iterations"]),
        source_residual=float(t["source_residual"]),
        energy={key:float(np.sum(t[key])) for key in ENERGY_KEYS},
        left_escape_energy_by_group=t["left_escape_energy_flux"].tolist(),
        right_escape_energy_by_group=t["right_escape_energy_flux"].tolist(),
        normal_force_by_process_group=z["integrated_process_force_dyn_cm2"][...,0].tolist(),
        normal_force_by_process=z["bolometric_process_force_dyn_cm2"][:,0].tolist(),
        normal_force=float(z["total_normal_force_dyn_cm2"]),
        pressure_boundary_by_group=z["face_normal_pressure_dyn_cm2"][[0,-1]].tolist(),
        closure={key:float(np.max(t[key])) for key in CLOSURE_KEYS}|
                {key:float(np.max(z[key])) for key in FORCE_KEYS})
    _json(result)  # fail closed for any nonfinite output
    return result,os.getpid(),_rss_bytes()


@contextmanager
def _lock(directory):
    # No competing writers. POSIX advisory lock is released on process death.
    import fcntl
    with open(directory/".writer.lock","a+b") as f:
        fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:yield
        finally:fcntl.flock(f.fileno(),fcntl.LOCK_UN)


def _atomic(path,obj):
    raw=_json(obj)
    fd,name=tempfile.mkstemp(prefix=".pending-",dir=path.parent)
    try:
        with os.fdopen(fd,"wb") as f:
            f.write(raw);f.flush();os.fsync(f.fileno())
        os.replace(name,path)
        d=os.open(path.parent,os.O_RDONLY)
        try:os.fsync(d)
        finally:os.close(d)
    finally:
        if os.path.exists(name):os.unlink(name)


def _read(path):
    try:
        if path.stat().st_size>16*1024**2:raise ValueError("oversized receipt")
        out=json.loads(path.read_bytes())
        _json(out)
        return out
    except (OSError,ValueError,TypeError) as exc:
        raise ValueError("invalid checkpoint: "+str(path)) from exc


def _validate_record(path,run_id,idx,job_id):
    rec=_read(path)
    if not isinstance(rec,dict) or set(rec)!={"payload","sha256"} or rec["sha256"]!=_sha(_json(rec["payload"])):
        raise ValueError("checkpoint checksum mismatch: "+str(path))
    p=rec["payload"]
    if not isinstance(p,dict) or set(p)!={"run_id","index","input_sha256","result"} or (p["run_id"],p["index"],p["input_sha256"])!=(run_id,idx,job_id):
        raise ValueError("checkpoint identity mismatch: "+str(path))
    return rec


def run_slab_columns(directory, kernel, columns, *, library, order=16,
                     workers=1,native_threads=1,max_workspace_bytes=256*1024**2,
                     tolerance=1e-12,max_iterations=10000,_interrupt_after=None):
    """Solve independently and commit compact ordered spectra/force ledgers.

    Inputs are immutable SlabColumn objects in a sized sequence. Total
    active workspaces are preflight bounded; no completed results are kept
    in RAM. One worker batch is submitted at a time. Restart verifies the
    exact source, native library, software environment, kernel, column
    ordering and numerical controls; parallel worker count may change.
    Corrupt or foreign committed receipts fail closed, never recomputed.
    Incomplete temp files are ignored. A complete marker is published only
    after all receipts have been checked. POSIX local filesystem assumed.
    _interrupt_after is a private controlled fault-injection hook.
    """
    if os.name!="posix":raise OSError("POSIX checkpoint filesystem required")
    if not isinstance(kernel,RedistributionKernel):raise TypeError("RedistributionKernel required")
    # Snapshot the common kernel and validate its exact values again.
    kernel=RedistributionKernel(EnergyGrid(kernel.grid.edges_eV.copy()),kernel.representative_eV,kernel.scatter,kernel.reprocess,kernel.exchange_model,kernel.provenance)
    ncol=len(columns)
    if not 1<=ncol<=MAX_COLUMNS:raise ValueError("bounded column count")
    if not all(isinstance(c,SlabColumn) for c in columns):raise TypeError("SlabColumn required")
    if len({c.column_id for c in columns})!=ncol:raise ValueError("duplicate column ID")
    # Freeze references, not numerical caller arrays (immutable bytes owners).
    columns=tuple(columns)
    o=_int(order,2,64,"order");w=_int(workers,1,MAX_WORKERS,"workers");nt=_int(native_threads,1,64,"native threads")
    if w*nt>64:raise ValueError("worker/thread product exceeds 64")
    cap=_int(max_workspace_bytes,1,2**63-1,"workspace cap")
    lim=_int(max_iterations,1,2**31-1,"iteration cap")
    if o%2 or not np.isfinite(tolerance) or not 0<tolerance<=1e-10:raise ValueError("angular/source controls")
    if _interrupt_after is not None:_int(_interrupt_after,1,ncol,"interrupt count")
    g=len(kernel.representative_eV)
    if any(c.absorption_cm1.shape[1]!=g for c in columns):raise ValueError("column/kernel group mismatch")
    active=min(w,ncol)
    per=max(estimate_column_bytes(c.absorption_cm1.shape[0],g,o) for c in columns)
    if active*per>cap:raise ValueError("aggregate workspace cap exceeded")
    lib=str(Path(library).resolve(strict=True))
    src=_runtime_identity(lib)
    ids=[c.identity() for c in columns]
    identity=dict(schema=SCHEMA,scope=SCOPE,runtime=src,kernel_sha256=_kernel_identity(kernel),
        ordered_input_sha256=_sha(_json(ids)),column_count=ncol,order=o,native_threads=nt,
        tolerance=float(tolerance),max_iterations=lim)
    run_id=_sha(_json(identity));directory=Path(directory)
    directory.mkdir(parents=True,exist_ok=True)
    start=time.perf_counter();done=0;reused=0;rss={}
    def path(i):return directory/f"{i:06d}.json"
    def record(i):return _validate_record(path(i),run_id,i,ids[i])
    with _lock(directory):
        manifest=directory/"run.json";complete=directory/"complete.json"
        if manifest.exists():
            if _read(manifest)!={"run_id":run_id,"identity":identity}:raise ValueError("restart identity mismatch")
        else:
            if complete.exists() or any(directory.glob("[0-9]*.json")):raise ValueError("orphan committed checkpoint")
            _atomic(manifest,{"run_id":run_id,"identity":identity})
        expected_names={path(i).name for i in range(ncol)}
        if any(p.name not in expected_names for p in directory.glob("[0-9]*.json")):
            raise ValueError("unexpected committed checkpoint")
        # Validate ALL existing receipts before new computation.
        missing=[]
        for i in range(ncol):
            if path(i).exists():record(i);reused+=1
            else:missing.append(i)
        def completion():
            h=hashlib.sha256()
            for i in range(ncol):h.update(record(i)["sha256"].encode())
            return dict(run_id=run_id,count=ncol,ordered_receipt_sha256=h.hexdigest())
        if complete.exists():
            if missing or _read(complete)!=completion():raise ValueError("completion marker mismatch")
        else:
            def commit(i,out):
                nonlocal done
                result,pid,peak=out
                if result["column_id"]!=columns[i].column_id:raise RuntimeError("worker column identity mismatch")
                payload=dict(run_id=run_id,index=i,input_sha256=ids[i],result=result)
                _atomic(path(i),dict(payload=payload,sha256=_sha(_json(payload))))
                rss[pid]=max(rss.get(pid,0),peak);done+=1
                if _interrupt_after==done:raise InterruptedError("controlled interruption after durable column commit")
            def task(i):return (columns[i],kernel,o,tolerance,lim,per,lib,nt)
            if missing and active>1:
                with ProcessPoolExecutor(max_workers=active,mp_context=mp.get_context("spawn")) as pool:
                    for j in range(0,len(missing),active):
                        batch=missing[j:j+active]
                        for i,out in zip(batch,pool.map(_solve,map(task,batch))):commit(i,out)
            else:
                for i in missing:commit(i,_solve(task(i)))
            # Detect executable/source drift before promoting all committed outputs.
            if _runtime_identity(lib)!=src:raise ValueError("runtime identity changed during batch")
            _atomic(complete,completion())
        receipt=_read(complete)
    return dict(status="COMPLETE",scope=SCOPE,completion=receipt,computed=done,reused=reused,
        workers=w,native_threads=nt,estimated_active_workspace_bytes=active*per,
        elapsed_seconds=time.perf_counter()-start,parent_peak_rss_bytes=_rss_bytes(),
        worker_peak_rss_bytes={str(k):v for k,v in rss.items() if k!=os.getpid()},
        rss_measurement="per-process lifetime high water; sum is conservative, not simultaneous RSS")
