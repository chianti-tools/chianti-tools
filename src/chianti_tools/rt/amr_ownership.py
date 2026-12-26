"""M12.11.1: immutable, disk-backed Morton leaf catalog and bounded ownership.

Geometry only. No atomic rates, population exchange or ordered transfer here.
The source row number (within a SHA-256-bound snapshot) is the stable leaf ID;
Morton keys determine spatial order, not identity. SQLite is a local/shared
filesystem staging index, not a parallel database service.
"""
from __future__ import annotations

import hashlib
from contextlib import closing
import json
import math
import os
from pathlib import Path
import operator
import sqlite3
import tempfile
import time

import numpy as np

from .amr_geometry import LeafMesh, LeafIndex, MAX_BITS, _box, _integer
from .amr_rays import Ray, trace_ray
from ..synth.leaf import _morton
from ..synth.readers import blackholeweather as bhw

SCHEMA = "m12111-morton-v1"
DTYPE = bhw.MEMBER_DTYPE.newbyteorder("<")
CACHE_KIB = 8192
# Conservative planning allowances, not an OS-enforced RSS limit.
BYTES_PER_LEAF = 4096
FIXED_BYTES = 32 * 1024**2


def _positive(x, name):
    if isinstance(x, (bool, np.bool_)):
        raise ValueError(name)
    x = operator.index(x)
    if x <= 0:
        raise ValueError(name)
    return x


def memory_model(batch_rows, nrays=0):
    """Planning for one batch, excluding interpreter/MPI/HDF5 runtime and OS cache."""
    n = _positive(batch_rows, "batch_rows")
    if isinstance(nrays, bool) or operator.index(nrays) < 0:
        raise ValueError("nrays")
    return dict(batch_rows=n, raw_row_bytes=DTYPE.itemsize,
                raw_batch_bytes=n*DTYPE.itemsize, sqlite_cache_bytes=CACHE_KIB*1024,
                estimated_working_bytes=FIXED_BYTES+n*BYTES_PER_LEAF+int(nrays)*256)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1024**2), b""):
            h.update(b)
    return h.hexdigest()


def _digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"),
                                    allow_nan=False).encode()).hexdigest()


def _atomic_json(path, obj):
    path = Path(path)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=".tmp-")
    try:
        with os.fdopen(fd, "w") as f:
            json.dump(obj, f, sort_keys=True, allow_nan=False)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
        # Persist the rename where directory fsync is supported.
        if os.name == "posix":
            d = os.open(path.parent, os.O_RDONLY)
            try:
                os.fsync(d)
            finally:
                os.close(d)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def _connect(path, readonly=False):
    db = sqlite3.connect(Path(path).resolve().as_uri()+"?mode=ro" if readonly else path,
                         uri=readonly)
    db.execute(f"PRAGMA cache_size=-{CACHE_KIB}")
    db.execute("PRAGMA temp_store=FILE")
    db.execute("PRAGMA mmap_size=0")
    return db


def _lattice(rows, lo, hi, root, deepest):
    lv = _integer(rows["level"], (len(rows),), "levels")
    if np.any(lv > deepest):
        raise ValueError("level exceeds declared maximum")
    dims = root*(1 << lv[:, None])
    step = (hi-lo)/dims
    q = (rows["source_center_cm"]-lo)/step-.5
    ix = np.rint(q)
    if (not np.isfinite(q).all() or np.any(abs(q-ix)>1e-5) or
            np.any(ix<0) or np.any(ix>=dims) or
            np.any(abs(rows["source_width_cm"]/step-1)>1e-6)):
        raise ValueError("source rows violate dyadic lattice")
    ix = ix.astype(np.int64)
    shift = deepest-lv
    base = ix << shift[:, None]
    keys = _morton(*base.T)
    return lv, ix, keys


def build_catalog(path, batches, *, source_sha256, left_cm, right_cm, root_shape,
                  max_level, expected_rows, batch_rows=4096, allow_holes=False,
                  max_work_bytes=128*1024**2, selection="all"):
    """Stage a new catalog from (source-row start, structured rows) batches.

    Input IDs must be contiguous within the declared selection (may start at
    a nonzero row); native block/local IDs and Morton intervals are globally
    checked on disk. Atomic publication uses a final JSON commit record.
    A partial catalog is never interpreted as a complete physical domain.
    """
    path = Path(path)
    side = path.with_suffix(path.suffix+".json")
    if path.exists() or side.exists():
        raise FileExistsError(path)
    if len(source_sha256)!=64 or any(c not in "0123456789abcdef" for c in source_sha256):
        raise ValueError("source identity must be SHA-256")
    batch_rows = _positive(batch_rows, "batch_rows")
    expected_rows = _positive(expected_rows, "expected_rows")
    if not isinstance(allow_holes, bool):
        raise ValueError("allow_holes")
    if memory_model(batch_rows)["estimated_working_bytes"] > max_work_bytes:
        raise MemoryError("catalog batch exceeds working memory model")
    lo, hi = _box(left_cm, right_cm)
    root = _integer(root_shape, (3,), "root_shape")
    if isinstance(max_level, (bool,np.bool_)):
        raise ValueError("max_level")
    deepest = operator.index(max_level)
    if not 0<=deepest<=MAX_BITS or np.any(root==0) or max(int(x)<<deepest for x in root)>1<<MAX_BITS:
        raise ValueError("invalid maximum lattice")
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=".catalog-")
    os.close(fd)
    db = None
    try:
        db = _connect(tmp)
        db.execute("CREATE TABLE leaves (key INTEGER PRIMARY KEY, span INTEGER NOT NULL, gid INTEGER UNIQUE, grid INTEGER, local INTEGER, payload BLOB NOT NULL, UNIQUE(grid,local))")
        db.execute("CREATE TABLE chunks (id INTEGER PRIMARY KEY, first_key INTEGER, last_key INTEGER, n INTEGER)")
        n = 0
        next_id = first_id = None
        for start, raw in batches:
            start = operator.index(start)
            if start < 0 or (next_id is not None and start != next_id):
                raise ValueError("noncontiguous source IDs")
            if raw.ndim!=1 or not 0<len(raw)<=batch_rows or n+len(raw)>expected_rows:
                raise ValueError("input batch/count budget")
            if raw.dtype.names != DTYPE.names or any(raw.dtype[k].shape!=DTYPE[k].shape or
                    raw.dtype[k].base.kind!=DTYPE[k].base.kind or raw.dtype[k].base.itemsize!=DTYPE[k].base.itemsize
                    for k in DTYPE.names):
                raise ValueError("native member dtype")
            rows = np.asarray(raw, dtype=DTYPE)
            if any(not np.isfinite(rows[k]).all() for k in
                   ("source_center_cm","source_width_cm","source_volume_cm3","density_g_cm3","velocity_km_s","temperature_K")):
                raise ValueError("nonfinite native state")
            if (any(np.any(rows[k]<=0) for k in ("source_width_cm","source_volume_cm3","density_g_cm3","temperature_K"))
                    or np.any(rows["grid_id"]<0) or np.any(rows["local_cell_id"]<0)
                    or not np.allclose(np.prod(rows["source_width_cm"],axis=1),rows["source_volume_cm3"],rtol=1e-10,atol=0)):
                raise ValueError("invalid native state")
            lv, _, keys = _lattice(rows, lo, hi, root, deepest)
            # span-1 fits signed SQLite even for a single level-zero 2**63 interval.
            db.executemany("INSERT INTO leaves VALUES (?,?,?,?,?,?)",
                ((int(k), 8**(deepest-int(l))-1, start+j, int(r["grid_id"]),
                  int(r["local_cell_id"]), r.tobytes()) for j,(k,l,r) in enumerate(zip(keys,lv,rows))))
            db.commit()
            if first_id is None:
                first_id = start
            next_id = start+len(rows)
            n += len(rows)
        if n != expected_rows:
            raise ValueError("missing source rows")
        # Global interval proof: no identical or nested dyadic leaves, no dense grid.
        end = covered = count = 0
        first_key = last_key = None
        for k, span_minus_one in db.execute("SELECT key,span FROM leaves ORDER BY key"):
            if k < end:
                raise ValueError("overlapping parent/descendant leaves")
            end = k+span_minus_one+1
            covered += span_minus_one+1
            if count % batch_rows == 0:
                first_key = k
            last_key = k
            count += 1
            if count % batch_rows == 0 or count == n:
                db.execute("INSERT INTO chunks VALUES (?,?,?,?)",
                           ((count-1)//batch_rows,first_key,last_key,count-(count-1)//batch_rows*batch_rows))
        total = math.prod(int(x)<<deepest for x in root)
        if covered>total or (covered!=total and not allow_holes):
            raise ValueError("incomplete global leaf partition")
        db.commit()
        db.close()
        db = None
        with open(tmp,"rb") as f:
            os.fsync(f.fileno())
        meta = dict(schema=SCHEMA, source_sha256=source_sha256, selection=selection,
                    first_id=first_id, rows=n, batch_rows=batch_rows, chunks=(n+batch_rows-1)//batch_rows,
                    left_cm=lo.tolist(), right_cm=hi.tolist(), root_shape=root.tolist(), max_level=deepest,
                    covered_finest_cells=covered, domain_finest_cells=total,
                    allow_holes=allow_holes, database_sha256=sha256_file(tmp))
        os.link(tmp,path)  # exclusive publication; never overwrite existing path
        _atomic_json(side, dict(meta=meta, sha256=_digest(meta)))
        return meta
    finally:
        if db is not None:
            db.close()
        if os.path.exists(tmp):
            os.unlink(tmp)


def stage_bhw(snapshot, path, *, root_shape, max_level, start=0, stop=None,
              batch_rows=4096, max_work_bytes=128*1024**2):
    """Read schema-v2 RHDF hyperslabs once. Explicit prefix/range pilot only.

    Hash the complete source before and after staging (bounded I/O buffer);
    selected rows are not a spatially complete subdomain unless proved so.
    """
    source = sha256_file(snapshot)
    with bhw._h5py().File(snapshot,"r") as f:
        meta = bhw._header(f)
        table = f["members"]
        stop = len(table) if stop is None else operator.index(stop)
        start = operator.index(start)
        if not 0<=start<stop<=len(table):
            raise ValueError("source selection")
        def chunks():
            for a in range(start,stop,batch_rows):
                rows = table.fields(DTYPE.names)[a:min(a+batch_rows,stop)]
                bhw._validate(rows,meta)
                yield a, rows
            if sha256_file(snapshot)!=source:
                raise ValueError("source changed during staging")
        lo = np.asarray(meta["left_edge_cm"])
        return build_catalog(path,chunks(),source_sha256=source,left_cm=lo,
            right_cm=lo+np.asarray(meta["shape_xyz"])*meta["pixel_size_cm"],root_shape=root_shape,
            max_level=max_level,expected_rows=stop-start,batch_rows=batch_rows,
            allow_holes=(start!=0 or stop!=len(table)),selection=[start,stop],max_work_bytes=max_work_bytes)


def open_catalog(path, *, verify_database=True):
    path = Path(path)
    obj = json.loads(path.with_suffix(path.suffix+".json").read_text())
    m = obj["meta"]
    if m["schema"]!=SCHEMA or _digest(m)!=obj["sha256"]:
        raise ValueError("catalog manifest identity")
    if verify_database and sha256_file(path)!=m["database_sha256"]:
        raise ValueError("catalog database identity")
    return m


def owned_chunks(meta, rank, ranks):
    """Contiguous Morton chunk ranges; count imbalance at most one chunk."""
    ranks = _positive(ranks,"ranks")
    rank = operator.index(rank)
    if not 0<=rank<ranks:
        raise ValueError("rank")
    q,r = divmod(meta["chunks"],ranks)
    a = rank*q+min(rank,r)
    return range(a,a+q+(rank<r))


def _read_chunk(db, meta, chunk):
    bounds = db.execute("SELECT first_key,last_key,n FROM chunks WHERE id=?",(chunk,)).fetchone()
    if bounds is None:
        raise ValueError("missing chunk")
    a,b,n = bounds
    if not 0<n<=meta["batch_rows"]:
        raise ValueError("chunk budget")
    ids = np.empty(n,np.int64)
    rows = np.empty(n,DTYPE)
    count = 0
    for j,(gid,blob) in enumerate(db.execute("SELECT gid,payload FROM leaves WHERE key BETWEEN ? AND ? ORDER BY key",(a,b))):
        if j>=n or len(blob)!=DTYPE.itemsize:
            raise ValueError("chunk payload size")
        ids[j] = gid
        rows[j] = np.frombuffer(blob,DTYPE,count=1)[0]
        count += 1
    if count!=n:
        raise ValueError("chunk count")
    return ids, rows


def iter_owned_chunks(path, meta, rank, ranks, *, max_work_bytes=128*1024**2):
    """Yield (chunk ID, stable global IDs, native structured rows), one batch.

    Caller authenticates the immutable catalog via open_catalog once per job.
    Consumers must not retain all yielded batches. No global array is loaded.
    """
    if memory_model(meta["batch_rows"])["estimated_working_bytes"]>max_work_bytes:
        raise MemoryError("ownership batch exceeds working memory model")
    with closing(_connect(path,True)) as db:
        for chunk in owned_chunks(meta,rank,ranks):
            ids, rows = _read_chunk(db,meta,chunk)
            yield chunk, ids, rows


def _ray_key(rays):
    return _digest([[r.origin_cm.tolist(),r.direction.tolist(),r.start_cm,r.stop_cm] for r in rays])


def summarize_chunk(ids, rows, meta, rays=()):
    """Physical extensive sums and additive chords/columns, not ordered transfer."""
    lo,hi,root = map(np.asarray,(meta["left_cm"],meta["right_cm"],meta["root_shape"]))
    lv,ix,_ = _lattice(rows,lo,hi,root,meta["max_level"])
    mesh = LeafMesh(lo,hi,root,lv,ix,ids,rows["grid_id"],rows["local_cell_id"],allow_holes=True)
    v = rows["source_volume_cm3"]
    mass = v*rows["density_g_cm3"]
    momentum = mass[:,None]*rows["velocity_km_s"]*1e5
    sums = [math.fsum(v),math.fsum(mass),*(math.fsum(momentum[:,i]) for i in range(3))]
    chords = []
    if rays:
        index = LeafIndex(mesh)
        for ray in rays:
            p = trace_ray(index,ray)
            chords.append([math.fsum(p.length_cm),
                           math.fsum(p.length_cm*rows["density_g_cm3"][p.rows]),
                           len(p.rows)])
    h = hashlib.sha256(ids.astype("<i8",copy=False).tobytes()+rows.tobytes()).hexdigest()
    return dict(rows=len(ids), row_sha256=h, extensive=sums,chords=chords)


def process_owned(path, meta, rank, ranks, restart_dir, *, rays=(),
                  max_work_bytes=128*1024**2, stop_after=None):
    """Process only owned chunks; completed receipts survive rank-count changes.

    Caller verifies immutable catalog once per job and broadcasts metadata.
    Single MPI job per restart directory. Corrupt/foreign receipts fail closed.
    """
    rays = tuple(rays)
    if stop_after is not None and (isinstance(stop_after,bool) or operator.index(stop_after)<0):
        raise ValueError("stop_after")
    if not all(isinstance(r,Ray) for r in rays):
        raise TypeError("Ray required")
    if memory_model(meta["batch_rows"],len(rays))["estimated_working_bytes"]>max_work_bytes:
        raise MemoryError("processing batch exceeds working memory model")
    restart_dir = Path(restart_dir)
    restart_dir.mkdir(parents=True,exist_ok=True)
    key = _digest([meta,_ray_key(rays)])
    start = time.perf_counter()
    computed = reused = rows_read = 0
    # Fixed-size compensated accumulators (longdouble), not per-leaf gather.
    totals = np.zeros(5,dtype=np.longdouble)
    chords = np.zeros((len(rays),3),dtype=np.longdouble)
    owned = owned_chunks(meta,rank,ranks)
    done = 0
    with closing(_connect(path,True)) as db:
        for chunk in owned:
            if stop_after is not None and done>=stop_after:
                break
            receipt = restart_dir/f"{chunk:012d}.json"
            if receipt.exists():
                obj = json.loads(receipt.read_text())
                data = obj["data"]
                if obj["sha256"]!=_digest(data) or data["key"]!=key or data["chunk"]!=chunk:
                    raise ValueError("restart receipt identity")
                result = data["result"]
                expected = min(meta["batch_rows"],meta["rows"]-chunk*meta["batch_rows"])
                if result["rows"]!=expected:
                    raise ValueError("restart count mismatch")
                reused += 1
            else:
                ids, payload = _read_chunk(db,meta,chunk)
                result = summarize_chunk(ids,payload,meta,rays)
                data = dict(key=key,chunk=chunk,result=result)
                _atomic_json(receipt,dict(data=data,sha256=_digest(data)))
                computed += 1
                rows_read += len(ids)
                del ids,payload
            totals += result["extensive"]
            if rays:
                chords += result["chords"]
            done += 1
    return dict(rank=rank, owned_start=owned.start, owned_stop=owned.stop,
                completed=done,computed=computed,reused=reused,rows_read=rows_read,
                extensive=totals.astype(float).tolist(),chords=chords.astype(float).tolist(),
                elapsed_s=time.perf_counter()-start)
