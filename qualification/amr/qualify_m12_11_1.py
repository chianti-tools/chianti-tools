#!/usr/bin/env python3
"""M12.11.1 small geometry pilot: synthetic dyadic native rows or RHDF staging.

Use separate commands for staging and MPI processing. No science solvers.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import resource
import sys
import time

import numpy as np

from chianti_tools.rt.amr_ownership import (
    DTYPE, build_catalog, stage_bhw, open_catalog, process_owned, memory_model,
    _atomic_json, _digest, sha256_file, iter_owned_chunks, owned_chunks, summarize_chunk)
from chianti_tools.rt.amr_geometry import LeafMesh, LeafIndex
from chianti_tools.rt.amr_rays import Ray, trace_ray
from chianti_tools.synth.readers import blackholeweather as bhw


def fixture(side):
    """Left half coarse, right half fully refined, deterministic shuffled rows."""
    xyz = np.indices((side,)*3).reshape(3,-1).T
    coarse = xyz[xyz[:,0]<side//2]
    refined = xyz[xyz[:,0]>=side//2]
    children = np.indices((2,)*3).reshape(3,-1).T
    ix = np.concatenate((coarse,(2*refined[:,None,:]+children).reshape(-1,3)))
    lv = np.r_[np.zeros(len(coarse),np.int32),np.ones(len(refined)*8,np.int32)]
    w = 1./(side*(1<<lv))
    rows = np.zeros(len(lv),DTYPE)
    rows["source_center_cm"] = (ix+.5)*w[:,None]
    rows["source_width_cm"] = w[:,None]
    rows["source_volume_cm3"] = w**3
    rows["level"] = lv
    rows["grid_id"] = np.arange(len(lv))//8
    rows["local_cell_id"] = np.arange(len(lv))%8
    rows["density_g_cm3"] = np.where(lv==0,2.,4.)
    rows["temperature_K"] = 1e6
    rows["velocity_km_s"] = [1.,-2.,3.]
    rows["sigma_subgrid_1d_km_s"] = np.nan
    # Source export order intentionally independent of spatial order.
    rng = np.random.default_rng(288)
    return rows[rng.permutation(len(rows))]


def pilot_rays():
    return (Ray([-1,.31,.42],[1,0,0],3),
            Ray([2,.5,.5],[-1,0,0],3),
            Ray([-.5,-.5,-.5],[1,1,1],3),
            Ray([.5,-1,.25],[0,1,0],3),
            Ray([1,-1,.25],[0,1,0],3),
            Ray([-1,.2,.2],[1,0,0],1.75))


def reference(rows,side,rays):
    lv = rows["level"]
    scale = side*(1<<lv)
    ix = np.rint(rows["source_center_cm"]*scale[:,None]-.5).astype(np.int64)
    mesh = LeafMesh([0]*3,[1]*3,[side]*3,lv,ix,
                    block_ids=rows["grid_id"],local_ids=rows["local_cell_id"])
    index = LeafIndex(mesh)
    vals = []
    for r in rays:
        p = trace_ray(index,r)
        vals.append([p.material_length_cm,
                     float(np.dot(p.length_cm,rows["density_g_cm3"][p.rows])),len(p.ids)])
    return vals


def stage(args):
    start = time.perf_counter()
    if args.snapshot:
        if args.stop is None or not 0<args.stop-args.start<=args.max_pilot_rows:
            raise ValueError("explicit bounded --start/--stop required; raise --max-pilot-rows only after profiling")
        if args.root_shape is None or args.max_level is None:
            raise ValueError("native pilot requires verified --root-shape and --max-level")
        m = stage_bhw(args.snapshot,args.catalog,root_shape=args.root_shape,max_level=args.max_level,
                      start=args.start,stop=args.stop,batch_rows=args.batch_rows,max_work_bytes=args.max_work_bytes)
    else:
        if args.side<2 or args.side%2 or args.side>32:
            raise ValueError("synthetic side must be even, 2..32")
        rows = fixture(args.side)
        m = build_catalog(args.catalog,((i,rows[i:i+args.batch_rows]) for i in range(0,len(rows),args.batch_rows)),
            source_sha256=hashlib.sha256(rows.tobytes()).hexdigest(),left_cm=[0]*3,right_cm=[1]*3,
            root_shape=[args.side]*3,max_level=1,expected_rows=len(rows),batch_rows=args.batch_rows,
            max_work_bytes=args.max_work_bytes,selection="synthetic mixed-level fixture")
    print(json.dumps(dict(meta=m,stage_s=time.perf_counter()-start,
                          database_bytes=Path(args.catalog).stat().st_size,
                          peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2))


def configured_rays(args, synthetic):
    if args.ray_json:
        spec=json.loads(Path(args.ray_json).read_text())
        if not isinstance(spec,list) or len(spec)>64:
            raise ValueError("at most 64 pilot rays")
        return tuple(Ray(**r) for r in spec)
    return pilot_rays() if synthetic else ()


def verify_native(args):
    """Small independent raw-HDF subset vs catalog, no global production read."""
    m=open_catalog(args.catalog)
    start,stop=m["selection"]
    if stop-start>args.max_pilot_rows:
        raise ValueError("reference allocation exceeds --max-pilot-rows")
    if sha256_file(args.snapshot)!=m["source_sha256"]:
        raise ValueError("snapshot SHA-256 mismatch")
    with bhw._h5py().File(args.snapshot,"r") as f:
        hdr=bhw._header(f)
        raw=np.asarray(f["members"].fields(DTYPE.names)[start:stop],dtype=DTYPE)
        bhw._validate(raw,hdr)
    seen=np.zeros(len(raw),bool)
    for _,ids,rows in iter_owned_chunks(args.catalog,m,0,1):
        ix=ids-start
        if np.any(ix<0) or np.any(ix>=len(raw)) or np.any(seen[ix]):
            raise ValueError("native source identity/duplicate")
        if rows.tobytes()!=raw[ix].tobytes():
            raise ValueError("raw native rows mismatch")
        seen[ix]=True
    if not seen.all():
        raise ValueError("missing native rows")
    ref=summarize_chunk(np.arange(start,stop,dtype=np.int64),raw,m,configured_rays(args,False))
    report=json.loads(Path(args.mpi_report).read_text())
    if report["status"]!="COMPLETE" or report["catalog_sha256"]!=m["database_sha256"]:
        raise ValueError("foreign or incomplete MPI report")
    if report["ray_sha256"]!=_digest([[r.origin_cm.tolist(),r.direction.tolist(),r.start_cm,r.stop_cm]
            for r in configured_rays(args,False)]):
        raise ValueError("MPI reference ray mismatch")
    # Near-zero signed momentum needs a cancellation-aware absolute scale.
    mass=raw["source_volume_cm3"]*raw["density_g_cm3"]
    scale=np.asarray([ref["extensive"][0],ref["extensive"][1],
        *(math.fsum(abs(mass*raw["velocity_km_s"][:,i]*1e5)) for i in range(3))])
    delta=np.abs(np.asarray(report["extensive"])-ref["extensive"])
    if np.any(delta>2e-12*scale):
        raise ValueError("native extensive conservation failure")
    np.testing.assert_allclose(report["chords"],ref["chords"],rtol=2e-12,atol=0)
    print(json.dumps(dict(status="PASS_NATIVE_SUBSET",rows=len(raw),raw_row_identity=True,
            extensive=ref["extensive"],chords=ref["chords"],
            full_domain=m["covered_finest_cells"]==m["domain_finest_cells"]),indent=2))


def run(args):
    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    rank,ranks = comm.rank,comm.size
    t0 = time.perf_counter()
    # Broadcast success or failure to avoid waiting indefinitely on bad catalog.
    obj = None
    if rank==0:
        try:
            obj = dict(meta=open_catalog(args.catalog))
        except Exception as e:
            obj = dict(error=str(e))
    obj = comm.bcast(obj,root=0)
    if "error" in obj:
        raise ValueError(obj["error"])
    m = obj["meta"]
    synthetic = m["selection"]=="synthetic mixed-level fixture"
    rays = configured_rays(args,synthetic)
    try:
        r = process_owned(args.catalog,m,rank,ranks,args.restart,rays=rays,
                          max_work_bytes=args.max_work_bytes,stop_after=args.stop_after)
        r["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        r["logical_report_bytes"] = len(json.dumps(r,separators=(",",":")).encode())
    except Exception as e:
        r = dict(rank=rank,error=repr(e))
    reports = comm.gather(r,root=0)
    if rank!=0:
        return
    if any("error" in r for r in reports):
        raise RuntimeError(reports)
    for r in reports:
        owned=owned_chunks(m,r["rank"],ranks)
        if ((r["owned_start"],r["owned_stop"])!=(owned.start,owned.stop)
                or not 0<=r["completed"]<=len(owned)
                or r["computed"]+r["reused"]!=r["completed"]):
            raise ValueError("partition receipt mismatch")
    complete = sum(r["completed"] for r in reports)==m["chunks"]
    ext = [math.fsum(r["extensive"][i] for r in reports) for i in range(5)]
    chords = [[math.fsum(r["chords"][j][i] for r in reports) for i in range(3)] for j in range(len(rays))]
    audit = dict(status="COMPLETE" if complete else "PARTIAL",ranks=ranks,rows=m["rows"],
                 catalog_sha256=m["database_sha256"],
                 ray_sha256=_digest([[r.origin_cm.tolist(),r.direction.tolist(),r.start_cm,r.stop_cm] for r in rays]),
                 reports=reports,extensive=ext,chords=chords,wall_s=time.perf_counter()-t0,
                 memory_model=memory_model(m["batch_rows"],len(rays)),
                 database_bytes=Path(args.catalog).stat().st_size,
                 # Logical application payload, excludes headers/collective implementation.
                 logical_gather_bytes=sum(r["logical_report_bytes"] for r in reports[1:]),
                 logical_metadata_broadcast_bytes=(ranks-1)*len(json.dumps(obj,separators=(",",":")).encode()))
    if complete and synthetic and not args.ray_json:
        np.testing.assert_allclose(ext,[1,3,3e5,-6e5,9e5],rtol=2e-12,atol=0)
        # Independent analytic chord/density results; shared-face high side,
        # upper face outside, truncated interior path.
        expected=np.array([[1,3],[1,3],[math.sqrt(3),3*math.sqrt(3)],[1,4],[0,0],[.75,2]])
        np.testing.assert_allclose(np.array(chords)[:,:2],expected,rtol=2e-12,atol=1e-14)
        audit["analytic_gate"]="PASS"
        if args.serial_reference:
            ref=reference(fixture(m["root_shape"][0]),m["root_shape"][0],rays)
            np.testing.assert_allclose(chords,ref,rtol=2e-12,atol=1e-14)
            audit["serial_reference_gate"]="PASS"
    if args.report:
        _atomic_json(Path(args.report),audit)
    print(json.dumps(audit,indent=2))


def main():
    p=argparse.ArgumentParser()
    sub=p.add_subparsers(dest="cmd",required=True)
    s=sub.add_parser("stage")
    s.add_argument("--catalog",required=True)
    s.add_argument("--side",type=int,default=8)
    s.add_argument("--batch-rows",type=int,default=128)
    s.add_argument("--max-work-bytes",type=int,default=128*1024**2)
    s.add_argument("--snapshot")
    s.add_argument("--root-shape",nargs=3,type=int)
    s.add_argument("--max-level",type=int)
    s.add_argument("--start",type=int,default=0)
    s.add_argument("--stop",type=int)
    s.add_argument("--max-pilot-rows",type=int,default=65536)
    s.set_defaults(func=stage)
    r=sub.add_parser("run")
    r.add_argument("--catalog",required=True)
    r.add_argument("--restart",required=True)
    r.add_argument("--max-work-bytes",type=int,default=128*1024**2)
    r.add_argument("--stop-after",type=int)
    r.add_argument("--report")
    r.add_argument("--serial-reference",action="store_true")
    r.add_argument("--ray-json")
    r.set_defaults(func=run)
    v=sub.add_parser("verify-native")
    v.add_argument("--catalog",required=True)
    v.add_argument("--snapshot",required=True)
    v.add_argument("--mpi-report",required=True)
    v.add_argument("--ray-json")
    v.add_argument("--max-pilot-rows",type=int,default=65536)
    v.set_defaults(func=verify_native)
    args=p.parse_args()
    args.func(args)


if __name__=="__main__":
    main()
