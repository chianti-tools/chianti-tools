#!/usr/bin/env python3
"""Manufactured resolved-child adaptive shielding and optional native subset probe."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import resource
import time

import numpy as np
from chianti_tools.rt.amr_ownership import DTYPE,build_catalog,open_catalog,_atomic_json,_ray_key,sha256_file
from chianti_tools.rt.amr_distributed_shielding import refine_resolved_parents,distributed_shielding,_mesh
from chianti_tools.rt.amr_rays import Ray,trace_ray
from chianti_tools.rt.amr_geometry import LeafIndex,LeafMesh
from chianti_tools.rt.amr_transfer import CellField,formal_transfer,integrate_column


def adaptive_fixture(side):
    ix=np.indices((side,)*3).reshape(3,-1).T
    p=np.zeros(len(ix),DTYPE)
    p["source_center_cm"]=(ix+.5)/side
    p["source_width_cm"]=1./side
    p["source_volume_cm3"]=1./side**3
    p["grid_id"]=np.arange(len(ix))
    p["density_g_cm3"]=np.where(ix[:,0]<side//2,2.,4.)
    p["temperature_K"]=1e6
    p["velocity_km_s"]=[1,-2,3]
    p["sigma_subgrid_1d_km_s"]=np.nan
    c=np.repeat(p[:,None],8,axis=1)
    off=np.asarray(list(np.ndindex(2,2,2)))
    c["source_center_cm"]+=(off[None,:,:]-.5)/(2*side)
    c["source_width_cm"]/=2
    c["source_volume_cm3"]/=8
    c["level"]=1
    c["grid_id"]+=len(p)
    c["local_cell_id"]=np.arange(8)
    c["density_g_cm3"]+=np.where(off[:,0]==0,-1.,1.)
    # Grey optical proxy is deliberately manufactured, threshold separates
    # the opaque half at every pilot resolution. Real coefficients supplied
    # by caller, not a new physical opacity model.
    score=p["density_g_cm3"]/3.
    refined,receipt=refine_resolved_parents(p,c,score,split_budget=len(p)//2)
    assert receipt["split"]==len(p)//2
    for key in ("source_volume_cm3",):
        np.testing.assert_allclose(refined[key].sum(),p[key].sum(),rtol=2e-12)
    np.testing.assert_allclose(np.dot(refined["source_volume_cm3"],refined["density_g_cm3"]),
                               np.dot(p["source_volume_cm3"],p["density_g_cm3"]),rtol=2e-12)
    rng=np.random.default_rng(912)
    return refined[rng.permutation(len(refined))],receipt


def rays_fixture():
    return (Ray([-1,.31,.42],[1,0,0],3),Ray([2,.31,.42],[-1,0,0],3),
            Ray([-.5,-.5,-.5],[1,1,1],3),Ray([.5,-1,.25],[0,1,0],3),
            Ray([1,-1,.25],[0,1,0],3),Ray([-1,.2,.2],[1,0,0],1.75))


def provider(ids,rows):
    rho=rows["density_g_cm3"]
    return np.c_[rho,rho*np.where(rows["source_center_cm"][:,0]<.5,.25,.5)]


def native_proxy(ids,rows):
    # Explicit manufactured opacity probe, NOT a CHIANTI ionic population.
    n=rows["density_g_cm3"]/1.67262192369e-24
    return np.c_[n,.25*n]


def spectrum(groups,native=False):
    s=np.r_[0.,np.geomspace(1e-8,1e3,groups-1)]
    sigma=np.stack((s,s[::-1]*.37))
    if native:sigma*=1e-22
    q=np.linspace(1.,2.,groups)
    e=q*np.geomspace(13.6,1360.,groups)*1.602176634e-12
    return sigma,q,e


def stage(args):
    if not 2<=args.side<=32 or args.side%2:raise ValueError("even pilot side 2..32")
    rows,ref=adaptive_fixture(args.side)
    t=time.perf_counter()
    meta=build_catalog(args.catalog,((i,rows[i:i+args.batch_rows]) for i in range(0,len(rows),args.batch_rows)),
      source_sha256=hashlib.sha256(rows.tobytes()).hexdigest(),left_cm=[0]*3,right_cm=[1]*3,
      root_shape=[args.side]*3,max_level=1,expected_rows=len(rows),batch_rows=args.batch_rows,
      selection="m12112 resolved-child fixture")
    result=dict(meta=meta,refinement=ref,stage_s=time.perf_counter()-t)
    _atomic_json(Path(args.report),result)
    print(json.dumps(result,indent=2))


def run(args):
    from mpi4py import MPI
    comm=MPI.COMM_WORLD
    meta=open_catalog(args.catalog,verify_database=False)
    native=meta["selection"]!="m12112 resolved-child fixture"
    if native and not args.ray_json:raise ValueError("native probe requires --ray-json")
    rays=tuple(Ray(**r) for r in json.loads(Path(args.ray_json).read_text())) if native else rays_fixture()
    if not 2<=args.groups<=4096 or len(rays)>64:raise ValueError("pilot group/ray cap")
    sig,q,e=spectrum(args.groups,native)
    if not math.isfinite(args.opacity_scale) or args.opacity_scale<=0:raise ValueError("opacity scale")
    sig*=args.opacity_scale
    results=[dict(tiles=[]) for _ in rays]
    def sink(i,tile):
        # Pilot report only: bounded by capped rays/groups. Operator itself
        # streams and need not retain all tiles.
        r=results[i]
        keys=("known_column","segment_ids","complete","material_length_cm","unknown_length_cm","intersected_ranks")
        if not r["tiles"]:
            r.update({k:(tile[k].tolist() if isinstance(tile[k],np.ndarray) else tile[k]) for k in keys})
        record={k:np.asarray(tile[k]).tolist() for k in ("known_tau","photon_out","energy_out","photon_absorbed","energy_absorbed")}
        for k,v in record.items():
            record[k]=[float(x) if np.isfinite(x) else None for x in v]
        record.update(start=tile["start"],stop=tile["stop"])
        r["tiles"].append(record)
    t0=time.perf_counter()
    reports=distributed_shielding(comm,args.catalog,args.cache,rays,native_proxy if native else provider,
                    sig,q,e,sink,ray_batch=args.ray_batch,group_tile=args.group_tile,
                    max_segments=args.max_segments,max_work_bytes=args.max_work_bytes)
    elapsed=time.perf_counter()-t0
    rss=comm.gather(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,root=0)
    if comm.rank!=0:return
    audit=dict(status="COMPLETE",mode="catalog manufactured opacity probe" if native else "adaptive manufactured fixture",
               catalog_sha256=meta["database_sha256"],ranks=comm.size,groups=args.groups,group_tile=args.group_tile,
               ray_batch=args.ray_batch,results=results,rank_reports=reports,rank_rss_kib=rss,
               wall_s=elapsed,ray_sha256=_ray_key(rays),opacity_scale=args.opacity_scale,
               spectral_sha256=hashlib.sha256(sig.tobytes()+q.tobytes()+e.tobytes()).hexdigest())
    if not native:
        rows,ref=adaptive_fixture(meta["root_shape"][0])
        mesh=_mesh(np.arange(len(rows)),rows,meta)
        index=LeafIndex(mesh)
        den=provider(mesh.ids,rows)
        maxerr=0.
        for ray,r in zip(rays,results):
            path=trace_ray(index,ray)
            column=integrate_column(path,CellField(mesh,den)).total
            # Independent original full-mesh ray tracing above; formal
            # transfer on only the intersected rows avoids a full leaf x
            # group matrix in the reference campaign.
            pr=path.rows
            if len(pr):
                pm=LeafMesh(mesh.domain_left_cm,mesh.domain_right_cm,mesh.root_shape,
                            mesh.levels[pr],mesh.indices[pr],mesh.ids[pr],allow_holes=True)
                pp=trace_ray(LeafIndex(pm),ray)
                np.testing.assert_array_equal(pp.ids,path.ids)
                legacy_out=formal_transfer(pp,CellField(pm,den[pr]@sig),q).outgoing
            else:
                legacy_out=q.copy()
            expected=column@sig
            actual=np.concatenate([t["known_tau"] for t in r["tiles"]])
            out=np.concatenate([t["photon_out"] for t in r["tiles"]])
            en=np.concatenate([t["energy_out"] for t in r["tiles"]])
            absorbed=np.concatenate([t["photon_absorbed"] for t in r["tiles"]])
            ae=np.concatenate([t["energy_absorbed"] for t in r["tiles"]])
            np.testing.assert_array_equal(r["segment_ids"],path.ids)
            np.testing.assert_allclose(r["known_column"],column,rtol=2e-12,atol=0)
            np.testing.assert_allclose(actual,expected,rtol=2e-12,atol=0)
            np.testing.assert_allclose(out,legacy_out,rtol=2e-12,atol=1e-300)
            np.testing.assert_allclose(en,e*np.exp(-expected),rtol=2e-12,atol=1e-300)
            maxerr=max(maxerr,float(np.max(abs(out+absorbed-q)/q)),float(np.max(abs(en+ae-e)/e)))
        np.testing.assert_allclose(results[0]["known_column"],[3,1.25],rtol=2e-12)
        np.testing.assert_allclose(results[1]["known_column"],[3,1.25],rtol=2e-12)
        assert ref["split"]>0
        if comm.size>1:assert any(r["intersected_ranks"]>1 for r in results)
        audit.update(analytic_gate="PASS",serial_reference_gate="PASS",refinement=ref,
                     max_relative_photon_energy_closure=maxerr,
                     cross_owner_rays=sum(r["intersected_ranks"]>1 for r in results))
    else:
        audit["scope"]="Partial selected material only; missing geometry unknown, no physical opacity or full-sightline claim."
    _atomic_json(Path(args.report),audit)
    print(json.dumps({k:v for k,v in audit.items() if k!="results"},indent=2))


def verify_native(args):
    """Small direct raw-snapshot geometry reference for the proxy opacity pilot."""
    import h5py
    from chianti_tools.synth.readers import blackholeweather as bhw
    m=open_catalog(args.catalog)
    start,stop=m["selection"]
    if not 0<stop-start<=65536:raise ValueError("native reference pilot cap")
    if sha256_file(args.snapshot)!=m["source_sha256"]:raise ValueError("snapshot identity")
    with h5py.File(args.snapshot,"r") as f:
        hdr=bhw._header(f)
        raw=np.asarray(f["members"].fields(DTYPE.names)[start:stop],dtype=DTYPE)
        bhw._validate(raw,hdr)
    rays=tuple(Ray(**r) for r in json.loads(Path(args.ray_json).read_text()))
    d=json.loads(Path(args.mpi_report).read_text())
    if (d["status"]!="COMPLETE" or d["catalog_sha256"]!=m["database_sha256"]
            or d["ray_sha256"]!=_ray_key(rays) or len(d["results"])!=len(rays)):
        raise ValueError("native MPI report identity")
    sig,q,e=spectrum(d["groups"],True);sig*=d["opacity_scale"]
    if d["spectral_sha256"]!=hashlib.sha256(sig.tobytes()+q.tobytes()+e.tobytes()).hexdigest():
        raise ValueError("native spectral identity")
    ids=np.arange(start,stop,dtype=np.int64)
    mesh=_mesh(ids,raw,m);index=LeafIndex(mesh)
    den=native_proxy(ids,raw)
    unknown=complete=0
    for ray,r in zip(rays,d["results"]):
        path=trace_ray(index,ray)
        np.testing.assert_array_equal(r["segment_ids"],path.ids)
        col=integrate_column(path,CellField(mesh,den)).total
        np.testing.assert_allclose(r["known_column"],col,rtol=2e-12,atol=0)
        np.testing.assert_allclose(r["material_length_cm"],path.material_length_cm,rtol=2e-12,atol=0)
        np.testing.assert_allclose(r["unknown_length_cm"],path.vacuum_length_cm,rtol=2e-12,atol=0)
        tau=col@sig
        vals=lambda k:np.concatenate([t[k] for t in r["tiles"]])
        np.testing.assert_allclose(vals("known_tau"),tau,rtol=2e-12,atol=0)
        if path.vacuum_length_cm>0:
            if r["complete"] or any(x is not None for k in ("photon_out","energy_out","photon_absorbed","energy_absorbed") for x in vals(k)):
                raise ValueError("unknown geometry treated as transparent")
            unknown+=1
        else:
            if not r["complete"]:raise ValueError("complete selected ray flagged unknown")
            np.testing.assert_allclose(vals("photon_out"),q*np.exp(-tau),rtol=2e-12,atol=1e-300)
            np.testing.assert_allclose(vals("energy_out"),e*np.exp(-tau),rtol=2e-12,atol=1e-300)
            np.testing.assert_allclose(vals("photon_out")+vals("photon_absorbed"),q,rtol=2e-12)
            np.testing.assert_allclose(vals("energy_out")+vals("energy_absorbed"),e,rtol=2e-12,atol=0)
            complete+=1
    if not complete or not unknown:raise ValueError("pilot must exercise both complete and incomplete paths")
    audit=dict(status="PASS_NATIVE_PROXY",rows=len(raw),complete_rays=complete,unknown_rays=unknown,
               catalog_sha256=m["database_sha256"],ray_sha256=_ray_key(rays),
               scope="manufactured opacity, direct raw native geometry; no physical ionization claim")
    _atomic_json(Path(args.report),audit)
    print(json.dumps(audit,indent=2))


def compare(args):
    a=json.loads(Path(args.reference).read_text());b=json.loads(Path(args.candidate).read_text())
    if any(a[k]!=b[k] for k in ("catalog_sha256","ray_sha256","groups")) or a["status"]!="COMPLETE" or b["status"]!="COMPLETE":
        raise ValueError("report identity")
    scale=b["opacity_scale"]/a["opacity_scale"]
    for x,y in zip(a["results"],b["results"],strict=True):
        if x["segment_ids"]!=y["segment_ids"] or x["complete"]!=y["complete"]:
            raise ValueError("ordered geometry parity")
        np.testing.assert_allclose(x["known_column"],y["known_column"],rtol=2e-12,atol=0)
        for k in ("known_tau","photon_out","energy_out","photon_absorbed","energy_absorbed"):
            l=np.concatenate([t[k] for t in x["tiles"]])
            r=np.concatenate([t[k] for t in y["tiles"]])
            if k=="known_tau":np.testing.assert_allclose(l*scale,r,rtol=2e-12,atol=0)
            elif scale==1:
                if not x["complete"]:
                    if any(v is not None for v in l) or any(v is not None for v in r):raise ValueError("unknown parity")
                else:np.testing.assert_allclose(l,r,rtol=2e-12,atol=1e-300)
    built=sum(r["cache_built"] for r in b["rank_reports"])
    reused=sum(r["cache_reused"] for r in b["rank_reports"])
    if args.require_reuse and (built or not reused):raise ValueError("cache reuse gate")
    result=dict(status="PASS",reference_ranks=a["ranks"],candidate_ranks=b["ranks"],
                opacity_scale_ratio=scale,cache_built=built,cache_reused=reused,
                ordered_ids_columns_and_tau="PASS",same_opacity_spectral_parity="PASS" if scale==1 else "NOT_APPLICABLE")
    _atomic_json(Path(args.report),result)
    print(json.dumps(result,indent=2))


def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest="cmd",required=True)
    s=sub.add_parser("stage");s.add_argument("--catalog",required=True);s.add_argument("--report",required=True)
    s.add_argument("--side",type=int,default=8);s.add_argument("--batch-rows",type=int,default=128)
    s.set_defaults(func=stage)
    r=sub.add_parser("run");r.add_argument("--catalog",required=True);r.add_argument("--cache",required=True)
    r.add_argument("--report",required=True);r.add_argument("--ray-json")
    r.add_argument("--groups",type=int,default=934);r.add_argument("--group-tile",type=int,default=31)
    r.add_argument("--ray-batch",type=int,default=3);r.add_argument("--max-segments",type=int,default=65536)
    r.add_argument("--max-work-bytes",type=int,default=128*1024**2)
    r.add_argument("--opacity-scale",type=float,default=1.)
    r.set_defaults(func=run)
    v=sub.add_parser("verify-native")
    for name in ("snapshot","catalog","ray-json","mpi-report","report"):v.add_argument("--"+name,required=True)
    v.set_defaults(func=verify_native)
    c=sub.add_parser("compare")
    for name in ("reference","candidate","report"):c.add_argument("--"+name,required=True)
    c.add_argument("--require-reuse",action="store_true");c.set_defaults(func=compare)
    args=p.parse_args();args.func(args)

if __name__=="__main__":main()
