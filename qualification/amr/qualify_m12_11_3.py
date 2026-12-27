#!/usr/bin/env python3
"""M12.11.3 fixed-T distributed 112-stage qualification; accepted kits reused."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import time
import numpy as np

from chianti_tools.rt.amr_ownership import build_catalog,open_catalog,_atomic_json,sha256_file,_digest
from chianti_tools.rt.amr_batched_equilibrium import BatchedEquilibrium,accepted_extension,compare_shards
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.electron_rates import ElectronRateTable
from qualify_m12_11_2 import adaptive_fixture

ROOT=Path(__file__).resolve().parents[2]
AB=np.array([1,.1,2.7e-4,7e-5,4.9e-4,8.5e-5,4e-5,3.2e-5,1.3e-5,3.2e-5])
JUMPS=((6,0,2),(8,1,3),(26,3,6))


def fixture_table():
    t=np.geomspace(1e4,1e8,33)
    ns=WARM_LAYOUT.nstages
    c=np.zeros((len(t),ns));rr=c.copy();dr=c.copy();tr=c.copy()
    for z in WARM_LAYOUT.atomic_numbers:
        a=WARM_LAYOUT.stage_index(z,0)
        q=np.arange(z)
        c[:,a:a+z]=1e-11*(t[:,None]/1e6)**.25/(1+q)
        rr[:,a+1:a+z+1]=3e-12*(t[:,None]/1e6)**(-.15)*(1+.1*q)
        if z>1:dr[:,a+1:a+z]=1e-13*(t[:,None]/1e6)**.1
        if z in (6,26):tr[:,a+1:a+z+1]=1.3*(rr[:,a+1:a+z+1]+dr[:,a+1:a+z+1])
    c[0, WARM_LAYOUT.stage_index(8,0)]=0 # exercise zero endpoint interpolation
    return ElectronRateTable(WARM_LAYOUT,t,c,rr,dr,"manufactured M12.11.3 numerical fixture; not atomic data",tr)


def fixture_provider(mode):
    def provider(ids,rows):
        nh=rows["density_g_cm3"]*1e3
        n=len(ids);g=np.zeros((n,WARM_LAYOUT.nstages));j=np.zeros((n,len(JUMPS)))
        if mode=="pie":
            factor=(.3+rows["source_center_cm"][:,0])*1e-8
            for z in WARM_LAYOUT.atomic_numbers:
                a=WARM_LAYOUT.stage_index(z,0);g[:,a:a+z]=factor[:,None]/(1+np.arange(z))
            j[:]=factor[:,None]*np.array([.02,.01,.005])
        return ids,nh,g,j,ids%97!=0
    return provider


def stage(args):
    if not 2<=args.side<=32 or args.side%2:raise ValueError("even pilot side")
    rows,ref=adaptive_fixture(args.side)
    k=np.arange(len(rows))
    rows["temperature_K"]=10.**(4+4*(k%101)/100)
    rows["temperature_K"][k%113==0]=1e3
    rows["temperature_K"][k%127==0]=1e9
    m=build_catalog(args.catalog,((i,rows[i:i+args.batch_rows]) for i in range(0,len(rows),args.batch_rows)),
       source_sha256=hashlib.sha256(rows.tobytes()).hexdigest(),left_cm=[0]*3,right_cm=[1]*3,
       root_shape=[args.side]*3,max_level=1,expected_rows=len(rows),batch_rows=args.batch_rows,
       selection="m12113 manufactured equilibrium fixture")
    _atomic_json(Path(args.report),dict(meta=m,refinement=ref))
    print(json.dumps(dict(meta=m,refinement=ref),indent=2))


def load_inputs(inputs,catalog_meta,mode,atomic,extension):
    # Authenticate existing accepted reference/direct-input kit, no run.py
    # import (which pins OMP threads), no rate calculation or atomic refit.
    sys.path.insert(0,str(ROOT/"examples/bhw_uniform64"))
    from prepare_inputs import verify_inputs,manifest
    from chianti_tools.synth.readers._common import PC
    inputs=Path(inputs)
    receipts=verify_inputs(inputs)
    f=json.loads((inputs/"prepared.json").read_text())
    g=json.loads((inputs/"illumination.json").read_text())
    r=json.loads((inputs/"rate_report.json").read_text())
    if f["snapshot_sha256"]!=catalog_meta["source_sha256"] or g["snapshot_sha256"]!=f["snapshot_sha256"]:
        raise ValueError("input kit snapshot identity")
    layout=r["layout"]
    if tuple(layout["atomic_numbers"])!=WARM_LAYOUT.atomic_numbers or tuple(layout["offsets"])!=WARM_LAYOUT.offsets:
        raise ValueError("accepted packed layout")
    ab=np.asarray(layout["abundance_per_H"],float)
    mass=float(f["composition"]["mass_per_hydrogen_g"])
    if not math.isfinite(mass) or mass<=0:raise ValueError("adopted composition")
    np.testing.assert_array_equal(ab,[f["composition"]["abundances"][str(z)] for z in WARM_LAYOUT.atomic_numbers])
    with np.load(inputs/"electron_rates.npz",allow_pickle=False) as z:
        if len(z["temperature_K"])!=801:raise ValueError("accepted 801-node inventory")
        table=ElectronRateTable(WARM_LAYOUT,z["temperature_K"],z["collisional"],z["rr"],z["dr"],
                                "authenticated accepted 801-node table; "+receipts["electron_rates.npz"],z["total"])
    with np.load(inputs/"radiation.npz",allow_pickle=False) as z:
        adj=z["adjacent"].copy();jump=z["jump"].copy();keys=tuple(map(tuple,z["jumps"].tolist()))
    if adj.shape!=(WARM_LAYOUT.nstages,) or jump.shape!=(len(keys),) or not np.isfinite(adj).all() or not np.isfinite(jump).all() or np.any(adj<0) or np.any(jump<0):
        raise ValueError("accepted factorized branch arrays")
    source=g["source"];origin=np.asarray(source["position_pc"])*PC;radius=float(source["inner_radius_pc"])*PC
    if _digest(source)!=g["source_sha256"]:raise ValueError("illumination source identity")
    # Explicitly no CX/FS10, no feedback, no reclassification of absorption.
    def provider(ids,rows):
        nh=rows["density_g_cm3"]/mass
        n=len(ids)
        if mode=="cie":return ids,nh,np.zeros((n,len(adj))),np.zeros((n,len(keys))),np.ones(n,bool)
        delta=np.abs(rows["source_center_cm"]-origin)
        half=rows["source_width_cm"]*.5
        near=np.linalg.norm(np.maximum(delta-half,0),axis=1)
        r=np.linalg.norm(delta,axis=1)
        ok=near>radius*(1+8*np.finfo(float).eps)
        dilution=np.full(n,np.nan);dilution[ok]=(1/r[ok])**2/(4*np.pi)
        return ids,nh,dilution[:,None]*adj,dilution[:,None]*jump,ok
    ident=dict(mode=mode,field="dark CIE" if mode=="cie" else "accepted factorized unattenuated branch-only PG1211+143",
               source_sha256=g["source_sha256"],input_hashes={k:receipts[k] for k in ("prepared.json","illumination.json","rate_report.json","electron_rates.npz","radiation.npz")},
               mass_per_H=mass,no_CX=True,no_FS10=True,no_feedback=True)
    ext=None;ext_identity=None
    if extension:
        if atomic is None:raise ValueError("--atomic-root required with --accepted-extension")
        atomic=Path(atomic);am=atomic/"RESTORED-DATA-SHA256.json"
        if sha256_file(am)!=manifest()["restored_manifest_sha256"]:
            raise ValueError("restored atomic manifest identity")
        for k,v in json.loads(am.read_text())["files"].items():
            if sha256_file(atomic/k)!=v["sha256"]:raise ValueError("restored atomic data identity")
        ext=accepted_extension(atomic,table,ab)
        ext_identity=dict(policy="accepted M12.10.4 extension; explicit element codes",manifest_sha256=sha256_file(am))
    return table,ab,keys,provider,ident,ext,ext_identity


def run(args):
    from mpi4py import MPI
    from chianti_tools.rt.amr_batched_equilibrium import run_catalog
    comm=MPI.COMM_WORLD
    m=open_catalog(args.catalog,verify_database=False)
    if m["selection"]=="m12113 manufactured equilibrium fixture":
        table=fixture_table();ab=AB;keys=JUMPS;provider=fixture_provider(args.mode)
        ident=dict(mode=args.mode,field="manufactured numerical rates",mask="ids mod 97",no_atomic_claim=True)
        ext=extid=None
        if args.inputs or args.accepted_extension:raise ValueError("manufactured fixture cannot use physical inputs")
    else:
        if not args.inputs:raise ValueError("native run requires existing accepted input kit")
        table,ab,keys,provider,ident,ext,extid=load_inputs(args.inputs,m,args.mode,args.atomic_root,args.accepted_extension)
    solver=BatchedEquilibrium(table,ab,keys,library=args.library,threads=args.threads,batch_rows=args.batch_rows,
            max_work_bytes=args.max_work_bytes,extension=ext,extension_identity=extid)
    report=run_catalog(comm,args.catalog,args.out,solver,provider,provider_identity=ident)
    if comm.rank==0:print(json.dumps(report,indent=2))


def compare(args):
    d=compare_shards(args.reference,args.candidate)
    _atomic_json(Path(args.report),d);print(json.dumps(d,indent=2))


def verify_native(args):
    """Raw native identities all rows; independently solve bounded samples."""
    import h5py
    from chianti_tools.synth.readers import blackholeweather as bhw
    from chianti_tools.rt.amr_ownership import DTYPE
    from chianti_tools.rt.equilibrium import solve_equilibrium
    from chianti_tools.rt.amr_batched_equilibrium import RATE_OUTSIDE,RADIATION_UNKNOWN,UNKNOWN_CODE,table_digest
    from chianti_tools.rt.coupled import reaction_residual
    m=open_catalog(args.catalog)
    start,stop=m["selection"]
    if not 0<stop-start<=65536:raise ValueError("native reference cap")
    if sha256_file(args.snapshot)!=m["source_sha256"]:raise ValueError("snapshot identity")
    report=json.loads((Path(args.run)/"REPORT.json").read_text())
    if report["status"]!="COMPLETE" or report["identity"]["catalog"]!=m["database_sha256"] or report["rows"]!=stop-start:
        raise ValueError("native population report identity")
    table,ab,keys,provider,ident,ext,extid=load_inputs(args.inputs,m,args.mode,args.atomic_root,args.accepted_extension)
    identity=report["identity"]
    if (ident!=identity["provider"] or table_digest(table)!=identity["solver"]["rate_sha256"]
            or extid!=identity["solver"]["extension"] or list(map(list,keys))!=identity["solver"]["jumps"]):
        raise ValueError("native rate/source identity")
    from chianti_tools.rt.native import native_rt_status
    if native_rt_status(args.library)["library_sha256"]!=identity["solver"]["native_abi"]:
        raise ValueError("native library identity")
    with h5py.File(args.snapshot,"r") as f:
        hdr=bhw._header(f)
        raw=np.asarray(f["members"].fields(DTYPE.names)[start:stop],dtype=DTYPE)
        bhw._validate(raw,hdr)
    seen=np.zeros(len(raw),bool);sampled=solved=unknown=0
    maxf=maxne=maxres=0.
    for chunk in range(m["chunks"]):
        p=Path(args.run)/f"chunk-{chunk:012d}.npz"
        receipt=json.loads(p.with_suffix(".json").read_text())
        if receipt["run"]!=_digest(identity) or receipt["chunk"]!=chunk or receipt["sha256"]!=sha256_file(p):
            raise ValueError("population shard identity")
        with np.load(p,allow_pickle=False) as z:
            ids=z["ids"];idx=ids-start
            if len(ids)!=receipt["rows"] or np.any(idx<0) or np.any(idx>=len(raw)) or len(np.unique(idx))!=len(idx) or np.any(seen[idx]):
                raise ValueError("native ID ownership")
            seen[idx]=True;rr=raw[idx]
            T=rr["temperature_K"]
            _,nh,g,j,ok=provider(ids,rr)
            np.testing.assert_array_equal(T,z["temperature_K"])
            np.testing.assert_array_equal(nh,z["hydrogen_density_cm3"])
            outside=(T<table.temperature_K[0])|(T>table.temperature_K[-1])
            reason=np.zeros(len(ids),np.uint8);reason[~ok]|=RADIATION_UNKNOWN
            if ext is None:reason[outside]|=RATE_OUTSIDE
            np.testing.assert_array_equal(reason,z["reason"])
            f=z["fractions"];ne=z["electron_density_cm3"];code=z["rate_code"]
            unknown+=int(np.count_nonzero(reason));solved+=int(np.count_nonzero(reason==0))
            if (not np.isnan(f[reason!=0]).all() or not np.isnan(ne[reason!=0]).all()
                    or np.any(code[reason!=0]!=UNKNOWN_CODE) or np.any(code[(reason==0)&~outside]!=0)
                    or not np.isfinite(f[reason==0]).all() or not np.isfinite(ne[reason==0]).all()):
                raise ValueError("native population support")
            # Sample first and last solved rows in each owned chunk;
            # direct raw input, legacy Python interpolation, native solve.
            for extended in (False,True):
                use=np.flatnonzero((reason==0)&(outside==extended))
                if not len(use):continue
                use=np.unique(use[[0,-1]])
                if extended:
                    c,r,codes=ext(T[use]);np.testing.assert_array_equal(code[use],codes)
                else:c,r=table.evaluate_balance(T[use])
                eq=solve_equilibrium(table.layout,T[use],nh[use],ab,c,r,photoionization_s=g[use],
                    upward_jumps=keys,jump_rates_s=j[use] if keys else None,library=args.library,threads=1,tolerance=1e-13)
                res=reaction_residual(eq.state,eq.electron_density_cm3,c,r,g[use],keys,j[use],(),np.empty((len(use),0)))
                if np.any(res>1e-9):raise ValueError("independent native stationarity")
                np.testing.assert_allclose(f[use],eq.state.fractions,rtol=3e-10,atol=1e-300)
                np.testing.assert_allclose(ne[use],eq.electron_density_cm3,rtol=3e-10,atol=1e-300)
                maxf=max(maxf,float(np.max(abs(f[use]-eq.state.fractions))))
                nn=eq.electron_density_cm3
                maxne=max(maxne,float(np.max(np.divide(abs(ne[use]-nn),np.maximum(ne[use],nn),out=np.zeros_like(nn),where=np.maximum(ne[use],nn)>0))))
                maxres=max(maxres,float(np.max(res)));sampled+=len(use)
    if not seen.all() or not sampled or solved!=report["solved"] or unknown!=report["unknown"]:
        raise ValueError("native cover/support/sample closure")
    audit=dict(status="PASS_NATIVE_FIXED_T",mode=args.mode,rows=len(raw),solved=solved,unknown=unknown,
               sampled=sampled,raw_row_identity=True,max_absolute_fraction_difference=maxf,
               max_relative_ne_difference=maxne,max_independent_stationarity=maxres,
               catalog_sha256=m["database_sha256"],scope="fixed-temperature prescribed field; no opacity feedback")
    _atomic_json(Path(args.report),audit);print(json.dumps(audit,indent=2))


def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest="cmd",required=True)
    s=sub.add_parser("stage")
    s.add_argument("--catalog",required=True);s.add_argument("--report",required=True)
    s.add_argument("--side",type=int,default=8);s.add_argument("--batch-rows",type=int,default=512)
    s.set_defaults(func=stage)
    r=sub.add_parser("run")
    for k in ("catalog","out","library"):r.add_argument("--"+k,required=True)
    r.add_argument("--mode",choices=("pie","cie"),default="pie")
    r.add_argument("--threads",type=int,default=1);r.add_argument("--batch-rows",type=int,default=128)
    r.add_argument("--max-work-bytes",type=int,default=128*1024**2)
    r.add_argument("--inputs");r.add_argument("--atomic-root");r.add_argument("--accepted-extension",action="store_true")
    r.set_defaults(func=run)
    c=sub.add_parser("compare")
    for k in ("reference","candidate","report"):c.add_argument("--"+k,required=True)
    c.set_defaults(func=compare)
    v=sub.add_parser("verify-native")
    for k in ("snapshot","catalog","inputs","library","run","report"):v.add_argument("--"+k,required=True)
    v.add_argument("--mode",choices=("pie","cie"),default="pie")
    v.add_argument("--atomic-root");v.add_argument("--accepted-extension",action="store_true")
    v.set_defaults(func=verify_native)
    args=p.parse_args();args.func(args)

if __name__=="__main__":main()
