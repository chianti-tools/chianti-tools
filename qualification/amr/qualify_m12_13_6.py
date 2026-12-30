"""Only new M12.13.6 gates: independent columns, matched workload and restart."""
import argparse,json,os,sys,time,subprocess
from pathlib import Path
import numpy as np
from chianti_tools.rt import EnergyGrid,RedistributionKernel,SlabColumn,run_slab_columns
from chianti_tools.rt.slab_batch import _solve,estimate_column_bytes
from chianti_tools.rt.amr_scattering import C_CM_S

def fixture(n,g,count=1):
    grid=EnergyGrid(np.linspace(5,45,g+1));e=(grid.edges_eV[1:]+grid.edges_eV[:-1])/2
    de=40/g;x=(np.arange(n)+.5)/n;L=1e12
    low=e<15;hi=e>25
    p=low*(1+.04*(e-10));p=p/p.sum()
    K=np.eye(g);K[:,hi]*=.6;K[:,hi]+=.4*p[:,None]
    Y=np.zeros((g,g));Y[:,hi]=1.3*p[:,None]
    k=RedistributionKernel(grid,e,K,Y,"passive","M12136 manufactured fixed bands")
    cols=[]
    for i in range(count):
        f=1+.06*(i%7);a=f*(.24+.12*x[:,None])*(1+.2*np.sin(e/13))/L
        s=f*(.50+.30*x[:,None]**2)*(1+.3*np.cos(e/18))/L
        em=(.06+.04*x[:,None])*(1+.2*np.cos(e/10))*de/L
        left=(.4+.7*np.exp(-((e-32)/9)**2))*de*f
        right=.13*left[::-1]
        cols.append(SlabColumn(f"column-{i:05}",L,a,s,em,left,right))
    return k,cols

def receipt(d,i):
    return json.loads((d/f"{i:06}.json").read_text())["payload"]["result"]

def scaled(r,coarse=16):
    scale=r["energy"]["incoming_energy_flux"]+r["energy"]["intrinsic_emitted_energy_flux"]
    v=[np.array(list(r["energy"].values()))/scale,
       np.array(r["normal_force_by_process"])*C_CM_S/scale]
    for key in ("left_escape_energy_by_group","right_escape_energy_by_group"):
        a=np.array(r[key]);v.append(a.reshape(coarse,-1).sum(1)/scale)
    return np.concatenate(v)

def closure(r):
    # external photon closure can be signed exchange (yields != 1); the ledger
    # residual, not photon count conservation of reprocessing, is checked.
    c=max(abs(x) for x in r["closure"].values())
    if c>5e-9:raise AssertionError(("closure",c,r["closure"]))
    return c

def convergence(lib):
    out={}
    for key,levels,gate in [
        ("spatial",[(8,32,32),(16,32,32),(32,32,32)],2e-3),
        ("angular",[(32,32,8),(32,32,16),(32,32,32),(32,32,64)],5e-3),
        ("frequency",[(32,16,32),(32,32,32),(32,64,32)],2e-3)]:
        vals=[];cs=[]
        for n,g,o in levels:
            k,c=fixture(n,g);r,_,_=_solve((c[0],k,o,1e-12,10000,estimate_column_bytes(n,g,o),lib,1))
            vals.append(scaled(r));cs.append(closure(r))
        errors=[float(np.max(abs(b-a))) for a,b in zip(vals,vals[1:])]
        if not (errors[-1]<gate and errors[-1]<errors[0]):raise AssertionError((key,errors,gate))
        out[key]=dict(levels=levels,successive_max_scaled_difference=errors,gate=gate,max_closure=max(cs))
        print("PASS_CONVERGENCE",key,errors,flush=True)
    return out

def parity(base,other,n):
    maxdiff=0.;maxclosure=0.
    for i in range(n):
        a=receipt(base,i);b=receipt(other,i)
        assert a["column_id"]==b["column_id"]
        norm=a["energy"]["incoming_energy_flux"]+a["energy"]["intrinsic_emitted_energy_flux"]
        for key in ("left_escape_energy_by_group","right_escape_energy_by_group","energy","normal_force_by_process_group","normal_force_by_process","normal_force","pressure_boundary_by_group"):
            x,y=a[key],b[key]
            if isinstance(x,dict):x,y=list(x.values()),list(y.values())
            f=C_CM_S if "force" in key or "pressure" in key else 1
            maxdiff=max(maxdiff,float(np.max(abs(np.array(x)-np.array(y)))*f/norm))
        maxclosure=max(maxclosure,closure(b))
    assert maxdiff<2e-11,maxdiff
    return maxdiff,maxclosure

def performance(lib,root,n=96,g=48,count=16):
    root.mkdir();k,c=fixture(n,g,count);rows=[]
    configs=[(1,1),(2,1),(4,1),(1,2),(1,4)]
    for w,t in configs:
        dest=root/f"bench-{w}-{t}"
        a=run_slab_columns(dest,k,c,library=lib,workers=w,native_threads=t,order=24,max_workspace_bytes=512*1024**2)
        diff,cl=parity(root/"bench-1-1",dest,len(c))
        assert a["computed"]==len(c) and a["reused"]==0
        a.update(parity=diff,max_closure=cl,output_bytes=sum(p.stat().st_size for p in dest.glob("*.json")))
        a["rss_upper_sum_bytes"]=a["parent_peak_rss_bytes"]+sum(a["worker_peak_rss_bytes"].values())
        assert a["estimated_active_workspace_bytes"]<=512*1024**2 and a["rss_upper_sum_bytes"]<=2*1024**3
        assert a["elapsed_seconds"]<180
        rows.append(a)
        print("PASS_MATCHED",n,g,count,w,t,a["elapsed_seconds"],a["rss_upper_sum_bytes"],diff,flush=True)
    baseline=rows[0]["elapsed_seconds"]
    for a in rows:
        a["speedup"]=baseline/a["elapsed_seconds"];a["efficiency"]=a["speedup"]/(a["workers"]*a["native_threads"])
    best=max(rows,key=lambda a:a["speedup"])
    target=1.1
    return dict(workload=dict(columns=len(c),layers=n,groups=g,order=24),rows=rows,
        speedup_target=target,speedup_target_met=best["speedup"]>=target,
        fastest=[best["workers"],best["native_threads"]],timing="one fresh end-to-end run per configuration; includes worker spawn and durable output",
        memory_gate_bytes=2*1024**3,workspace_gate_bytes=512*1024**2,wall_gate_seconds=180)

def restart(lib,root):
    k,c=fixture(8,16,6);opts=dict(library=lib,order=8)
    baseline=root/"restart-reference";dest=root/"restart-interrupted"
    run_slab_columns(baseline,k,c,**opts)
    proc=subprocess.run([sys.executable,__file__,"--library",lib,"--fault-dir",str(dest)],capture_output=True,text=True)
    assert proc.returncode!=0 and "controlled interruption" in proc.stderr
    assert len(list(dest.glob("[0-9]*.json")))==2 and not (dest/"complete.json").exists()
    (dest/".pending-abandoned").write_bytes(b"incomplete")
    res=run_slab_columns(dest,k,c,workers=2,**opts)
    assert res["reused"]==2 and res["computed"]==4
    assert all((dest/f"{i:06}.json").read_bytes()==(baseline/f"{i:06}.json").read_bytes() for i in range(6))
    noop=run_slab_columns(dest,k,c,**opts);assert noop["computed"]==0 and noop["reused"]==6
    p=dest/"000000.json";old=p.read_bytes();p.write_bytes(old+b"x")
    try:run_slab_columns(dest,k,c,**opts)
    except ValueError:pass
    else:raise AssertionError("corrupt receipt accepted")
    p.write_bytes(old)
    try:run_slab_columns(dest,k,c,**(opts|{"order":16}))
    except ValueError:pass
    else:raise AssertionError("changed controls accepted")
    print("PASS_RESTART two durable receipts reused; four recomputed; byte exact; corrupt/foreign refused",flush=True)
    return dict(subprocess_exit=proc.returncode,committed_before_failure=2,resume=res,noop=noop,identical=True,
        corrupt_rejected=True,changed_controls_rejected=True,abandoned_temp_ignored=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--library",required=True);p.add_argument("--report");p.add_argument("--fault-dir");a=p.parse_args()
    lib=str(Path(a.library).resolve(strict=True))
    if a.fault_dir:
        k,c=fixture(8,16,6);run_slab_columns(a.fault_dir,k,c,library=lib,order=8,_interrupt_after=2);return
    report=Path(a.report);root=report.parent/"runs";root.mkdir()
    r=dict(status="RUNNING",prior_science_repeated=False,native_build_repeated=False,
        affinity_cpus=len(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else os.cpu_count(),
        scope="independent static prescribed redistribution columns; not multidimensional diffuse feedback")
    def save():report.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    try:
        r["convergence"]=convergence(lib);save()
        r["restart"]=restart(lib,root);save()
        r["performance"]=performance(lib,root/"small");save()
        r["production_proxy"]=performance(lib,root/"larger",128,64,48);save()
        r["status"]="PASS_M12136_SCOPED_INDEPENDENT_COLUMNS";save()
        print(r["status"],flush=True)
    except BaseException as e:
        r["status"]="FAIL";r["error"]=repr(e);save();raise
if __name__=="__main__":main()
