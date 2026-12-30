#!/usr/bin/env python3
"""Manufactured bounded diffuse checks only; never read a physical checkpoint."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from chianti_tools.rt import LeafMesh,CellField,ObserverSources,AxialDiffuseOperator,bounded_diffuse_source
from chianti_tools.rt.diffuse_source import SCOPE
ROOT=Path(__file__).resolve().parents[2]
TOL=2e-12

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def require(x,msg):
    if not x:raise ValueError(msg)
def close(a,b,rtol=TOL,atol=0):
    np.testing.assert_allclose(a,b,rtol=rtol,atol=atol)

def evaluate(m,q,a,s,*,boundary=None,orders=256,tol=1e-12):
    q=np.asarray(q,float).reshape(m.nleaf,-1)
    names=tuple("g"+str(i) for i in range(q.shape[1]))
    src=ObserverSources(m,names,q,np.ones(q.shape,bool),"manufactured only")
    op=AxialDiffuseOperator(m)
    r=bounded_diffuse_source(op,src,CellField(m,np.broadcast_to(a,q.shape)),
                             CellField(m,np.broadcast_to(s,q.shape)),boundary_intensity=boundary,
                             max_orders=orders,tolerance=tol)
    h=r["history_power"]
    require(r["complete"].all() and np.all(h>=0),"manufactured support and positivity")
    close(h[0,0],r["source_power"]);close(h[0,1],r["boundary_power"])
    close(h[1:,0],h[:-1,4]);close(h[1:,1],0)
    inpower=h[:,0]+h[:,1];outpower=h[:,2:].sum(1)
    close(inpower,outpower)
    close(h[:,2].sum(0),r["escaped_power"].sum(0))
    close(h[:,3].sum(0),r["absorbed_cell_power"].sum(0))
    close(h[:,4].sum(0),r["scattering_event_cell_power"].sum(0))
    close(h[-1,4],r["pending_cell_power"].sum(0))
    total=r["source_power"]+r["boundary_power"]
    close(total,r["escaped_power"].sum(0)+r["absorbed_cell_power"].sum(0)+r["pending_cell_power"].sum(0))
    close(op.volume_by_direction,np.broadcast_to(m.volume_cm3,(6,m.nleaf)))
    close(r["weights_sr"].sum(),4*np.pi)
    require(np.all(r["max_local_relative_closure"]<=TOL) and np.all(r["max_generation_relative_closure"]<=TOL),
            "local and generation closure")
    ratio=np.divide(abs(r["closure_power"]),total,out=np.zeros_like(total),where=total>0)
    report=dict(status=r["status"],rows=m.nleaf,groups=len(names),orders=r["orders"],
         source_power=r["source_power"].tolist(),boundary_power=r["boundary_power"].tolist(),
         escaped_power=r["escaped_power"].sum(0).tolist(),absorbed_power=r["absorbed_cell_power"].sum(0).tolist(),
         scattering_event_power=r["scattering_event_cell_power"].sum(0).tolist(),
         pending_power=r["pending_cell_power"].sum(0).tolist(),pending_fraction=r["pending_fraction"].tolist(),
         max_local_relative_closure=float(r["max_local_relative_closure"].max()),
         max_generation_relative_closure=float(r["max_generation_relative_closure"].max()),
         max_cumulative_relative_closure=float(ratio.max()),ray_count=r["ray_count"],segment_count=r["segment_count"],
         estimated_storage_bytes=r["estimated_storage_bytes"])
    return r,report

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--report",type=Path,required=True);args=p.parse_args()
    # Byte identity only, not replaying any frozen scientific computation.
    f=ROOT/"frozen-references/v0.6.12-M12.12.4"
    entries=json.loads((f/"SHA256SUMS.json").read_text())
    require(all(sha(f/k)==v for k,v in entries.items()),"frozen M12.12.4 evidence")
    require(json.loads((f/"ACCEPTANCE.json").read_text())["status"]=="PASS_SCOPED_M12124_COMPACT_EVIDENCE","prior acceptance")
    out={}
    cube=LeafMesh.uniform([0,0,0],[1,1,1],[1,1,1])
    r,q=evaluate(cube,[2,3,4,1],[0,1,1000,1e-8],0)
    phi=np.array([1.,-np.expm1(-1.),.001,-np.expm1(-1e-8)/1e-8])
    close(r["escaped_power"].sum(0),phi*[2,3,4,1])
    close(r["absorbed_cell_power"].sum(0),[0.,3*(1-phi[1]),4*(1-phi[2]),1e-8/2-1e-16/6+1e-24/24])
    require(r["orders"]==1,"no scatter one pass")
    out["transparent_thin_thick"]=q
    r,q=evaluate(cube,[1],0,3,orders=7)
    d=1+np.expm1(-3)/3
    close(r["pending_fraction"],d**7);close(r["escaped_power"].sum(),1-d**7)
    close(r["absorbed_cell_power"],0)
    require(r["status"]=="BOUNDED_TRUNCATION","finite truncation must be explicit")
    q["analytic_pending_fraction"]=d**7;out["elastic_truncated"]=q
    r,q=evaluate(cube,[1],0,3,tol=1e-12)
    require(r["status"]=="BOUNDED_TOLERANCE","elastic tail tolerance")
    close(r["absorbed_cell_power"],0);close(r["escaped_power"].sum(),1-r["pending_fraction"][0])
    out["elastic_tolerance"]=q
    two=LeafMesh.uniform([0,0,0],[2,1,1],[2,1,1])
    a=np.array([.3,.1]);s=np.array([.6,1.7]);t=a+s;phi=-np.expm1(-t)/t
    H=np.diag(1-phi);H[0,1]=phi[1]*(-np.expm1(-t[0]))/6;H[1,0]=phi[0]*(-np.expm1(-t[1]))/6
    K=(s/t)[:,None]*H;A=(a/t)[:,None]*H;p0=np.array([2.,.5])
    expected=np.linalg.solve(np.eye(2)-K,p0)
    r,q=evaluate(two,p0,a[:,None],s[:,None],tol=1e-13)
    close(r["absorbed_cell_power"][:,0],A@expected);close(r["scattering_event_cell_power"][:,0],K@expected)
    esc=p0.sum()-(A@expected).sum();close(r["escaped_power"].sum(),esc)
    q.update(dense_reference_escape=float(esc),dense_reference_absorbed=(A@expected).tolist(),
             dense_reference_relative_escape_error=float(abs(r["escaped_power"].sum()-esc)/esc))
    out["two_cell_dense_reference"]=q
    ix=np.array([[0,0,0]]+[[i,j,k] for i in (2,3) for j in (0,1) for k in (0,1)])
    m=LeafMesh([0,0,0],[2,1,1],[2,1,1],np.array([0]+[1]*8),ix)
    boundary=np.zeros((6,2));boundary[0]=[.25,.5]
    r,q=evaluate(m,np.column_stack((np.arange(1,10),np.ones(9))),[.25,0],[.7,1.2],boundary=boundary,tol=1e-11)
    close(r["absorbed_cell_power"][:,1],0)
    require(r["status"]=="BOUNDED_TOLERANCE","adaptive tail tolerance")
    out["adaptive_two_group_boundary"]=q
    result=dict(status="PASS_M12125_MANUFACTURED",scope=SCOPE,prior_frozen_manifest_sha256=sha(ROOT/"M12.12.4-FROZEN-SHA256SUMS.json"),
        prior_acceptance_sha256=sha(f/"ACCEPTANCE.json"),cases=out,
        physical_campaigns_repeated=False,physical_diffuse_qualified=False,angular_convergence=False)
    args.report.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for k,v in out.items():print("M12125_CASE",k,v["status"],v["orders"],"closure",v["max_cumulative_relative_closure"])
    print(result["status"])
if __name__=="__main__":main()
