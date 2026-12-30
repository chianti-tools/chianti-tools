#!/usr/bin/env python3
"""New scaling and radial ledger gates; read-only frozen inputs."""
import argparse,hashlib,io,json,resource,sys,tarfile,time
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from numpy.testing import assert_allclose,assert_array_equal
from chianti_tools.rt import (LeafMesh,LeafIndex,CellField,ObserverSources,ObserverExtinction,
    stream_observer_map)
from chianti_tools.rt.radial_native import transport_moments_native
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.observer_transfer import FOURPI
from chianti_tools.rt.bhw_adaptive_shielding import dyadic_mesh

ROOT=Path(__file__).resolve().parents[2]
F=ROOT/"frozen-references"
def sha(p):
    with open(p,"rb") as f:
        h=hashlib.sha256()
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()
def read(p):return json.loads(p.read_text())
def require(ok,msg):
    if not ok:raise ValueError(msg)
def member(t,name,digest):
    z=t.extractfile(name).read()
    require(hashlib.sha256(z).hexdigest()==digest,"frozen bytes "+name)
    return np.load(io.BytesIO(z),allow_pickle=False)

def radial(archive,lib,threads):
    ref=read(F/"v0.6.11-M12.11.6/superwind/REPORT.json")
    results=[]
    with tarfile.open(archive) as t:
        for name in ("native128.npz","split256.npz"):
            with member(t,"superwind/"+name,ref["files"][name]) as z:
                # Fixed archived model #1: positive-throughout groups only.
                # Effective tau from energy ratios; photon faces independently
                # checked. No opacity reconstruction or population re-solve.
                faces=z["faces_cm"];e=z["energy_faces_erg_s"][1];p=z["photon_faces_s"][1]
                good=(e>0).all(0)&(p>0).all(0);require(good.any(),"positive groups")
                e=e[:,good];p=p[:,good];tau=-np.log(e[1:]/e[:-1])
                require(np.isfinite(tau).all() and (tau>=0).all(),"passive archived attenuation")
                rad=transport_moments_native(SphericalShellGrid(faces),tau/np.diff(faces)[:,None],p[0],e[0],library=lib,threads=threads)
                for a,b in ((rad.energy.face,e),(rad.photon.face,p)):
                    assert_allclose(a/b[0],b/b[0],rtol=0,atol=2e-12)
                # Equal unit-length cells preserve each shell optical depth.
                # Compare common observer direct boundary march, not spherical
                # surface intensity or geometric dilution.
                n,ng=tau.shape;m=LeafMesh.uniform([0,0,0],[n,1,1],[n,1,1])
                s=ObserverSources(m,tuple(map(str,range(ng))),np.zeros_like(tau),np.ones_like(tau,bool),"zero local emissivity")
                x=ObserverExtinction(CellField(m,tau),CellField(m,np.zeros_like(tau)),CellField(m,np.zeros_like(tau)),("effective archived depth","zero","zero"))
                errors=[]
                for a,b in ((e,rad.energy),(p,rad.photon)):
                    q=stream_observer_map(LeafIndex(m),s,x,[0,1],[0,1],axis=0,incident=a[0],library=lib,threads=threads,retain_maps=False,ray_batch=1)
                    assert_allclose(q["known_emergent"][0,0]/a[0],b.escaped/a[0],rtol=0,atol=2e-12)
                    assert_allclose(q["internal_removed"][0,0,0]/a[0],b.absorbed_fraction,rtol=0,atol=2e-12)
                    errors.append(float(np.max(abs(q["known_emergent"][0,0]/a[0]-a[-1]/a[0]))))
                results.append(dict(file=name,sha256=ref["files"][name],shells=n,groups=ng,excluded_groups=int(len(good)-ng),max_incident_normalized_error=max(errors)))
    return results

def scale(m,s,lib,threads,pixels,cap):
    idx=LeafIndex(m);ng=len(s.names);shape=(m.nleaf,ng)
    h=np.linspace(m.domain_left_cm[1],m.domain_right_cm[1],pixels+1)
    v=np.linspace(m.domain_left_cm[2],m.domain_right_cm[2],pixels+1)
    transparent=ObserverExtinction.transparent(m,ng)
    start=time.perf_counter()
    a=stream_observer_map(idx,s,transparent,h,v,axis=0,library=lib,threads=threads,ray_batch=32,max_bytes=cap,retain_maps=False)
    assert_allclose(a["known_emergent"][1,0],m.volume_cm3@s.known/FOURPI,rtol=2e-12,atol=0)
    alpha=.5/(m.domain_right_cm[0]-m.domain_left_cm[0])
    x=ObserverExtinction(CellField(m,np.full(shape,alpha)),transparent.bound_bound,transparent.scattering_out,("prescribed grey absorption (not physical BF)","zero","zero"))
    b=stream_observer_map(idx,s,x,h,v,axis=0,library=lib,threads=threads,ray_batch=32,max_bytes=cap,retain_maps=False)
    c=stream_observer_map(idx,s,x,h,v,axis=0,library=lib,threads=threads,ray_batch=128,max_bytes=cap,retain_maps=True)
    for k in ("intrinsic_known","known_emergent"):
        assert_allclose(b[k],c[k].sum((0,1)),rtol=2e-12,atol=0)
    assert_array_equal(b["complete"],c["complete"].all((0,1)))
    require(np.all(b["known_emergent"]<=a["known_emergent"]*(1+2e-12)),"passive grey attenuation")
    require(max(a["estimated_storage_bytes"],b["estimated_storage_bytes"],c["estimated_storage_bytes"])<=cap,"budget")
    return dict(rows=m.nleaf,pixels=pixels,channels=list(s.names),transparent=a["known_emergent"][1,0].tolist(),
        grey=b["known_emergent"][1,0].tolist(),complete=b["complete"][1,0].tolist(),
        rays=b["ray_count"],segments=b["segment_count"],peak_segments_32=b["peak_batch_segments"],peak_segments_128=c["peak_batch_segments"],
        estimated_storage_bytes=max(a["estimated_storage_bytes"],b["estimated_storage_bytes"],c["estimated_storage_bytes"]),
        process_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,seconds=time.perf_counter()-start)

def manufactured(lib,threads,pixels,cap):
    # Two increasing manufactured adaptive workloads: two independent
    # dyadic meshes, constant j for analytic transmission and volume parity.
    out=[]
    for base in (8,16):
        ij=np.indices((base,)*3).reshape(3,-1).T
        refine=(ij[:,0]<base//2)
        child=(ij[refine,None,:]*2+np.indices((2,2,2)).reshape(3,-1).T).reshape(-1,3)
        m=LeafMesh([0,0,0],[1,1,1],[base]*3,np.r_[np.zeros((~refine).sum(),int),np.ones(len(child),int)],np.vstack([ij[~refine],child]))
        s=ObserverSources(m,("A","B","C","D"),np.tile(FOURPI*np.arange(1.,5.),(m.nleaf,1)),np.ones((m.nleaf,4),bool),"manufactured")
        r=scale(m,s,lib,threads,pixels,cap)
        assert_allclose(r["grey"],np.arange(1.,5.)*(-np.expm1(-.5)/.5),rtol=2e-12)
        out.append(r)
    return out

def actual(archive,geometry,inputs,label,lib,threads,pixels,cap):
    ref=read(F/"v0.6.11-M12.11.5"/label/"REPORT.json")
    n=ref["rows"];require(n==131069,"matched inventory")
    if geometry is not None:
        require(sha(geometry)==ref["identity"]["geometry_sha256"],"geometry receipt")
        for name in ("prepared.json","illumination.json"):
            require(sha(inputs/name)==ref["identity"]["input_manifest"][name],"domain receipt")
        d=read(inputs/"prepared.json")["geometry"]
        with np.load(geometry,allow_pickle=False) as z:
            side,ids,nuclear,q=[z[k] for k in ("side","ids","nuclear_excluded","phase_moments")]
        domain=SimpleNamespace(left=np.asarray(d["domain_left_cm"]),right=np.asarray(d["domain_right_cm"]))
    else:
        # Authenticated rank rows contain the complete adaptive topology.
        # Unit domain preserves fractional footprints and prescribed total
        # grey depth; not an independent physical geometry receipt.
        side=np.empty(n,int);ids=np.empty(n,int);nuclear=np.empty(n,bool);q=None
        domain=SimpleNamespace(left=np.zeros(3),right=np.ones(3))
    power=np.zeros((n,4));ok=np.zeros_like(power,bool)
    names=None;seen=np.zeros(n,bool);nr=len(ref["ranks"])
    with tarfile.open(archive) as t:
        for rank in ref["ranks"]:
            name=rank["file"];i=int(name.split("-")[1].split(".")[0]);rows=np.arange(i,n,nr)
            require(not seen[rows].any() and len(rows)==rank["rows"],"rank ownership")
            with member(t,label+"/"+name,rank["sha256"]) as z:
                for k,a in (("side",side),("ids",ids),("nuclear",nuclear)):
                    if q is None:a[rows]=z[k]
                    else:assert_array_equal(z[k],a[rows])
                eligible=z["eligible_volume"]
                require(np.isfinite(eligible).all() and (eligible>=0).all() and not np.any(eligible[nuclear[rows]]),"eligible phase volume")
                if q is not None:assert_array_equal(eligible,np.where(nuclear[rows,None],0.,q[rows,:,0]))
                p=z["power"];code=z["code"]
                require(np.isfinite(p).all() and (p>=0).all() and not np.any((code==0)&(p!=0)),"known power support")
                line_names=tuple(z["line_names"].tolist());require(names is None or line_names==names,"line identity");names=line_names
                power[rows]=p.sum(1);ok[rows]=((eligible[:,:,None]==0)|(code>0)).all(1)
            seen[rows]=True
    require(seen.all(),"all ranks")
    m=dyadic_mesh(domain,side,ids)
    s=ObserverSources.from_power(m,m.ids,names,power,ok,"archived phase-integrated known power; nuclear excluded")
    r=scale(m,s,lib,threads,pixels,cap)
    assert_allclose(r["transparent"],power.sum(0)/FOURPI,rtol=2e-12)
    return dict(label=label,geometry_sha256=sha(geometry) if geometry is not None else None,scope="archived emissivity; prescribed grey only", domain="physical authenticated" if geometry is not None else "normalized rank topology",**r)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--library",type=Path,required=True);p.add_argument("--radial-review",type=Path,required=True)
    p.add_argument("--adaptive-review",type=Path);p.add_argument("--a64-geometry",type=Path);p.add_argument("--a128-geometry",type=Path);p.add_argument("--inputs",type=Path)
    p.add_argument("--threads",type=int,default=2);p.add_argument("--pixels",type=int,default=16);p.add_argument("--max-mib",type=int,default=128);p.add_argument("--report",type=Path,required=True)
    a=p.parse_args();cap=a.max_mib*1024**2
    require(1<=a.pixels<=64,"pixel bound")
    r=dict(radial=radial(a.radial_review,a.library,a.threads),manufactured=manufactured(a.library,a.threads,a.pixels,cap))
    args=(a.a64_geometry,a.a128_geometry,a.inputs)
    require((all(args) and a.adaptive_review) or not any(args),"supply entire matched geometry input set")
    if a.adaptive_review:
        r["adaptive"]=[actual(a.adaptive_review,g,a.inputs,k,a.library,a.threads,a.pixels,cap) for k,g in (("a64",a.a64_geometry),("a128",a.a128_geometry))]
        require(r["adaptive"][0]["channels"]==r["adaptive"][1]["channels"],"matched channels")
    r["status"]="PASS_M12126_SCALING_RADIAL" if a.adaptive_review else "PASS_M12126_LOCAL_SCALING_RADIAL"
    r["scope"]="axial direct transfer; archived radial effective-depth replay only; no diffuse feedback or physical multiphase opacity"
    r["library_sha256"]=sha(a.library);r["budget_bytes"]=cap
    a.report.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");print(r["status"])
if __name__=="__main__":main()
