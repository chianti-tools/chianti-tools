"""Rebuild selected-line coefficient caches from original atomic data.

The support recipe contains only accepted sampling coordinates, masks, atomic
identities and transition/network metadata, never tabulated coefficients.
All numeric values are computed here using the existing scoped kernels.
"""
from dataclasses import asdict
import json
import math
from pathlib import Path
import numpy as np

from prepare_inputs import sha, ADVANCED_FILES, manifest
from chianti_tools.rt import (
    hydrogenic_data as d, hydrogenic_cascade as c,
    hydrogenic_recombination as rr, hydrogenic_excitation as e,
    hydrogenic_hot as hot, hydrogenic_coefficients as hc,
    bhw_xray_lines as x, bhw_xray_continuous as xc,
)
from chianti_tools.rt.bhw_prepare import require
from chianti_tools._cloudy_c25_manifest import CLOUDY_C25_FILES

RECIPE = Path(__file__).with_name("line_support_recipe.json")
CLOUDY_MEMBERS = ("hydro_pcs.dat", "hydro_tpnl_n100.dat", "h_coll_str.dat",
                  "h_iso_recomb.dat", "HS_e1a.dat", "HS_e2a.dat")

def recipe():
    require(sha(RECIPE)==manifest()["physical_input_metadata"]["line_support_recipe_sha256"],"frozen support recipe identity")
    q=json.loads(RECIPE.read_text())
    require(q["schema"]=="bhw-line-support-recipe-v1","line support recipe schema")
    return q

def write(path, obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")

def verify_cloudy(root):
    for n in CLOUDY_MEMBERS:
        size,h=CLOUDY_C25_FILES[n]
        p=root/n
        require(p.is_file() and p.stat().st_size==size and sha(p)==h,
                f"Cloudy C25.00 atomic member unavailable/changed: {p}")
    return {n:CLOUDY_C25_FILES[n][1] for n in CLOUDY_MEMBERS}

def key_parts(k):
    z,case,process,pair=k.split("/")
    return int(z[1:]),process,*map(int,pair.split("-"))

def midpoints(t):
    t=np.asarray(t,float)
    return np.sqrt(t[:-1]*t[1:])

def relative(a,b):
    return np.abs(np.asarray(a)/np.asarray(b)-1)

def regenerate_hydrogenic(cloudy, q, out):
    """C7/C8/D5b selected channels only; retain original status and masks."""
    raw=verify_cloudy(cloudy)
    series={k:dict(v) for k,v in q["hydrogenic"].items()}
    extra={k:dict(v) for k,v in q["extension"].items()}
    high={k:dict(v) for k,v in q["high_rr"].items()}
    grids={z:set() for z in (1,2)}
    for k,r in series.items():
        z,proc,u,l=key_parts(k)
        if proc=="RR":
            grids[z].update(r["T_K"])
            grids[z].update(t for t,ok in zip(midpoints(r["T_K"]),r["interpolation_intervals"]) if ok)
    for k,r in extra.items():
        z,_,_,_=key_parts(k); grids[z].update(r["T_K"]);grids[z].update(midpoints(r["T_K"]))
    hi=np.array(next(iter(high.values()))["T_K"])
    ht=np.r_[hi,midpoints(hi)]
    ts={z:np.array(sorted(g)) for z,g in grids.items()}
    cap={z:np.zeros((len(ts[z]),5050)) for z in ts}
    caphi={z:np.zeros((len(ht),5050)) for z in ts}
    seen=0;support=np.inf
    for (n,l),tab in d.iter_pcs(cloudy/"hydro_pcs.dat"):
        i=c.index(n,l);seen+=1
        support=min(support,rr.binding_erg(1,n)*np.expm1(tab[-1,0])/(rr.K*80))
        for z in (1,2):
            cap[z][:,i]=[rr.level_rate(z,n,l,t,tab) for t in ts[z]]
            caphi[z][:,i]=[hot.rate(z,n,l,t,tab) for t in ht]
        if seen%1000==0:print("Hydrogenic capture levels",seen,"/5050",flush=True)
    require(seen==5050 and all(np.all(a>0) for a in (*cap.values(),*caphi.values())),"complete finite capture")
    require(support>=hot.THI,"original 80 kT PCS support")
    logt,ref=d.read_rr(cloudy/"h_iso_recomb.dat")
    ix=[int(np.flatnonzero(10**logt==T)[0]) for T in hi]
    for z in (1,2):
        print("Hydrogenic finite cascade Z",z,flush=True)
        graph=c.build(z,100,d.iter_tpn(cloudy/"hydro_tpnl_n100.dat",True))
        combined=np.concatenate([cap[z],caphi[z]])
        ph,two,m1,ground=c.solve(graph,combined)
        require(np.all(relative(ground,combined.sum(1))<2e-12),"cascade ground closure")
        E=np.zeros((101,101))
        for u in range(2,101):
            for l in range(1,u):E[u,l]=c.photon_energy_erg(z,u,l)
        expectation=combined@np.array([rr.H*c.rad.C_CM_S*c.rad.energy_cm(z,int(n)) for n in graph.shells])
        require(np.all(relative(np.sum(ph*E,axis=(-2,-1))+(two+m1)*E[2,1],expectation)<2e-12),"cascade energy closure")
        shT,shN,shKeys,shV,_=d.read_sh95(cloudy/f"HS_e{z}a.dat",z,"A")
        reference=10**ref[z][0][:,ix].T
        errs=relative(caphi[z][:len(hi),:820],reference)
        gate=(errs.max(1)<.02)&(relative(caphi[z][:len(hi),:820].sum(1),reference.sum(1))<.01)
        for k,r in series.items():
            zz,proc,u,l=key_parts(k)
            if zz!=z or proc!="RR":continue
            y=c.line_yield(graph,u,l)
            coeff=combined@y*E[u,l]
            require(np.all(relative(coeff,ph[:,u,l]*E[u,l])<2e-12),"backward/forward RR")
            lookup=dict(zip(ts[z],coeff[:len(ts[z])]))
            v=np.array([lookup[T] for T in r["T_K"]])
            for T,V,st in zip(r["T_K"],v,r["status"]):
                if st==1:
                    j=np.flatnonzero(shT==T);n=np.flatnonzero(shN==100)
                    require(len(j)==len(n)==1 and relative(V,shV[j[0],n[0],shKeys.index((u,l))])<.10,"SH95 reference node")
            for j,(T,ok) in enumerate(zip(midpoints(r["T_K"]),r["interpolation_intervals"])):
                if ok:require(relative(np.sqrt(v[j]*v[j+1]),lookup[T])<=.01,"C7 midpoint gate")
            r["coefficient"]=v.tolist()
            er=extra[k];V=np.array([lookup[T] for T in er["T_K"]])
            err=relative(np.sqrt(V[:-1]*V[1:]),[lookup[T] for T in midpoints(er["T_K"])])
            require(np.array_equal(err<=.01,er["intervals"]),"C8 interval mask drift")
            er.update(coefficient=V.tolist(),midpoint_relative_error=err.tolist())
            hr=high[k];V=coeff[len(ts[z]):].copy()
            require(relative(V[0],v[-1])<2e-11,"D5b/C7 join")
            V[0]=v[-1]
            err=relative(np.sqrt(V[:len(hi)-1]*V[1:len(hi)]),V[len(hi):])
            cut=caphi[z][:,graph.shells<=80]@y[graph.shells<=80]*E[u,l]
            trunc=1-cut/V
            nd=gate&(trunc[:len(hi)]<.01)
            iv=nd[:-1]&nd[1:]&(err<.01)&(trunc[len(hi):]<.01)
            require(np.array_equal(nd,hr["node_enabled"]) and np.array_equal(iv,hr["interval_enabled"]),"D5b frozen support drift")
            hr.update(coefficient=V[:len(hi)].tolist(),midpoint_relative_error=err.tolist(),n80_to_100_increment=trunc.tolist())
    _,rows=d.read_collisions(cloudy/"h_coll_str.dat")
    graph=c.build(1,5,d.iter_tpn(cloudy/"hydro_tpnl_n100.dat",True))
    for k,r in series.items():
        z,proc,u,l=key_parts(k)
        if proc!="impact":continue
        y=c.line_yield(graph,u,l);energy=c.photon_energy_erg(z,u,l)
        def impact(T):
            inj=e.injection(T,rows);ph,two,m1,ground=e.coeffs(T,rows,graph)
            require(relative(ground,inj.sum())<2e-12 and relative(ph[u,l],inj@y)<2e-12,"impact cascade closure")
            return float(ph[u,l]*energy)
        v=np.array([impact(T) for T in r["T_K"]])
        for j,(T,ok) in enumerate(zip(midpoints(r["T_K"]),r["interpolation_intervals"])):
            if ok:require(relative(np.sqrt(v[j]*v[j+1]),impact(T))<=.01,"impact midpoint gate")
        r["coefficient"]=v.tolist()
    dest=out/"hydrogenic";dest.mkdir()
    payload=hc.canonical(dict(schema=hc.SCHEMA,version=hc.VERSION,series=series))
    (dest/"coefficients.json").write_bytes(payload)
    m=dict(schema=hc.SCHEMA,version=hc.VERSION,data_file="coefficients.json",data_sha256=hc.digest(payload),
           evaluator_sha256=sha(Path(hc.__file__)),redistribution_cleared=False,rights="locally derived; do not redistribute",
           recipe_sha256=sha(RECIPE),atomic_members=raw)
    (dest/"manifest.json").write_bytes(hc.canonical(m))
    hc.load(dest,sha(dest/"manifest.json"))
    write(out/"hydrogenic_extension.json",dict(series=extra,scope="Original finite Case A sampled intervals"))
    write(out/"high_rr.json",dict(series=high,units="erg cm3 s-1",production_activation=False,redistribution_cleared=False))
    require(verify_cloudy(cloudy)==raw,"Cloudy input changed")
    return raw

def verify_xray(root,q):
    require(sha(root/"VERSION")==q["xray_version_sha256"] and sha(root/"ip/chianti.ip")==q["xray_ip_sha256"],"X-ray atomic version/IP")
    hashes={}
    for ion in q["xray_ions"]:
        for f in ion["files"]:
            if f["status"]=="present":
                require(sha(root/f["path"])==f["sha256"],"X-ray atomic identity: "+f["path"])
                hashes[f["path"]]=f["sha256"]
    return hashes

def scalar_rates(m,t):
    # Independent FITPACK (same physical data) and detailed balance.
    from scipy.interpolate import splrep,splev
    C=np.zeros_like(m.A)
    for r,(a,b) in zip(m.rows,m.pairs):
        u=x.K*t/(x.RYD_ERG*r.delta_e_ryd);p=r.c_param;k=r.spline_type
        s=1-np.log(p)/np.log(u+p) if k in (1,4) else u/(u+p)
        y=float(splev(s,splrep(r.scaled_x,r.scaled_y,k=min(3,len(r.scaled_x)-1),s=0),ext=2))
        y={1:lambda:y*np.log(u+np.e),2:lambda:y,3:lambda:y/(u+1),4:lambda:y*np.log(u+p),5:lambda:y/u,6:lambda:10**y}[k]()
        v=x.COLL*y/np.sqrt(t)
        C[a,b]=v/m.g[a]*np.exp(-(m.energy[b]-m.energy[a])/(x.K*t));C[b,a]=v/m.g[b]
    return C

def xrelative(a,b):
    return np.abs(a-b)/np.maximum(np.maximum(np.abs(a),np.abs(b)),1e-300)

def xpoint(m,T,ref):
    try:C=m.collision_matrix(T)
    except ValueError:
        require(ref["status"]=="unsupported_SCUPS","unexpected unavailable SCUPS")
        return dict(T_K=T,status="unsupported_SCUPS")
    require(ref["status"]=="computed_finite_bound_model","unexpected supported SCUPS")
    require(xrelative(C,scalar_rates(m,T)).max()<=1e-8,"independent scalar SCUPS")
    p=m.cascade(C);v,res=m.stationary(C,0.)
    require(xrelative(p,v).max()<=1e-9,"independent stationary cascade")
    den=np.zeros(len(p))
    for ne in (1e-6,.1,1.,10.,x.NE_MAX):
        v,r=m.stationary(C,ne);den=np.maximum(den,xrelative(p,v))
    enabled=((p>0)&(den<=x.DENSITY_TOL)).tolist()
    require(enabled==ref["density_enabled"],"X-ray frozen node support drift")
    return dict(T_K=T,status="computed_finite_bound_model",coefficient_erg_cm3_s=p.tolist(),density_enabled=enabled)

def check_interval(points,n,lo,hi,ts,enabled,tol,legacy=False):
    a,ma=xc.values(points[lo],n);b,mb=xc.values(points[hi],n)
    ok=ma&mb;err=np.zeros(n)
    for t in ts:
        v,m=xc.values(points[t],n);ok &= m
        pred=np.sqrt(a*b) if legacy else xc.log_interp(a,b,np.log(t/lo)/np.log(hi/lo))
        error=xrelative(pred,v) if legacy else xc.relative(pred,v)
        err=np.maximum(err,np.where(np.isfinite(error),error,np.inf))
    actual=ok&(err<=tol)
    if not ts: actual[:]=False
    require(actual.tolist()==enabled,"X-ray frozen interpolation support drift")
    return [float(v) if good and np.isfinite(v) else None for v,good in zip(err,ok)]

def regenerate_xray(root,q,out):
    from chianti_tools.rt.cooling_compat import _modern_levels,_modern_radiative,_auto_upper,_diagnostic_scups
    from chianti_tools.rt.electron_rates import ChiantiElectronRates,_CM_EV
    from chianti_tools.rt.bhw_hybrid_emission import D2Lines
    from chianti_tools.rt.bhw_hybrid_refresh import CompiledIon
    from prepare_inputs import manifest
    hashes=verify_xray(root,q);provider=ChiantiElectronRates(root)
    d2=[];continuous=[];inv=[]
    for r in q["xray_ions"]:
        label=r["label"];print("X-ray fixed-ion coefficient regeneration",label,flush=True)
        paths={Path(f["path"]).suffix:root/f["path"] for f in r["files"] if f["status"]=="present"}
        lv=_modern_levels(paths[".elvlc"]);rad=_modern_radiative(paths[".wgfa"]);col=_diagnostic_scups(paths[".scups"])
        require(dict(levels=len(lv),radiative=len(rad),collision=len(col))==r["counts"],"atomic row counts")
        comps=x.identify(label,lv,rad)
        require([asdict(v) for v in comps]==r["components"],"selected transition drift")
        m=x.BoundCascade(lv,rad,col,comps,provider._ip[r["Z"],r["charge"]]/_CM_EV,
                         _auto_upper(paths[".auto"]) if ".auto" in paths else set())
        require(m.audit==r["network"] and r["candidate_bounds_K"]==(list(x.temperature_bounds(label)) if x.temperature_bounds(label) is not None else None),"finite network or bounds drift")
        n=len(comps);points={}
        for i,p in enumerate(r["points"]):
            T=p["T_K"];points[T]=xpoint(m,T,p)
            if (i+1)%100==0:print(label,i+1,"/",len(r["points"]),flush=True)
        intervals=[]
        for i in r["d2_intervals"]:
            lo,hi,mid=i["lo_K"],i["hi_K"],i["mid_K"]
            err=check_interval(points,n,lo,hi,[mid],i["enabled"],.005,True)
            intervals.append(dict(lo_K=lo,hi_K=hi,midpoint=points[mid],midpoint_test_pass=i["enabled"]))
        d2.append(dict(label=label,components=r["components"],candidate_bounds_K=r["candidate_bounds_K"],nodes=[points[T] for T in r["d2_nodes"]],intervals=intervals))
        intervals=[]
        for i in r["intervals"]:
            err=check_interval(points,n,i["lo_K"],i["hi_K"],i["probe_K"],i["enabled"],xc.TOL)
            intervals.append(dict(i,max_sample_relative=err))
        tab=dict(label=label,components=r["components"],points=list(points.values()),intervals=intervals,status=r["status"])
        CompiledIon(tab)
        continuous.append(tab)
        inv.append(dict(label=label,Z=r["Z"],charge=r["charge"]))
    report=dict(atomic_inventory=dict(ions=inv),ions=d2)
    D2Lines(report,manifest()["xray_inventory_validation"])
    write(out/"xray_inventory.json",report)
    write(out/"xray_coefficients.json",dict(ions=continuous,units=q["xray_units"],production_activation=False))
    require(verify_xray(root,q)==hashes,"X-ray atomic data changed")
    return hashes

def regenerate(cloudy,chianti,out):
    q=recipe()
    # Fail fast before costly coefficient calculation.
    verify_xray(chianti,q);verify_cloudy(cloudy)
    a=regenerate_hydrogenic(cloudy,q,out)
    b=regenerate_xray(chianti,q,out)
    require(all((out/n).is_file() for n in ADVANCED_FILES),"selected line caches incomplete")
    return dict(recipe_sha256=sha(RECIPE),cloudy_members=a,xray_members=b,
                generated=True,redistribution_cleared=False)
