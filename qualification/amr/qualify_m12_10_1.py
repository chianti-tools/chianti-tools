#!/usr/bin/env python3
"""Audit fixed-shield emission resolution on actual full-33 products.
Conservation and matched-input checks are mandatory; convergence thresholds
are proposed internal engineering gates, not independent physical accuracy.
"""
import argparse,csv,json
from pathlib import Path
import numpy as np
from chianti_tools.rt.bhw_emission_refinement import validate_partition,shielding_digest
from chianti_tools.rt.bhw_amr_workstation import check_moments
ROOT=Path(__file__).resolve().parents[2]
AXES="xyz"
def require(ok,message):
    if not ok:raise ValueError(message)
def close(x,y,rtol=2e-10,atol=0):
    np.testing.assert_allclose(x,y,rtol=rtol,atol=atol)
def nonnegative(a):
    require(np.isfinite(a).all() and np.all(a>=0),"nonfinite/negative power")
    return a
def scalar_delta(a,b):
    """Symmetric relative difference, 0 if both zero."""
    return abs(a-b)/max(abs(a),abs(b)) if max(abs(a),abs(b)) else 0.
def tv(a,b):
    a=nonnegative(np.asarray(a));b=nonnegative(np.asarray(b))
    require(a.shape==b.shape,"comparison shape")
    x,y=a.sum(),b.sum()
    if not x or not y:return 0. if x==y else 1.
    return float(.5*np.abs(a/x-b/y).sum())
def moment_rms(a,b,index):
    """Power-weighted RMS on positive shared moment support; report absence."""
    w=np.minimum(a[0],b[0]);mask=w>0
    if not np.any(mask):return None
    d=a[index][mask]-b[index][mask]
    require(np.isfinite(d).all(),"invalid positive-power moment")
    return float(np.sqrt(np.average(d*d,weights=w[mask])))
def load_run(path,kind,finest):
    r=json.loads((path/"REPORT.json").read_text())
    require(r["status"]=="PASS" and r["geometry"]==kind and r["finest"]==finest and r["observer_side"]==64,"run identity")
    require(r["shield_side"]==8 and r["requested_groups"]==64 and r["max_residual"]<=1e-7 and r["angular_energy_closure"]<=1e-10 and r["warm_charge_error"]<=1e-7 and r["warm_stationarity_residual"]<=1e-7,"shielding/plasma gate")
    with np.load(path/"geometry.npz",allow_pickle=False) as g:
        side,ids,q=g["side"],g["ids"],g["phase_moments"]
        validate_partition(side,ids)
        require(len(ids)==r["emission_leaves"] and int(side.max())==finest and (kind!="uniform" or np.all(side==finest)),"geometry inventory")
        require({str(int(i)):int(np.count_nonzero(side==i)) for i in np.unique(side)}==r["leaf_histogram"],"leaf histogram")
        if kind=="adaptive":require(r["base"]==32 and set(side)==set(32*2**j for j in range((finest//32).bit_length())),"expected populated adaptive levels")
        check_moments(q.sum(0),g["native_totals"])
        vol=float(q[:,:,0].sum());excluded=float(q[g["nuclear_excluded"],:,0].sum())
        close(excluded,r["nuclear_excluded_volume_cm3"],rtol=2e-8)
    with np.load(path/"shielding.npz",allow_pickle=False) as g:
        T,nh=g["temperature_K"],g["hydrogen_density_cm3"]
        require(shielding_digest(T,nh)==r["shield_seed_sha256"],"shield seed digest")
        require(shielding_digest(T,nh,g["energy_edges_eV"],g["optical_depth"],g["fractions"][2],g["line_center_opacity_cm1"])==r["shield_state_sha256"],"shield state digest")
    rows=list(csv.DictReader((path/"selected_line_spectrum.csv").open()))
    expected=json.loads((ROOT/"examples/bhw_uniform64/reference_inputs.json").read_text())["physical_input_metadata"]["line_names"]
    require([x["line"] for x in rows]==expected,"33 line identity")
    spec=np.array([[float(x["intrinsic_erg_s"]),*[float(x[f"emergent_{a}_isotropic_equiv_erg_s"]) for a in AXES]] for x in rows])
    nonnegative(spec)
    coverage=np.array([float(x["known_geometric_fraction"]) for x in rows])
    require(np.isfinite(coverage).all() and np.all((coverage>=0)&(coverage<=1+2e-8)),"coverage")
    with np.load(path/"velocity_profiles.npz",allow_pickle=False) as f:
        require(list(f["line_names"])==expected,"profile identity")
        edges=f["velocity_edges_km_s"];profile=nonnegative(f["profiles"]);tails=nonnegative(f["tails"]);unp=nonnegative(f["unprofiled_power"])
        require(profile.shape==(33,3,len(edges)-1) and tails.shape==(33,3,2) and unp.shape==(33,3),"profile shape")
        close(profile.sum(2)+tails.sum(2)+unp,spec[:,1:])
    for j,name in enumerate(expected):
        with np.load(path/"maps"/(name+".npz"),allow_pickle=False) as m:
            voxel=nonnegative(m["intrinsic_voxel_power"]);known=nonnegative(m["known_voxel_volume"]);cov=m["known_geometric_fraction"]
            require(voxel.shape==known.shape==(64,)*3 and cov.shape==(3,64,64),"observer grid shape")
            require(np.all(known<=vol/64**3*(1+2e-8)),"known voxel volume")
            close(voxel.sum(),spec[j,0]);close(known.sum()/vol,coverage[j],rtol=2e-8)
            for i in range(3):close(cov[i],known.sum(i)/(vol/64**2),rtol=2e-8)
        with np.load(path/"ppv"/(name+".npz"),allow_pickle=False) as p:
            require(np.array_equal(p["velocity_edges_km_s"],edges),"velocity grid identity")
            close(p["profile"],profile[j]);close(p["tails"],tails[j]);close(p["unprofiled_power"],unp[j])
            for i,a in enumerate(AXES):
                for orient in ("horizontal","vertical"):
                    pv=nonnegative(p[a+"_pv_"+orient])
                    require(pv.shape==(64,len(edges)-1),"PV shape");close(pv.sum(0),profile[j,i])
                mom=p[a+"_moments"];require(mom.shape==(5,64,64),"moment shape")
                nonnegative(mom[0]);close(mom[0].sum(),profile[j,i].sum()+tails[j,i].sum())
    return dict(path=path,report=r,lines=expected,spec=spec,coverage=coverage,edges=edges,profile=profile,tails=tails,unp=unp)

def compare(a,b,label):
    """Resolved known contribution metrics, plus distinct coverage and moment support."""
    require(a["lines"]==b["lines"] and np.array_equal(a["edges"],b["edges"]),"line/velocity identity")
    out=[]
    for j,name in enumerate(a["lines"]):
        x,y=a["spec"][j],b["spec"][j]
        r=dict(pair=label,line=name,intrinsic_rel=scalar_delta(x[0],y[0]),emergent_rel=max(scalar_delta(i,k) for i,k in zip(x[1:],y[1:])),coverage_abs=abs(a["coverage"][j]-b["coverage"][j]))
        with np.load(a["path"]/"maps"/(name+".npz")) as ma,np.load(b["path"]/"maps"/(name+".npz")) as mb:
            r["voxel_tv"]=tv(ma["intrinsic_voxel_power"],mb["intrinsic_voxel_power"])
            ka,kb=ma["known_voxel_volume"],mb["known_voxel_volume"]
            r["coverage_volume_l1"]=float(np.abs(ka-kb).sum()/max(ka.sum(),kb.sum())) if max(ka.sum(),kb.sum()) else 0.
            # The LOS arrays mask unavailable pixels with NaN. Only compare
            # the known contribution, with support differences reported separately.
            r["los_tv"]=max(tv(np.nan_to_num(i,nan=0.,posinf=np.inf,neginf=-np.inf),np.nan_to_num(k,nan=0.,posinf=np.inf,neginf=-np.inf)) for i,k in zip(ma["emergent_intensity"],mb["emergent_intensity"]))
        with np.load(a["path"]/"ppv"/(name+".npz")) as pa,np.load(b["path"]/"ppv"/(name+".npz")) as pb:
            r["profile_tv"]=max(tv(np.r_[a["profile"][j,i],a["tails"][j,i],a["unp"][j,i]],np.r_[b["profile"][j,i],b["tails"][j,i],b["unp"][j,i]]) for i in range(3))
            r["pv_tv"]=max(tv(pa[f"{z}_pv_{h}"],pb[f"{z}_pv_{h}"]) for z in AXES for h in ("horizontal","vertical"))
            for idx,key in ((1,"centroid_rms_km_s"),(4,"dispersion_rms_km_s")):
                v=[moment_rms(pa[z+"_moments"],pb[z+"_moments"],idx) for z in AXES]
                r[key]=max((x for x in v if x is not None),default=None)
                r[key+"_axes"]=sum(x is not None for x in v)
        out.append(r)
    return out

def summarize(rows,limits):
    worst={}
    for k in limits:
        valid=[r for r in rows if r[k] is not None]
        worst[k]=dict(value=max((r[k] for r in valid),default=None),line=max(valid,key=lambda r:r[k])["line"] if valid else None,limit=limits[k])
    # No shared positive moment support is not silently called a zero difference.
    unsupported=[r["line"] for r in rows if r["centroid_rms_km_s_axes"]<3 or r["dispersion_rms_km_s_axes"]<3]
    return dict(within_limits=all(v["value"] is not None and v["value"]<=v["limit"] for v in worst.values()) and not unsupported,worst=worst,missing_moment_support=unsupported)

def frozen_comparison(run,path):
    r=json.loads((path/"REPORT.json").read_text())
    for k in ("snapshot_sha256","sed_sha256","input_manifest","shield_side","requested_groups"):
        require(r[k]==run["report"][k],"frozen reference "+k)
    require(r["status"]=="PASS" and r["geometry"]=="uniform" and r["emission_leaves"]==64**3,"frozen Uniform64 identity")
    rows=list(csv.DictReader((path/"selected_line_spectrum.csv").open()))
    require([x["line"] for x in rows]==run["lines"],"frozen line identity")
    with np.load(path/"velocity_profiles.npz") as f:
        require(list(f["line_names"])==run["lines"] and np.array_equal(f["velocity_edges_km_s"],run["edges"]),"frozen profile identity")
        p=f["profiles"];tails=f["tails"];unp=f["unprofiled_power"]
    result=[]
    for j,x in enumerate(rows):
        name=x["line"]
        row=dict(line=name,intrinsic_rel=scalar_delta(float(x["intrinsic_erg_s"]),run["spec"][j,0]),
                 emergent_rel=max(scalar_delta(float(x[f"emergent_{z}_isotropic_equiv_erg_s"]),run["spec"][j,i+1]) for i,z in enumerate(AXES)),
                 coverage_abs=abs(float(x["known_geometric_fraction"])-run["coverage"][j]),
                 profile_tv=max(tv(np.r_[p[j,i],tails[j,i],unp[j,i]],np.r_[run["profile"][j,i],run["tails"][j,i],run["unp"][j,i]]) for i in range(3)),
                 voxel_tv=None,los_tv=None,coverage_volume_l1=None,pv_tv=None,centroid_rms_km_s=None,dispersion_rms_km_s=None,
                 centroid_rms_km_s_axes=None,dispersion_rms_km_s_axes=None)
        fm=path/"maps"/(name+".npz");fp=path/"ppv"/(name+".npz")
        if fm.is_file():
            with np.load(fm) as ma,np.load(run["path"]/"maps"/(name+".npz")) as mb:
                row["voxel_tv"]=tv(ma["intrinsic_voxel_power"],mb["intrinsic_voxel_power"])
                ka,kb=ma["known_voxel_volume"],mb["known_voxel_volume"]
                row["coverage_volume_l1"]=float(np.abs(ka-kb).sum()/max(ka.sum(),kb.sum())) if max(ka.sum(),kb.sum()) else 0.
                row["los_tv"]=max(tv(np.nan_to_num(i,nan=0.,posinf=np.inf,neginf=-np.inf),np.nan_to_num(k,nan=0.,posinf=np.inf,neginf=-np.inf)) for i,k in zip(ma["emergent_intensity"],mb["emergent_intensity"]))
        if fp.is_file():
            with np.load(fp) as pa,np.load(run["path"]/"ppv"/(name+".npz")) as pb:
                require(np.array_equal(pa["velocity_edges_km_s"],run["edges"]),"frozen PPV velocity edges")
                row["pv_tv"]=max(tv(pa[f"{z}_pv_{h}"],pb[f"{z}_pv_{h}"]) for z in AXES for h in ("horizontal","vertical"))
                for idx,key in ((1,"centroid_rms_km_s"),(4,"dispersion_rms_km_s")):
                    v=[moment_rms(pa[z+"_moments"],pb[z+"_moments"],idx) for z in AXES]
                    row[key]=max((v0 for v0 in v if v0 is not None),default=None)
                    row[key+"_axes"]=sum(v0 is not None for v0 in v)
        result.append(row)
    return result

def write_csv(path,rows):
    with path.open("x") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("uniform32","uniform64","uniform128","adaptive64","adaptive128","frozen-uniform64"):
        p.add_argument("--"+name,type=Path,required=name in ("uniform32","uniform64","adaptive64","adaptive128","frozen-uniform64"))
    p.add_argument("--out-dir",type=Path,required=True)
    p.add_argument("--luminosity-limit",type=float,default=.05)
    p.add_argument("--profile-tv-limit",type=float,default=.02)
    p.add_argument("--spatial-tv-limit",type=float,default=.05)
    p.add_argument("--coverage-limit",type=float,default=.001)
    p.add_argument("--moment-rms-limit",type=float,default=20.)
    a=p.parse_args()
    limits=dict(intrinsic_rel=a.luminosity_limit,emergent_rel=a.luminosity_limit,profile_tv=a.profile_tv_limit,voxel_tv=a.spatial_tv_limit,los_tv=a.spatial_tv_limit,pv_tv=a.spatial_tv_limit,coverage_abs=a.coverage_limit,coverage_volume_l1=a.coverage_limit,centroid_rms_km_s=a.moment_rms_limit,dispersion_rms_km_s=a.moment_rms_limit)
    require(all(np.isfinite(x) and x>=0 for x in limits.values()),"invalid tolerance")
    configs={"U32":("uniform",32,a.uniform32),"U64":("uniform",64,a.uniform64),"A64":("adaptive",64,a.adaptive64),"A128":("adaptive",128,a.adaptive128)}
    if a.uniform128:configs["U128"]=("uniform",128,a.uniform128)
    runs={k:load_run(path,kind,finest) for k,(kind,finest,path) in configs.items()}
    ref=runs["U64"]["report"]
    for k,r in runs.items():
        for field in ("snapshot_sha256","sed_sha256","input_manifest","source_sha256","library_sha256","shield_seed_sha256","shield_state_sha256","actual_groups","source_mask_side","rank_count","observer_side"):
            require(r["report"][field]==ref[field],k+" mismatched "+field)
        close(r["report"]["nuclear_excluded_volume_cm3"],ref["nuclear_excluded_volume_cm3"],rtol=2e-8)
    pairs=[("U32","U64"),("A64","U64"),("A64","A128")]
    if "U128" in runs:pairs += [("U64","U128"),("A128","U128")]
    else:pairs += [("A128","U64")]
    a.out_dir.mkdir(parents=True,exist_ok=False)
    allrows=[];sums={}
    for x,y in pairs:
        label=x+"_"+y;rows=compare(runs[x],runs[y],label);allrows+=rows;sums[label]=summarize(rows,limits)
    write_csv(a.out_dir/"resolution_line_comparison.csv",allrows)
    frozen=[]
    for name,run in runs.items():
        frozen.extend(dict(run=name,**r) for r in frozen_comparison(run,a.frozen_uniform64))
    write_csv(a.out_dir/"frozen_uniform64_comparison.csv",frozen)
    # The final fine pairs must both meet predeclared engineering limits.
    # Not a formal asymptotic-order claim or physical-accuracy qualification.
    fine=bool("U128" in runs and sums["U64_U128"]["within_limits"] and sums["A128_U128"]["within_limits"])
    report=dict(status="PASS_CONSERVATION",bounded_resolution_gate="PASS" if fine else ("NOT_MET" if "U128" in runs else "NOT_EVALUATED_NO_UNIFORM128"),pairs=sums,limits=limits, frozen_full_map_comparisons=sum(x["voxel_tv"] is not None for x in frozen),frozen_full_pv_comparisons=sum(x["pv_tv"] is not None for x in frozen),
        runs={k:{x:v["report"][x] for x in ("emission_leaves","leaf_histogram","wall_seconds","shield_seed_sha256","shield_state_sha256","source_mask_side","nuclear_excluded_volume_cm3")} for k,v in runs.items()},
        scope="Fixed shielding and common source mask; descriptive frozen comparison (older source mask may differ); no native convergence or new physical validation.")
    (a.out_dir/"REPORT.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(report["status"],report["bounded_resolution_gate"],flush=True)
    if "U128" in runs and not fine:return 2
    return 0
if __name__=="__main__":raise SystemExit(main())
