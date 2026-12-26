#!/usr/bin/env python3
"""Scoped shielding-resolution audit. All comparisons use fixed probes,
source groups and emission geometry; no uniform emission reruns."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np
from chianti_tools.rt.bhw_emission_refinement import validate_partition
from chianti_tools.rt.bhw_adaptive_shielding import row_locator
from chianti_tools.rt.bhw_amr_workstation import check_moments

def require(ok,msg):
    if not ok:raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024**2),b""):h.update(b)
    return h.hexdigest()
def load(path):
    r=json.loads((path/"REPORT.json").read_text())
    require(r["status"]=="PASS_SHIELDING" and r["ray_length_error"]<=2e-12 and r["center_tau_error"]<=2e-10 and r["angular_fraction_closure"]<=2e-12,"shield diagnostic gate")
    require(sha(path/"diagnostics.npz")==r["diagnostics_sha256"] and sha(path/"final/state.npz")==r["state_sha256"],"shield output checksum")
    with np.load(path/"diagnostics.npz",allow_pickle=False) as d:
        z={k:d[k] for k in d.files}
    side,ids=z["side"],z["ids"];validate_partition(side,ids)
    require(len(ids)==r["leaves"] and {str(int(s)):int(np.count_nonzero(side==s)) for s in np.unique(side)}==r["leaf_histogram"],"partition inventory")
    for k in ("probe_tau","angular_tau","photon_rate_s","luminosity_erg_s","fractions","phase_moments"):
        require(np.isfinite(z[k]).all(),k)
    ng=len(z["photon_rate_s"])
    require(z["probe_tau"].shape==(4096,ng) and z["angular_tau"].shape==(48,ng) and ng==r["actual_groups"],"common probe shape")
    require(np.all(z["probe_tau"]>=0) and np.all(z["angular_tau"]>=0),"negative tau")
    for moment,source in (("photon","photon_rate_s"),("energy","luminosity_erg_s")):
        initial=z[source];tau=z["angular_tau"];e=np.exp(-tau).mean(0)@initial;a=(-np.expm1(-tau)).mean(0)@initial
        np.testing.assert_allclose(e+a,initial.sum(),rtol=2e-12)
        unit="erg_s" if moment=="energy" else "s"
        np.testing.assert_allclose(e,r[f"escaped_{moment}_{unit}"],rtol=2e-12)
        np.testing.assert_allclose(a,r[f"absorbed_{moment}_{unit}"],rtol=2e-12)
    f=z["fractions"]
    require(f.shape==(len(ids),14) and np.all((f>=0)&(f<=1)),"H/He/O fractions")
    for a,b in ((0,2),(2,5),(5,14)):np.testing.assert_allclose(f[:,a:b].sum(1),1,rtol=0,atol=1e-10)
    with np.load(path/"final/state.npz",allow_pickle=False) as g:
        for k in ("side","ids","phase_moments","fractions"):np.testing.assert_array_equal(z[k],g[k])
    return r,z

def compare(a,b):
    for k in ("photon_rate_s","luminosity_erg_s","energy_edges_eV"):np.testing.assert_array_equal(a[k],b[k])
    check_moments(a["phase_moments"].sum(0),b["phase_moments"].sum(0))
    out={}
    for label,key in (("photon","photon_rate_s"),("energy","luminosity_erg_s")):
        w=a[key]/a[key].sum()
        for name in ("probe","angular"):
            x=a[name+"_tau"];y=b[name+"_tau"]
            out[f"{name}_{label}_transmission_mae"]=float(np.mean(np.abs(np.exp(-x)-np.exp(-y))@w))
            out[f"{name}_{label}_logtau_mae"]=float(np.mean(np.abs(np.log1p(x)-np.log1p(y))@w))
        out[f"escaped_{label}_absolute_fraction_delta"]=float(abs((np.exp(-a["angular_tau"]).mean(0)-np.exp(-b["angular_tau"]).mean(0))@w))
    n=max(int(a["side"].max()),int(b["side"].max()))
    la=row_locator(a["side"],a["ids"],n);lb=row_locator(b["side"],b["ids"],n)
    # Volume averaged absolute stage differences; retain per-ion max, not
    # average over all charge chains hiding a localized front.
    fa=a["fractions"][la];fb=b["fractions"][lb]
    error=np.abs(fa-fb)
    out["fraction_volume_mae_max_stage"]=float(error.mean((0,1,2)).max())
    out["HII_front_volume_disagreement"]=float(np.mean((fa[:,:,:,1]>=.5)!=(fb[:,:,:,1]>=.5)))
    out["fraction_max_local"]=float(error.max())
    return out

def load_render(path,shield):
    from qualify_m12_10_1 import nonnegative,close
    r=json.loads((path/"REPORT.json").read_text())
    require(r["status"]=="PASS_RENDER" and r["identity"]==shield["identity"] and r["shield_state_sha256"]==shield["state_sha256"] and r["rank_count"]==shield["rank_count"] and r["warm_charge_error"]<=1e-7 and r["warm_stationarity_residual"]<=1e-7 and r["ray_length_error"]<=2e-12,"render provenance/closure")
    lines=json.loads((Path(__file__).resolve().parents[2]/"examples/bhw_uniform64/reference_inputs.json").read_text())["physical_input_metadata"]["line_names"]
    rows=list(csv.DictReader((path/"selected_line_spectrum.csv").open()))
    require([x["line"] for x in rows]==lines,"full-33 render")
    spec=nonnegative(np.array([[float(x["intrinsic_erg_s"]),*[float(x[f"emergent_{a}_isotropic_equiv_erg_s"]) for a in "xyz"]] for x in rows]))
    coverage=np.array([float(x["known_geometric_fraction"]) for x in rows])
    require(np.isfinite(coverage).all() and np.all((coverage>=0)&(coverage<=1+2e-8)),"coverage")
    with np.load(path/"velocity_profiles.npz",allow_pickle=False) as f:
        require(list(f["line_names"])==lines,"profile identity")
        edges=f["velocity_edges_km_s"];profile=nonnegative(f["profiles"]);tails=nonnegative(f["tails"]);unp=nonnegative(f["unprofiled_power"])
        close(profile.sum(2)+tails.sum(2)+unp,spec[:,1:])
    for j,name in enumerate(lines):
        with np.load(path/"maps"/(name+".npz"),allow_pickle=False) as m:
            v=nonnegative(m["intrinsic_voxel_power"]);require(v.shape==(64,)*3,"observer grid");close(v.sum(),spec[j,0])
        with np.load(path/"ppv"/(name+".npz"),allow_pickle=False) as p:
            np.testing.assert_array_equal(p["velocity_edges_km_s"],edges)
            close(p["profile"],profile[j]);close(p["tails"],tails[j]);close(p["unprofiled_power"],unp[j])
            for i,a in enumerate("xyz"):
                for orient in ("horizontal","vertical"):close(nonnegative(p[a+"_pv_"+orient]).sum(0),profile[j,i])
                close(nonnegative(p[a+"_moments"][0]).sum(),profile[j,i].sum()+tails[j,i].sum())
    return dict(path=path,report=r,lines=lines,spec=spec,coverage=coverage,edges=edges,profile=profile,tails=tails,unp=unp)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("uniform8","uniform16","adaptive32","uniform32","adaptive64","out-dir"):
        p.add_argument("--"+key,type=Path,required=key in ("uniform8","uniform16","adaptive32","out-dir"))
    p.add_argument("--render-uniform8",type=Path)
    p.add_argument("--render-adaptive32",type=Path)
    p.add_argument("--transmission-limit",type=float,default=.05)
    p.add_argument("--logtau-limit",type=float,default=.1)
    p.add_argument("--fraction-limit",type=float,default=.05)
    a=p.parse_args()
    paths={k:getattr(a,k) for k in ("uniform8","uniform16","adaptive32","uniform32","adaptive64") if getattr(a,k)}
    runs={k:load(v) for k,v in paths.items()}
    base=runs["uniform8"][0]
    for k,(r,z) in runs.items():
        require(r["identity"]==base["identity"] and r["rank_count"]==base["rank_count"],"matched physical/source/emission/parallel identity")
        require(r["geometry"]==("adaptive" if k.startswith("adaptive") else "uniform") and r["requested_finest"]==int(k.lstrip("abcdefghijklmnopqrstuvwxyz")),"geometry request")
        if k.startswith("uniform"):require(np.all(z["side"]==r["requested_finest"]),"uniform inventory")
    pairs=[("uniform8","uniform16"),("uniform8","adaptive32"),("uniform16","adaptive32")]
    if "uniform32" in runs:pairs += [(x,"uniform32") for x in ("uniform8","uniform16","adaptive32")]
    if "adaptive64" in runs:pairs += [("adaptive32","adaptive64")]
    rows=[]
    for x,y in pairs:rows.append(dict(pair=x+"_"+y,**compare(runs[x][1],runs[y][1])))
    limits={k:(a.logtau_limit if "logtau" in k else a.fraction_limit if "fraction_volume" in k or "front_volume" in k else a.transmission_limit) for k in rows[0] if k not in ("pair","fraction_max_local")}
    require(all(np.isfinite(v) and v>=0 for v in limits.values()),"invalid tolerances")
    result={r["pair"]:dict(metrics={k:v for k,v in r.items() if k!="pair"},within_limits=all(r[k]<=v for k,v in limits.items())) for r in rows}
    fine=result.get("adaptive32_uniform32")
    improvement={}
    if fine:
        coarse=result["uniform8_uniform32"]["metrics"]
        improvement={k:fine["metrics"][k]<=coarse[k]+1e-12 for k in limits}
    adaptive=runs["adaptive32"][0]
    # An already transparent/converged coarse mesh may need no splits. Do
    # not call no-split geometry an adaptive refinement demonstration.
    refined=adaptive["leaves"]>512 and adaptive["leaves"]<32**3
    gate="NOT_EVALUATED_NO_UNIFORM32" if not fine else ("PASS" if fine["within_limits"] and all(improvement.values()) and refined else "NOT_MET")
    a.out_dir.mkdir(parents=True,exist_ok=False)
    with (a.out_dir/"comparison.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    report=dict(status="PASS_CONSERVATION",bounded_shielding_gate=gate,adaptive_refinement_demonstrated=refined,limits=limits,pairs=result,
        nonworse_vs_uniform8=improvement,runs={k:{x:r[x] for x in ("leaves","leaf_histogram","wall_seconds","escaped_energy_erg_s","escaped_photon_s","center_tau_error")} for k,(r,z) in runs.items()},
        scope="Proposed engineering gate: A32 vs U32 and nonworse vs U8 at every metric; global volume-deposition and physical convergence not established; optional A64 descriptive only.")
    require(bool(a.render_uniform8)==bool(a.render_adaptive32),"supply both render outputs")
    if a.render_uniform8:
        from qualify_m12_10_1 import compare as compare_render
        z=compare_render(load_render(a.render_uniform8,runs["uniform8"][0]),load_render(a.render_adaptive32,runs["adaptive32"][0]),"U8_A32_fixed_emission")
        with (a.out_dir/"emission_comparison.csv").open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(z[0]));w.writeheader();w.writerows(z)
        report["render_comparison_lines"]=len(z)
        report["render_scope"]="descriptive response to changed shielding, not forced emission parity"
    (a.out_dir/"REPORT.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(report["status"],gate)
    return 2 if gate=="NOT_MET" else 0
if __name__=="__main__":raise SystemExit(main())
