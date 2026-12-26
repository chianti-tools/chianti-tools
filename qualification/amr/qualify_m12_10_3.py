#!/usr/bin/env python3
"""Audit fixed-spatial spectral convergence and optional endpoint emission.
Union-grid incident SED integration; absolute transmission and relative
absorption, photo-rate and primary-electron heat errors kept separate."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from qualify_m12_10_2 import require,sha,load_render
from qualify_m12_10_1 import compare as compare_render,summarize
from chianti_tools.rt.bhw_frequency_refinement import union_comparison,relative_l1,source_check
from chianti_tools.rt.energy import EnergyGrid,GroupedSED
from chianti_tools.rt.sed import SED
ROOT=Path(__file__).resolve().parents[2]

def load(path,sed):
    r=json.loads((path/"REPORT.json").read_text())
    require(r["status"]=="PASS_FREQUENCY" and r["shield_leaves"]==512 and r["emission_leaves"]==131069,"fixed mesh identity")
    require(r["ray_length_error"]<=2e-12 and r["center_tau_error"]<=2e-10 and r["angular_fraction_closure"]<=2e-12 and r["solver"]["max_residual"]<=1e-7,"solver/ray gate")
    for fn,k in (("diagnostics.npz","diagnostics_sha256"),("rates.npz","rates_sha256"),("final/state.npz","state_sha256")):
        require(sha(path/fn)==r[k],"output checksum")
    with np.load(path/"diagnostics.npz",allow_pickle=False) as z:d={k:z[k] for k in z.files}
    with np.load(path/"rates.npz",allow_pickle=False) as z:v={k:z[k] for k in z.files}
    e=d["energy_edges_eV"];g=EnergyGrid(e);src=GroupedSED(g,d["luminosity_erg_s"],d["photon_rate_s"]);source_check(src,sed)
    np.testing.assert_allclose(src.luminosity_erg_s,g.bin(sed).luminosity_erg_s,rtol=2e-12,atol=0)
    np.testing.assert_allclose(src.photon_rate_s,g.bin(sed).photon_rate_s,rtol=2e-12,atol=0)
    require(len(e)-1==r["actual_groups"] and d["probe_tau"].shape==(4096,len(e)-1) and d["angular_tau"].shape==(48,len(e)-1),"spectral diagnostic inventory")
    np.testing.assert_array_equal(d["side"],np.full(512,8));np.testing.assert_array_equal(d["ids"],np.arange(512))
    for n in ("probe_tau","angular_tau","fractions"):
        require(np.isfinite(d[n]).all() and np.all(d[n]>=0),n)
    f=d["fractions"];require(f.shape==(512,14) and np.all(f<=1),"H/He/O state")
    for a,b in ((0,2),(2,5),(5,14)):np.testing.assert_allclose(f[:,a:b].sum(1),1,rtol=0,atol=1e-10)
    with np.load(path/"final/state.npz") as z:
        for n in ("side","ids","phase_moments","fractions"):np.testing.assert_array_equal(d[n],z[n])
        np.testing.assert_array_equal(v["hydrogen_density_cm3"],z["hydrogen_density_cm3"])
    for k in ("photo_s","adjacent_s","primary_erg_s","jump_s","heat_erg_cm3_s","primary_erg_cm3_s","volume_cm3","hydrogen_density_cm3"):
        require(len(v[k])==512 and np.all(v[k]>=0) and np.isfinite(v[k]).all(),k)
    require(np.all(v["heat_erg_cm3_s"]<=v["primary_erg_cm3_s"]*(1+2e-12)),"heat budget")
    for k,n in (("heat_diagnostic_erg_s","heat_erg_cm3_s"),("primary_diagnostic_erg_s","primary_erg_cm3_s")):np.testing.assert_allclose(v[n]@v["volume_cm3"],r[k],rtol=2e-12,atol=0)
    for name,w,unit in (("photon",src.photon_rate_s,"s"),("energy",src.luminosity_erg_s,"erg_s")):
        e=np.exp(-d["angular_tau"]).mean(0)@w;ab=(-np.expm1(-d["angular_tau"])).mean(0)@w
        np.testing.assert_allclose(e+ab,w.sum(),rtol=2e-12)
        np.testing.assert_allclose(e,r[f"escaped_{name}_{unit}"],rtol=2e-12);np.testing.assert_allclose(ab,r[f"absorbed_{name}_{unit}"],rtol=2e-12)
    return r,d,v

def compare(a,b,sed):
    ra,x,u=a;rb,y,v=b
    require(ra["identity"]==rb["identity"] and ra["rank_count"]==rb["rank_count"],"matched spatial physical source identity")
    for k in ("side","ids","phase_moments"):np.testing.assert_array_equal(x[k],y[k])
    np.testing.assert_array_equal(u["volume_cm3"],v["volume_cm3"])
    np.testing.assert_array_equal(u["jump_keys"],v["jump_keys"])
    out={}
    for key in ("probe","angular"):
        z=union_comparison(sed,x["energy_edges_eV"],y["energy_edges_eV"],x[key+"_tau"],y[key+"_tau"])
        out.update({key+"_"+k:w for k,w in z.items()})
    for k in ("photo_s","adjacent_s","jump_s","primary_erg_s"):
        r=relative_l1(u[k],v[k],axis=0)
        out[k+"_max_stage_l1"]=float(np.max(r,initial=0))
        out[k+"_supported_channels"]=int(np.count_nonzero(np.maximum(u[k].sum(0),v[k].sum(0))))
    for k in ("heat_erg_cm3_s","primary_erg_cm3_s"):
        aa=u[k]*u["volume_cm3"];bb=v[k]*v["volume_cm3"]
        out[k+"_volume_l1"]=float(relative_l1(aa,bb))
        out[k+"_total_relative"]=float(abs(aa.sum()-bb.sum())/max(aa.sum(),bb.sum())) if max(aa.sum(),bb.sum()) else 0.
        out[k+"_supported"]=bool(max(aa.sum(),bb.sum()))
    out["fraction_max_stage_volume_mae"]=float(np.mean(np.abs(x["fractions"]-y["fractions"]),axis=0).max())
    out["fraction_max_local"]=float(np.abs(x["fractions"]-y["fractions"]).max())
    return out

def render_read(path,shield):
    # Reuse full-33 product validation from M12.10.2; a frequency report
    # supplies the same identity/state/rank contract.
    return load_render(path,shield)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("g64","g128","g256","g512","g1024","adaptive","out-dir"):
        p.add_argument("--"+n,type=Path,required=n in ("g64","g128","g256","g512","out-dir"))
    p.add_argument("--render-coarse",type=Path);p.add_argument("--render-mid",type=Path);p.add_argument("--render-fine",type=Path)
    p.add_argument("--render-fine-key",choices=("g256","g512","g1024","adaptive"),default="g1024")
    p.add_argument("--transmission-limit",type=float,default=.01)
    p.add_argument("--absorption-limit",type=float,default=.05)
    p.add_argument("--rate-limit",type=float,default=.03)
    p.add_argument("--fraction-limit",type=float,default=.01)
    a=p.parse_args()
    sed=SED.from_shape(ROOT/"examples/sed/pg1211_spectrum.dat",format="nu_nuFnu",ionizing_luminosity_erg_s=1.567e45)
    paths={k:getattr(a,k) for k in ("g64","g128","g256","g512","g1024","adaptive") if getattr(a,k)}
    runs={k:load(v,sed) for k,v in paths.items()}
    ref=runs["g64"][1]["energy_edges_eV"]
    for k,(r,d,v) in runs.items():
        require(r["adaptive"]==(k=="adaptive"),"spectral configuration")
        if k!="adaptive":require(r["requested_groups"]==int(k[1:]),"requested group identity")
        require(np.isin(ref,d["energy_edges_eV"]).all(),"lost accepted thresholds or edges")
    pairs=[("g64","g128"),("g128","g256"),("g256","g512")]
    high="g1024" if "g1024" in runs else "g512"
    if high=="g1024":pairs.append(("g512","g1024"))
    if "adaptive" in runs:pairs.append(("adaptive",high))
    rows=[dict(pair=x+"_"+y,**compare(runs[x],runs[y],sed)) for x,y in pairs]
    limits={}
    for k in rows[0]:
        if k.endswith("_transmission_mae") or k.endswith("_transmission_max"):limits[k]=a.transmission_limit
        elif k.endswith("_absorbed_l1_relative"):limits[k]=a.absorption_limit
        elif k.endswith("_max_stage_l1") or k.endswith("_volume_l1") or k.endswith("_total_relative"):limits[k]=a.rate_limit
        elif k=="fraction_max_stage_volume_mae":limits[k]=a.fraction_limit
    require(all(np.isfinite(v) and v>=0 for v in limits.values()),"invalid tolerances")
    result={r["pair"]:dict(metrics={k:v for k,v in r.items() if k!="pair"},within_limits=all(r[k]<=v for k,v in limits.items())) for r in rows}
    # Require two successive fine fixed-resolution comparisons and optional
    # adaptive comparison. No need for a monotonic per-channel error claim.
    fixed_ok=high=="g1024" and result["g256_g512"]["within_limits"] and result["g512_g1024"]["within_limits"]
    adapt_ok="adaptive" in runs and result["adaptive_"+high]["within_limits"] and any(s["split"]>0 for s in runs["adaptive"][0]["refinement_history"])
    gate="NOT_EVALUATED_NO_1024_OR_ADAPTIVE" if high!="g1024" or "adaptive" not in runs else ("PASS" if fixed_ok and adapt_ok else "NOT_MET")
    a.out_dir.mkdir(parents=True,exist_ok=False)
    with (a.out_dir/"comparison.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    report=dict(status="PASS_CONSERVATION",bounded_spectral_gate=gate,pairs=result,limits=limits,
        runs={k:{x:r[x] for x in ("requested_groups","actual_groups","adaptive","wall_seconds","heat_diagnostic_erg_s","primary_diagnostic_erg_s","escaped_energy_erg_s","absorbed_energy_erg_s","escaped_photon_s","absorbed_photon_s")} for k,(r,d,v) in runs.items()},
        scope="Absolute transmission, relative absorbed spectra and local modeled rate/heat comparison; fixed spatial mesh/HHeO feedback; no global volume or thermal balance claim.")
    report["emergent_gate"]="NOT_EVALUATED_NO_FINE_RENDER_PAIR"
    require(not (a.render_mid or a.render_coarse) or a.render_fine,"supply fine render")
    if a.render_fine:
        require(a.render_fine_key in runs,"selected fine shielding run")
        r2=render_read(a.render_fine,runs[a.render_fine_key][0])
        render_rows=[]
        if a.render_coarse:
            render_rows+=compare_render(render_read(a.render_coarse,runs["g64"][0]),r2,"g64_"+a.render_fine_key)
        if a.render_mid:
            require(a.render_fine_key=="g1024","fine convergence pair requires g512 and g1024")
            fine_rows=compare_render(render_read(a.render_mid,runs["g512"][0]),r2,"g512_g1024")
            render_rows+=fine_rows
            el=dict(intrinsic_rel=.05,emergent_rel=.05,profile_tv=.02,voxel_tv=.05,los_tv=.05,pv_tv=.05,
                    coverage_abs=.001,coverage_volume_l1=.001,centroid_rms_km_s=20.,dispersion_rms_km_s=20.)
            report["emission_comparison"]=summarize(fine_rows,el)
            report["emergent_gate"]="PASS" if report["emission_comparison"]["within_limits"] else "NOT_MET"
        if render_rows:
            with (a.out_dir/"emission_comparison.csv").open("w") as f:
                w=csv.DictWriter(f,fieldnames=list(render_rows[0]));w.writeheader();w.writerows(render_rows)
            report["render_comparison_rows"]=len(render_rows)
    report["integrated_gate"]="PASS" if gate==report["emergent_gate"]=="PASS" else (
        "NOT_MET" if "NOT_MET" in (gate,report["emergent_gate"]) else "NOT_EVALUATED")
    (a.out_dir/"REPORT.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("PASS_CONSERVATION",gate,report["emergent_gate"],report["integrated_gate"])
    return 2 if report["integrated_gate"]=="NOT_MET" else 0
if __name__=="__main__":raise SystemExit(main())
