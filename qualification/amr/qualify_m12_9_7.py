#!/usr/bin/env python3
"""Read-only output audit for the new 33-line bounded BHW workstation runs."""
import argparse,csv,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
def audit(path):
    r=json.loads((path/"REPORT.json").read_text())
    assert r["status"]=="PASS" and r["max_residual"]<=1e-7 and r["angular_energy_closure"]<=1e-10 and r["warm_stationarity_residual"]<=1e-7
    with (path/"selected_line_spectrum.csv").open() as fp:rows=list(csv.DictReader(fp))
    expected=json.loads((ROOT/"examples/bhw_uniform64/reference_inputs.json").read_text())["physical_input_metadata"]["line_names"]
    assert [x["line"] for x in rows]==expected
    with np.load(path/"geometry.npz") as g:
        assert len(g["ids"])==r["emission_leaves"]
        assert np.allclose(g["phase_moments"][:,:,:3].sum(0),g["native_totals"][:,:3],rtol=2e-8)
    with np.load(path/"velocity_profiles.npz") as p:
        assert list(p["line_names"])==expected
        power=p["profiles"].sum(2)+p["tails"].sum(2)+p["unprofiled_power"]
        np.testing.assert_allclose(power,[[float(row[f"emergent_{a}_isotropic_equiv_erg_s"]) for a in "xyz"] for row in rows],rtol=2e-10,atol=0)
    coverage=[]
    for row in rows:
        name=row["line"];intrinsic=float(row["intrinsic_erg_s"])
        with np.load(path/"maps"/(name+".npz")) as m:
            np.testing.assert_allclose(m["intrinsic_voxel_power"].sum(),intrinsic,rtol=2e-10,atol=0)
            c=m["known_geometric_fraction"]
            assert np.isfinite(c).all() and np.all((c>=0)&(c<=1+2e-8))
        with np.load(path/"ppv"/(name+".npz")) as p:
            for axis,a in enumerate("xyz"):
                np.testing.assert_allclose(p[a+"_pv_horizontal"].sum(0),p["profile"][axis],rtol=2e-10,atol=0)
                np.testing.assert_allclose(p[a+"_pv_vertical"].sum(0),p["profile"][axis],rtol=2e-10,atol=0)
                np.testing.assert_allclose(p[a+"_moments"][0].sum(),p["profile"][axis].sum()+p["tails"][axis].sum(),rtol=2e-10,atol=0)
        assert any((path/"figures"/(name+"."+f)).exists() for f in ("png","pdf"))
        assert any((path/"figures"/(name+"_kinematics."+f)).exists() for f in ("png","pdf"))
        coverage.append(float(row["known_geometric_fraction"]))
    return dict(geometry=r["geometry"],emission_leaves=r["emission_leaves"],shield_side=r["shield_side"],wall_seconds=r["wall_seconds"],min_known_geometric_fraction=min(coverage),snapshot_sha256=r["snapshot_sha256"],sed_sha256=r["sed_sha256"],input_manifest=r["input_manifest"],rank_count=r["rank_count"])
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--uniform",type=Path,required=True);p.add_argument("--adaptive",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();u,v=audit(a.uniform),audit(a.adaptive)
    assert u["geometry"]=="uniform" and u["emission_leaves"]==64**3 and v["geometry"]=="adaptive" and v["emission_leaves"]<=64**3
    for k in ("snapshot_sha256","sed_sha256","input_manifest","shield_side"):assert u[k]==v[k],k
    with a.out.open("x") as fp:json.dump(dict(status="PASS",uniform=u,adaptive=v,scope="integration and conservation only; no spatial convergence or previous qualification replay"),fp,indent=2)
    print("PASS M12.9.7 Uniform64 and bounded adaptive 33-line output audit")
if __name__=="__main__":main()
