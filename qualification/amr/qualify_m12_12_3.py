#!/usr/bin/env python3
"""Audit scoped M12.12.3 raw window products against frozen references."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.observer_spectrum import finite_window_ew
from chianti_tools.rt.observer_transfer import FOURPI,RTOL
ROOT=Path(__file__).resolve().parents[2]
F1=ROOT/"frozen-references/v0.6.12-M12.12.1"
F2=ROOT/"frozen-references/v0.6.12-M12.12.2"
BOUNDS={"SII_doublet":(1.80,1.90),"OVIII":(635.,675.),"FeK_blend":(6500.,7100.)}
EXPECTED={"SII_doublet":("SII_6716","SII_6731"),"OVIII":("OVIII_18p97",),
          "FeK_blend":("FeXXV_w","FeXXV_x","FeXXV_y","FeXXV_z","FeXXVI_Lyalpha1","FeXXVI_Lyalpha2")}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def require(ok,msg):
    if not ok:raise ValueError(msg)
def audit(directory,name,run):
    ref1=F1/(name+"-REPORT.json");ref2=F2/(name+"-REPORT.json")
    f=json.loads(ref1.read_text());q=json.loads((directory/"REPORT.json").read_text())
    require(q["status"] in ("PASS_M12123_SCOPED","PARTIAL_M12123_SCOPED") and q["accepted_run"]==run and q["rows"]==f["rows"],"scope/rows")
    require(q["intrinsic_report_sha256"]==sha(ref1) and q["observer_report_sha256"]==sha(ref2)
            and q["geometry_receipt_sha256"]==f["geometry_receipt_sha256"] and q["gaunt_sha256"]==f["gaunt_sha256"],"frozen input identity")
    seen=set();worst=0;all_complete=True
    for r in q["windows"]:
        key=(r["window"],r["view"]);require(key not in seen and key[0] in EXPECTED and key[1] in ("axis0-sign-1","axis0-sign+1"),"window/view identity");seen.add(key)
        require(r["file"]==f"{key[0]}-{key[1]}.npz" and sha(directory/r["file"])==r["sha256"],"raw window identity")
        names=EXPECTED[key[0]];expect=np.asarray(f["totals"]["line_power_erg_s"])[[f["line_names"].index(k) for k in names]]/FOURPI
        with np.load(directory/r["file"],allow_pickle=False) as z:
            require(tuple(z["components"])==names+("continuum",) and tuple(r["components"])==tuple(z["components"]),"source component identity")
            e=EnergyGrid(z["energy_edges_eV"]);g=len(e.edges_eV)-1;n=len(names)+1
            require((e.edges_eV[0],e.edges_eV[-1])==BOUNDS[key[0]] and g==r["groups"],"finite window boundary identity")
            I,O,R,G,C=(z[k] for k in ("intrinsic","emergent","internal_removed","foreground_removed","complete"))
            require(I.shape==O.shape==C.shape==(2,n,g) and R.shape==G.shape==(2,3,n,g) and C.dtype.kind=="b","ledger geometry")
            require(np.isfinite(I).all() and np.isfinite(O).all() and np.all(I>=0) and np.all(O>=0) and np.all(O<=I*(1+RTOL)),"direct bound")
            require(np.all(I[0]==0) and np.all(R[:,2][C]==0) and np.all(G.sum(1)[C]==0),"no boundary/scattering/foreground")
            require(np.isfinite(R.sum(1)[C]).all() and np.all(R[np.broadcast_to(C[:,None],R.shape)]>=0),"nonnegative removal")
            np.testing.assert_allclose(z["original_line"],expect,rtol=RTOL,atol=0)
            np.testing.assert_allclose(I[1,:-1].sum(1)+z["tails"].sum(1)+z["unresolved"],expect,rtol=RTOL,atol=0)
            np.testing.assert_allclose(z["tails"],r["tails_erg_s_sr"],rtol=RTOL,atol=0)
            np.testing.assert_allclose(z["unresolved"],r["unresolved_erg_s_sr"],rtol=RTOL,atol=0)
            np.testing.assert_allclose(I[1,:-1].sum(1),r["window_line_erg_s_sr"],rtol=RTOL,atol=0)
            np.testing.assert_allclose((O+R.sum(1)+G.sum(1))[C],I[C],rtol=RTOL,atol=0)
            good=C.all((0,1));np.testing.assert_array_equal(np.isfinite(z["total"]),good)
            np.testing.assert_allclose(z["total"][good],O.sum((0,1))[good],rtol=RTOL,atol=0)
            np.testing.assert_allclose(z["material_volume_cm3"].sum(),f["volume_cm3"],rtol=RTOL,atol=0)
            require(hashlib.sha256(np.ascontiguousarray(z["velocity_cm_s"],dtype="<f8").tobytes()).hexdigest()==q["velocity_sha256"],"velocity payload identity")
            if run=="legacy64":require(np.all(z["velocity_cm_s"]==0),"legacy static control")
            require(len(z["ids"])==q["rows"] and len(np.unique(z["ids"]))==q["rows"],"velocity row identity")
            v=finite_window_ew(e,z["total"],z["continuum_control"])
            require(v["complete"]==r["ew"]["complete"] and bool(C.all())==r["complete"] and int(good.sum())==r["complete_groups"],"support/EW ledger")
            if v["complete"]:
                for k in ("ew_eV","ew_A"):np.testing.assert_allclose(v[k],r["ew"][k],rtol=RTOL,atol=0)
            rel=np.max(np.abs((O+R.sum(1)+G.sum(1)-I)[C])/np.maximum(I[C],np.finfo(float).tiny),initial=0)
            np.testing.assert_allclose(rel,r["max_relative_closure"],rtol=RTOL,atol=0)
            require(len(r["bb_transitions"])==(1 if key[0]=="OVIII" else 0),"selected BB provenance")
            if key[0]!="OVIII":require(np.all(R[:,1][C]==0),"unrequested BB")
            else:
                t=r["bb_transitions"][0];require(t["Z"]==8 and t["q"]==7 and t["lower"]==1 and abs(t["wavelength_A"]-18.97)<=.03 and t["f_lu"]>0 and t["damping_s"]>0 and bool(t["provenance"]) and "ground-level" in t["population_provenance"],"qualified selected O VIII identity")
            worst=max(worst,float(rel));all_complete &= bool(C.all())
    require(len(seen)==6 and (q["status"]=="PASS_M12123_SCOPED")==all_complete,"six windows/directions and status")
    return dict(run=run,rows=q["rows"],windows=len(seen),complete=all_complete,max_relative_closure=worst,report_sha256=sha(directory/"REPORT.json"))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--legacy64",required=True,type=Path);p.add_argument("--native512",required=True,type=Path);p.add_argument("--report",required=True,type=Path);a=p.parse_args()
    results=[audit(a.legacy64,"legacy64","legacy64"),audit(a.native512,"native512","strong8")]
    status="PASS_M12123_SCOPED_AUDIT" if all(x["complete"] for x in results) else "PARTIAL_M12123_SCOPED_AUDIT"
    a.report.write_text(json.dumps(dict(status=status,results=results,scope="raw window hashes and scoped fixed-state ledgers; not all-frequency/angle convergence"),indent=2,allow_nan=False)+"\n")
    print(status)
if __name__=="__main__":main()
