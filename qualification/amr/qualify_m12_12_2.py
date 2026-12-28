#!/usr/bin/env python3
"""Audit the two new direct observer reports and all local output-map hashes."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from chianti_tools.rt.observer_transfer import FOURPI,RTOL
ROOT=Path(__file__).resolve().parents[2]
F=ROOT/"frozen-references/v0.6.12-M12.12.1"

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def require(ok,msg):
    if not ok:raise ValueError(msg)

def audit(directory,run):
    ref=F/(("legacy64" if run=="legacy64" else "native512")+"-REPORT.json")
    r=json.loads(ref.read_text());q=json.loads((directory/"REPORT.json").read_text())
    require(q["status"]=="PASS_M12122_DIRECT_OBSERVER" and q["accepted_run"]==run and q["rows"]==r["rows"]
            and q["intrinsic_report_sha256"]==sha(ref) and q["geometry_receipt_sha256"]==r["geometry_receipt_sha256"],"accepted input identity")
    expect=np.r_[r["totals"]["line_power_erg_s"],r["totals"]["free_free_power_erg_s"]]/FOURPI
    names=r["line_names"]+["ff:"+k for k in r["band_names"]]
    require(q["channels"]==names,"channel identity")
    np.testing.assert_allclose(q["thin_reference_erg_s_sr"],expect,rtol=RTOL,atol=0)
    seen=set();worst=0.
    for v in q["views"]:
        view=v["view"]
        require(view in {f"axis{i}-sign{s:+d}" for i in range(3) for s in (-1,1)} and view not in seen,"six distinct views")
        seen.add(view)
        path=directory/(view+".npz");require(sha(path)==v["sha256"],"observer map hash")
        with np.load(path,allow_pickle=False) as z:
            require(z["complete"].all(),"all 36 channels complete for this accepted scope")
            intrinsic=z["intrinsic_known"].sum((0,1));out=z["known_emergent"].sum((0,1))
            rem=z["internal_removed"].sum((0,1));fg=z["foreground_removed"].sum((0,1))
            np.testing.assert_allclose(intrinsic[1],expect,rtol=RTOL,atol=0)
            np.testing.assert_array_equal(intrinsic[0],0)
            np.testing.assert_array_equal(rem[:,1:],0);np.testing.assert_array_equal(fg,0)
            require(np.all(out>=0) and np.all(rem>=0),"nonnegative direct ledger")
            np.testing.assert_allclose(out+rem.sum(1)+fg.sum(1),intrinsic,rtol=RTOL,atol=0)
            np.testing.assert_allclose(z["material_volume_cm3"].sum(),r["volume_cm3"],rtol=RTOL,atol=0)
            for actual,k in [(intrinsic,"intrinsic_known_erg_s_sr"),(out,"known_emergent_erg_s_sr"),
                             (rem,"internal_removed_erg_s_sr"),(fg,"foreground_removed_erg_s_sr")]:
                np.testing.assert_allclose(actual,v[k],rtol=RTOL,atol=0)
            require(np.all(z["missing_source_volume_cm3"]==0) and np.all(z["missing_extinction_volume_cm3"]==0),"complete support ledger")
            rel=np.abs(out+rem.sum(1)+fg.sum(1)-intrinsic)/np.maximum(intrinsic,np.finfo(float).tiny)
            worst=max(worst,float(rel.max()))
    require(len(seen)==6,"six views required")
    return dict(run=run,rows=r["rows"],views=len(seen),max_relative_channel_closure=worst,report_sha256=sha(directory/"REPORT.json"))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--legacy64",required=True,type=Path);p.add_argument("--native512",required=True,type=Path)
    p.add_argument("--report",required=True,type=Path);a=p.parse_args()
    result=dict(status="PASS_M12122_DIRECT_OBSERVER_AUDIT",results=[audit(a.legacy64,"legacy64"),audit(a.native512,"strong8")],
                scope="fixed-state directional BF-only selected static lines and grey FF band diagnostic; six axial views only")
    a.report.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result["status"])
if __name__=="__main__":main()
