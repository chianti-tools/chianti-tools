#!/usr/bin/env python3
"""New native stream parity against one authenticated M12.12.4 physical window."""
import argparse,hashlib,json,time,resource
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose,assert_array_equal
from observer_m12_12_4 import (ROOT,F,accepted_inputs,require,velocities,WINDOWS,
    select_ground_transition,ground_state_line,PRIORITY_MASS,source_window,sha)
from chianti_tools.rt import LeafIndex,ObserverSources,stream_observer_map,line_ppv,field_spectrum
from chianti_tools.rt.energy import EnergyGrid

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("intrinsic","stage","atomic-root","chianti-root","library","prior-products","report"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--max-groups",type=int,default=4096);p.add_argument("--threads",type=int,default=2)
    p.add_argument("--max-mib",type=int,default=128);a=p.parse_args()
    r,mesh,src,state,_,meta=accepted_inputs("strong8",a.intrinsic,None,a.stage)
    f4=ROOT/"frozen-references/v0.6.12-M12.12.4/native512-REPORT.json"
    q= json.loads(f4.read_text());f3=F/"native512-REPORT.json";old=json.loads(f3.read_text())
    require(q["status"]=="PASS_M12124_SCOPED" and q["previous_report_sha256"]==sha(f3)
        and q["intrinsic_report_sha256"]==sha(a.intrinsic/"REPORT.json")
        and q["geometry_receipt_sha256"]==r["geometry_receipt_sha256"]
        and q["gaunt_sha256"]==r["gaunt_sha256"] and (a.chianti_root/"VERSION").read_text().strip()=="11.0.2","accepted identities")
    velocity,prov=velocities("strong8",mesh,a.stage)
    require(hashlib.sha256(np.ascontiguousarray(velocity,dtype="<f8").tobytes()).hexdigest()==q["velocity_sha256"],"velocity receipt")
    label,_,_,names,zs,trans=next(w for w in WINDOWS if w[0]=="OVIII")
    j=[src.names.index(k) for k in names];lines=ObserverSources(mesh,names,src.known[:,j],src.complete[:,j],src.provenance)
    t,g,pv=select_ground_transition(a.chianti_root,*trans)
    bb=[ground_state_line(state,t,g,pv,velocity,turbulent_b_cm_s=0.)]
    rec=next(w for w in old["windows"] if w["window"]==label)["bb_transitions"][0]
    require(t.provenance==rec["provenance"] and t.wavelength_A==rec["wavelength_A"] and t.f_lu==rec["f_lu"] and g==rec["damping_s"],"BB receipt")
    rec4=next(w for w in q["windows"] if w["window"]==label);raw=a.prior_products/rec4["file"]
    require(sha(raw)==rec4["sha256"],"frozen product bytes")
    start=time.perf_counter()
    with np.load(raw,allow_pickle=False) as z:
        grid=EnergyGrid(z["energy_fine"]);h=z["h_edges_cm"];v=z["v_edges_cm"]
        wave=meta["wavelength_A"][j];mass=[PRIORITY_MASS[k] for k in zs]
        s,x=source_window(mesh,state,lines,wave,mass,velocity,prov,bb,grid,np.array([1.,0.,0.]),a,q["gaunt_sha256"])
        idx=LeafIndex(mesh);kw=dict(axis=0,library=a.library,threads=a.threads,max_bytes=a.max_mib*1024**2)
        u=stream_observer_map(idx,s,x,h,v,ray_batch=4,**kw)
        assert_array_equal(u["complete"].all(2),z["fine_complete"])
        assert_array_equal(np.array(u["components"]),z["components"])
        for actual,key in ((u["known_emergent"].sum(2),"fine"),(u["intrinsic_known"][:,:,1],"fine_intrinsic"),
            (u["internal_removed"][:,:,1],"fine_removed"),(u["material_volume_cm3"],"volume"),
            (line_ppv(u,names[0],wave[0])["known_ppv"],"ppv"),(field_spectrum(u)["known"],"field_spectrum")):
            expected=z[key][0] if key=="ppv" else z[key]
            assert_allclose(actual,expected,rtol=2e-12,atol=0,err_msg=key)
        f=stream_observer_map(idx,s,x,h,v,ray_batch=8,retain_maps=False,**kw)
        assert_allclose(f["known_emergent"],u["known_emergent"].sum((0,1)),rtol=2e-12,atol=0)
    report=dict(status="PASS_M12126_PHYSICAL_WINDOW",window=label,rows=mesh.nleaf,groups=len(grid.edges_eV)-1,
        accepted_product_sha256=sha(raw),accepted_report_sha256=sha(f4),library_sha256=sha(a.library),
        ray_count=u["ray_count"],segment_count=u["segment_count"],estimated_storage_bytes=max(u["estimated_storage_bytes"],f["estimated_storage_bytes"]),
        process_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,seconds=time.perf_counter()-start,
        scope="one frozen native512 OVIII direct spectral window; not a new ionization solve")
    require(not a.report.exists(),"new report output")
    a.report.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n");print(report["status"])

if __name__=="__main__":main()
