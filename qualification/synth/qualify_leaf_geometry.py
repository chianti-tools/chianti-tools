#!/usr/bin/env python3
"""M11.3 global leaf partition and conservation; no CHIANTI data required."""
import argparse
import json
import time
from pathlib import Path
from chianti_tools import synth


def qualify(path,kind,units,chunk_size,reference=None):
    if kind=="blackholeweather":
        meta=synth.blackholeweather_metadata(path)
        r=synth.validate_leaf_geometry(synth.iter_blackholeweather(path,chunk_size=chunk_size),
                 expected_mass_g=meta["source_mass_g"],expected_cell_count=meta["source_cell_count"])
        r["assigned_mass_ratio"]=r["mass_g"]/meta["assigned_mass_g"]
        r["gates"]["assigned_mass"]=abs(r["assigned_mass_ratio"]-1)<=1e-10
        r["status"]="PASS" if all(r["gates"].values()) else "FAIL"
        return r
    c=synth.read_snapshot(path,format="athenak" if kind=="athenak_bin" else kind,units=units)
    if reference is not None:
        return synth.validate_leaf_geometry(c,expected_mass_g=reference["mass_g"],
                                            expected_cell_count=reference["cells"])
    return synth.validate_leaf_geometry(c)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("athenapp","athenak","athenapk","athenak-bin","blackholeweather"):
        p.add_argument("--"+k,type=Path)
    p.add_argument("--chunk-size",type=int,default=None)
    defaults=synth.CodeUnits()
    p.add_argument("--length-cm",type=float,default=defaults.length_cm)
    p.add_argument("--time-s",type=float,default=defaults.time_s)
    p.add_argument("--mass-g",type=float,default=defaults.mass_g)
    p.add_argument("--reference-json",type=Path,
                   help="M11.2 PASS report for the SAME snapshots and units; compare native mass/count")
    p.add_argument("--out",type=Path,default=Path("leaf_qualification.json"))
    a=p.parse_args()
    units=synth.CodeUnits(a.length_cm,a.time_s,a.mass_g)
    refs={} if a.reference_json is None else json.loads(a.reference_json.read_text())
    results={}
    for k in ("athenapp","athenak","athenapk","athenak_bin","blackholeweather"):
        path=getattr(a,k)
        if path is None: continue
        start=time.perf_counter()
        try:
            ref=refs.get(k)
            if a.reference_json is not None and k!="blackholeweather":
                if ref is None or ref.get("status")!="PASS":
                    raise ValueError("No accepted reference for requested native snapshot")
            r=qualify(path,k,units,a.chunk_size,ref)
        except Exception as e: r=dict(status="FAIL",error=f"{type(e).__name__}: {e}")
        r["seconds"]=time.perf_counter()-start
        r["file"]=str(path)
        results[k]=r
        print(k,r["status"],flush=True)
    if not results: p.error("Supply at least one snapshot")
    a.out.write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))
    return int(any(x["status"]!="PASS" for x in results.values()))


if __name__=="__main__": raise SystemExit(main())
