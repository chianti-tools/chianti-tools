#!/usr/bin/env python3
"""M11.4 positive footprint projection: mass-weighted test field, not CIE."""
import argparse,json,time
from pathlib import Path
import numpy as np
from chianti_tools import synth

def qualify(factory,lo,hi,mass,axis="z",crop=False,bins=128,chunk_size=65536):
    d="xyz".index(axis); h,v=[i for i in range(3) if i!=d]
    lo,hi=np.asarray(lo),np.asarray(hi)
    if crop:
        left=lo+(hi-lo)*np.array([.177,.213,.291])
        right=lo+(hi-lo)*np.array([.623,.781,.819])
        he=np.linspace(left[h],right[h],bins+1)
        ve=left[v]+(right[v]-left[v])*np.linspace(0,1,bins+2)**1.2
        depth=(left[d],right[d])
    else:
        left,right=lo,hi
        he=np.linspace(lo[h],hi[h],bins+1); ve=np.linspace(lo[v],hi[v],bins+1)
        depth=None
    reference=[0.,0.]
    def field(c):
        # Independent clipped volume reference, accumulated from coordinates.
        p=np.asarray(c.position_cm); w=np.asarray(c.width_cm)
        intersection=np.maximum(0,np.minimum(p+w/2,right[:,None])-np.maximum(p-w/2,left[:,None]))
        V=intersection.prod(axis=0)
        reference[0]+=float(np.sum(V*c.mass_density))
        reference[1]+=float(V.sum())
        # 1 erg/s/g specific power: numerical luminosity equals mass.
        return c.mass_density
    start=time.perf_counter()
    m=synth.project_amr(factory(),field,axis=axis,horizontal_edges_cm=he,
        vertical_edges_cm=ve,depth_cm=depth,chunk_size=chunk_size)
    rel=lambda a,b: abs(a-b)/max(abs(b),np.finfo(float).tiny)
    gates={
        "full_mass":rel(m.input_luminosity,mass)<1e-10,
        "luminosity_budget":rel(m.total_luminosity+m.lost_luminosity,m.input_luminosity)<1e-9,
        "window_mass":rel(m.total_luminosity,reference[0])<1e-9,
        "window_volume":rel(m.volume_map_cm3.sum(),reference[1])<1e-9,
        "analytic_volume":rel(m.volume_map_cm3.sum(),np.prod(right-left))<1e-9,
        "pixel_path_length":float(np.max(np.abs(m.path_length_cm/(right[d]-left[d])-1)))<1e-8,
        "surface_brightness":rel(np.sum(m.surface_brightness*m.pixel_area_cm2*4*np.pi),m.total_luminosity)<1e-12,
        "positive":bool(np.all(m.luminosity_map>=0))}
    gates={k:bool(v) for k,v in gates.items()}
    return dict(status="PASS" if all(gates.values()) else "FAIL",gates=gates,
        cells=m.cells,shape=list(m.luminosity_map.shape),mass_proxy_erg_s=m.total_luminosity,
        mass_relative_error=rel(m.total_luminosity,reference[0]),
        max_path_length_relative_error=float(np.max(np.abs(m.path_length_cm/(right[d]-left[d])-1))),
        lost_luminosity=m.lost_luminosity,seconds=time.perf_counter()-start)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("athenapp","athenak","athenapk","blackholeweather"): p.add_argument("--"+k,type=Path)
    p.add_argument("--reference-json",type=Path,required=True,help="Accepted M11.3 report for identical snapshots")
    p.add_argument("--bins",type=int,default=128)
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--out",type=Path,default=Path("amr_projection.json"))
    a=p.parse_args()
    refs=json.loads(a.reference_json.read_text()); results={}
    for kind in ("athenapp","athenak","athenapk","blackholeweather"):
        path=getattr(a,kind)
        if path is None: continue
        try:
            ref=refs[kind]
            if ref["status"]!="PASS": raise ValueError("M11.3 geometry not accepted")
            if kind=="blackholeweather":
                factory=lambda:synth.iter_blackholeweather(path,chunk_size=a.chunk_size)
            else:
                c=synth.read_snapshot(path,format=kind)
                factory=lambda:c
            cases={}
            for axis,crop in [('x',False),('y',False),('z',False),('y',True)]:
                name=axis+("_crop" if crop else "_full")
                cases[name]=qualify(factory,ref["domain_left_cm"],ref["domain_right_cm"],ref["mass_g"],
                    axis,crop,a.bins,a.chunk_size)
                print(kind,name,cases[name]["status"],flush=True)
            r=dict(status="PASS" if all(x["status"]=="PASS" and x["cells"]==ref["cells"] for x in cases.values()) else "FAIL",cases=cases)
        except Exception as e: r=dict(status="FAIL",error=f"{type(e).__name__}: {e}")
        results[kind]=r
    if not results: p.error("Supply at least one snapshot")
    a.out.write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))
    return int(any(r["status"]!="PASS" for r in results.values()))
if __name__=="__main__": raise SystemExit(main())
