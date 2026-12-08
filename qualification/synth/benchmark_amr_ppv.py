#!/usr/bin/env python3
"""Synthetic 20.4-million-leaf velocity-resolved disk PPV benchmark."""
import argparse,json
from pathlib import Path
from benchmark_leaf_geometry import nested_chunks
from qualify_amr_ppv import qualify

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=int,default=128)
    p.add_argument("--max-level",type=int,default=10)
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--bins",type=int,default=128)
    p.add_argument("--work-dir",type=Path,default=Path("."))
    p.add_argument("--out",type=Path,default=Path("amr_ppv_benchmark.json"))
    a=p.parse_args()
    L=3.085677580962325e23
    ref=dict(domain_left_cm=[-L/2]*3,domain_right_cm=[L/2]*3,mass_g=L**3*1e-24,
        cells=(a.root**3-(a.root//2)**3)*a.max_level+a.root**3)
    def factory(size):
        for c in nested_chunks(a.root,a.max_level,size):
            c.velocity_cm_s=(c.velocity_cm_s[0],c.position_cm[1]/L*2e8,c.velocity_cm_s[2])
            yield c
    r=qualify(factory,ref,a.work_dir,chunk_size=a.chunk_size,bins=a.bins,export_fits=False)
    try:
        import resource,sys
        r["peak_rss_bytes"]=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1 if sys.platform=="darwin" else 1024)
    except ImportError: pass
    print(json.dumps(r,indent=2)); a.out.write_text(json.dumps(r,indent=2)+"\n")
    return int(r["status"]!="PASS")
if __name__=="__main__": raise SystemExit(main())
