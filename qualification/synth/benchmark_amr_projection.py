#!/usr/bin/env python3
"""Synthetic M11.4 11-level, 20.4-million-leaf benchmark."""
import argparse,json
from pathlib import Path
from benchmark_leaf_geometry import nested_chunks
from qualify_amr_projection import qualify

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=int,default=128)
    p.add_argument("--max-level",type=int,default=10)
    p.add_argument("--bins",type=int,default=128)
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--out",type=Path,default=Path("amr_benchmark.json"))
    a=p.parse_args()
    L=3.085677580962325e23
    r=qualify(lambda:nested_chunks(a.root,a.max_level,a.chunk_size),
        [-L/2]*3,[L/2]*3,L**3*1e-24,axis="y",bins=a.bins,chunk_size=a.chunk_size)
    count=(a.root**3-(a.root//2)**3)*a.max_level+a.root**3
    if r["cells"]!=count: r["status"]="FAIL"
    print(json.dumps(r,indent=2)); a.out.write_text(json.dumps(r,indent=2)+"\n")
    return int(r["status"]!="PASS")

if __name__=="__main__": raise SystemExit(main())
