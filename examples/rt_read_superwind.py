#!/usr/bin/env python3
"""Read a paired spherical superwind snapshot without a CHIANTI calculation.

python examples/rt_read_superwind.py --benchmark-root ../superwind-1d-benchmark \
    --run-dir ../superwind-1d-benchmark/runs/production/nei_pie_rt --index 20
"""
import argparse, json
from pathlib import Path
from chianti_tools import rt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--benchmark-root',type=Path,required=True)
    p.add_argument('--run-dir',type=Path,required=True)
    p.add_argument('--index',type=int,default=20)
    a=p.parse_args();r=a.run_dir
    s=rt.read_superwind_state(r/f'superwind.prim.{a.index:05d}.athdf',r/f'superwind.uov.{a.index:05d}.athdf',r/'input.in',a.benchmark_root/'atomic/abundances.dat')
    print(json.dumps(dict(time_Myr=s.time_Myr,cycles=s.cycles,fraction_origin=s.fraction_origin,full_sphere=s.integrals(),input_wedge=s.integrals(wedge=True),mask_counts={k:int(v.sum()) for k,v in s.masks.items()},provenance=dict(s.provenance)),indent=2))
if __name__=='__main__':main()
