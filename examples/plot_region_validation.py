#!/usr/bin/env python3
"""Plot M10.11 measured sphere-volume convergence from qualification JSON."""
import argparse
import json
from pathlib import Path
import matplotlib.pyplot as plt

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("json",type=Path)
    p.add_argument("--out",type=Path,default=Path("region_convergence.png"))
    a=p.parse_args()
    results=json.loads(a.json.read_text())
    fig,ax=plt.subplots(figsize=(7.2,4.5),layout="constrained")
    for name,label,marker in [("athenapp","Athena++","o"),("athenak","AthenaK","s"),("athenapk","AthenaPK","x")]:
        c=results[name]["geometry"]["sphere_convergence"]
        ax.loglog([v["subdivisions"] for v in c],
                  [max(v["relative_error"],1e-16) for v in c],
                  marker=marker, label=label)
    ax.axhline(results["sphere_volume_gate"],color="0.45",ls="--",label="Acceptance limit")
    ax.set(xticks=[1,2,4,8],xlabel="Subdivisions per cell axis",
           ylabel="Absolute relative volume error",
           title="Fractional spherical region: analytic volume comparison")
    ax.set_xticklabels(["1","2","4","8"])
    ax.grid(True,which="both",alpha=.22)
    ax.legend()
    fig.savefig(a.out,dpi=180)
if __name__=="__main__": main()
