#!/usr/bin/env python3
"""Scoped analytic M12.9.1 qualification; no CHIANTI, snapshot or atomic replay."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import time

import numpy as np
from chianti_tools import __version__
from chianti_tools.rt.amr_geometry import LeafMesh, LeafIndex
from chianti_tools.rt.amr_rays import Ray, trace_ray
from chianti_tools.rt.amr_transfer import CellField, integrate_column, formal_transfer

ROOT=Path(__file__).resolve().parents[2]
RTOL=2e-12
ANCESTOR_SHA256="1a77e8e5c9093a9624e53dfdee4acf7cb5c8e9294e79e7b8fdbf63b6927aa8a2"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-dir",type=Path,required=True)
    p.add_argument("--uniform-size",type=int,default=64,choices=(8,16,32,64,128))
    a=p.parse_args()
    a.out_dir.mkdir(parents=True,exist_ok=False)
    report=dict(milestone="M12.9.1",version=__version__,ancestor_sha256=ANCESTOR_SHA256,
                status="FAIL",scope="manufactured geometry and fixed-coefficient transfer only",
                python=sys.version,platform=platform.platform(),numpy=np.__version__,
                physical_validation=False,prior_campaigns_repeated=False,relative_tolerance=RTOL)
    try:
        env=dict(os.environ,PYTHONPATH=str(ROOT/"src"),CHIANTI_TOOLS_NO_PROMPT="1")
        t0=time.perf_counter()
        result=subprocess.run([sys.executable,"-m","unittest","discover","-s","tests","-p",
                               "test_m12_9_1.py","-v"],cwd=ROOT,env=env,text=True,
                              stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        (a.out_dir/"focused-tests.log").write_text(result.stdout)
        if result.returncode:
            raise RuntimeError("focused tests failed")
        import re
        report["focused_tests"]=int(re.search(r"Ran (\d+) tests?",result.stdout).group(1))
        report["focused_wall_s"]=time.perf_counter()-t0
        # Uniform benchmark: independent analytic x-plane chord; rays stay
        # strictly within both transverse faces. All quantities are cgs.
        pc=3.0856775814913673e18
        R=50*pc
        n=a.uniform_size
        t0=time.perf_counter()
        mesh=LeafMesh.uniform([-R]*3,[R]*3,[n]*3)
        index=LeafIndex(mesh)
        build=time.perf_counter()-t0
        density=CellField(mesh,np.full(mesh.nleaf,2e-4))
        opacity=CellField(mesh,np.full(mesh.nleaf,2e-21))
        emission=CellField(mesh,np.full(mesh.nleaf,3e-22))
        rng=np.random.default_rng(1291)
        rows=[]; max_error={k:0. for k in ("chord","column","tau","intensity","volume")}
        max_error["volume"]=abs(mesh.volume_cm3.sum()/((2*R)**3)-1)
        t0=time.perf_counter()
        for i in range(32):
            y,z=rng.uniform(-.3,.3,2)*R
            dy,dz=rng.uniform(-.15,.15,2)
            ray=Ray([-2*R,y,z],[1,dy,dz],5*R)
            path=trace_ray(index,ray)
            L=2*R/ray.direction[0]
            column=integrate_column(path,density)
            r=formal_transfer(path,opacity,[1.],emission=emission)
            exacttau=2e-21*L
            expected=dict(chord=L,column=2e-4*L,tau=exacttau,
                          intensity=np.exp(-exacttau)+.15*(-np.expm1(-exacttau)))
            actual=dict(chord=path.material_length_cm,column=float(column.total[0]),
                        tau=float(r.optical_depth.total[0]),intensity=float(r.outgoing[0]))
            errs={k:abs(actual[k]/v-1) for k,v in expected.items()}
            for k,e in errs.items():
                max_error[k]=max(max_error[k],e)
            if not r.complete[0] or any(not np.isfinite(e) or e>RTOL for e in errs.values()):
                raise RuntimeError("uniform analytic chord/transfer failed")
            rows.append(dict(ray=i,segments=len(path.rows),tested_leaves=path.tested_leaves,
                             visited_nodes=path.visited_nodes,relative_errors=errs))
        elapsed=time.perf_counter()-t0
        if max_error["volume"]>RTOL:
            raise RuntimeError("uniform volume closure failed")
        if max(r["tested_leaves"] for r in rows)>=mesh.nleaf//2:
            raise RuntimeError("index failed to prune test rays")
        report["uniform_fixture"]=dict(shape=[n]*3,leaves=mesh.nleaf,
                    geometry_sha256=mesh.geometry_sha256,ray_count=len(rows),index_build_s=build,
                    trace_and_transfer_s=elapsed,max_relative_error=max_error,
                    max_tested_leaves=max(r["tested_leaves"] for r in rows),
                    max_segments=max(r["segments"] for r in rows),
                    max_tested_fraction=max(r["tested_leaves"] for r in rows)/mesh.nleaf,
                    rays=rows)
        report["source_sha256"]={n:sha(ROOT/n) for n in (
            "src/chianti_tools/rt/amr_geometry.py","src/chianti_tools/rt/amr_rays.py",
            "src/chianti_tools/rt/amr_transfer.py","tests/test_m12_9_1.py",
            "qualification/amr/qualify_m12_9_1.py")}
        report["status"]="PASS"
    except Exception as e:
        report["error"]=str(e)
        raise
    finally:
        (a.out_dir/"REPORT.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(f"PASS M12.9.1: {report['focused_tests']} focused tests, {n}^3, 32 analytic rays",flush=True)
    print(json.dumps(report["uniform_fixture"]["max_relative_error"],sort_keys=True),flush=True)


if __name__=="__main__":
    main()
