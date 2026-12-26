#!/usr/bin/env python3
"""Run the accepted BHW application using prepared, identity-checked inputs."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

def main():
    root = Path(__file__).resolve().parents[1]
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("snapshot", "inputs", "uniform-reference", "emission-reference",
              "bound-free-run", "chianti-root", "atomic-root", "library", "out-dir"):
        p.add_argument("--" + k, required=True, type=Path)
    p.add_argument("--ranks", type=int, default=8)
    p.add_argument("--geometries", nargs="+", choices=("u64", "a64", "a128"), default=["a64"])
    a = p.parse_args()
    if a.ranks < 1 or len(set(a.geometries)) != len(a.geometries):
        p.error("positive ranks and distinct geometries required")
    out = a.out_dir.resolve()
    if out.exists():
        p.error("choose a fresh output directory")
    env = dict(os.environ, PYTHONPATH=str(root / "src"), CHIANTI_TOOLS_NO_PROMPT="1",
               MPLBACKEND="Agg", OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1")
    common = ["--inputs", str(a.inputs.resolve()), "--chianti-root", str(a.chianti_root.resolve()),
              "--atomic-root", str(a.atomic_root.resolve()), "--library", str(a.library.resolve())]
    def run(script, args, mpi=True):
        cmd = (["mpiexec", "-n", str(a.ranks)] if mpi else []) + [
            sys.executable, "-u", str(root / "examples/bhw_uniform64" / script)] + common + args
        subprocess.run(cmd, env=env, cwd=root, check=True)
    shield = out / "shield"
    run("shield_m12_10_8.py", ["--snapshot", str(a.snapshot.resolve()),
        "--uniform-reference", str(a.uniform_reference.resolve()),
        "--bound-free-run", str(a.bound_free_run.resolve()), "--out-dir", str(shield)])
    for geom in a.geometries:
        run("run_m12_10_8.py", ["--geometry", geom, "--emission-reference",
            str(a.emission_reference.resolve()), "--bound-free-run", str(shield),
            "--threads", "1", "--formats", "png", "pdf", "--out-dir", str(out / geom)])
    run("spectra_m12_10_8.py", ["--bound-free-run", str(shield), "--rays", "6",
        "--formats", "png", "pdf", "--out-dir", str(out / "spectra")], mpi=False)

if __name__ == "__main__":
    main()
