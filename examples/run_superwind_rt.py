#!/usr/bin/env python3
"""Run the accepted 32/64/128 superwind native-shell prefix comparison."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

def main():
    root = Path(__file__).resolve().parents[1]
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("prim", "uov", "input", "abundance", "sed", "chianti-root",
              "atomic-root", "library", "out-dir"):
        p.add_argument("--" + k, required=True, type=Path)
    p.add_argument("--pair", choices=("workstation", "archive"), required=True)
    p.add_argument("--groups", type=int, choices=(64, 128, 256, 512, 1024), default=512)
    a = p.parse_args()
    if a.out_dir.exists():
        p.error("choose a fresh output directory")
    env = dict(os.environ, PYTHONPATH=str(root / "src"), CHIANTI_TOOLS_NO_PROMPT="1", MPLBACKEND="Agg",
               OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    cmd = [sys.executable, "-u", str(root / "examples/superwind_m12_10_8.py")]
    for k, v in vars(a).items():
        cmd += ["--" + k.replace("_", "-"), str(v.resolve() if isinstance(v, Path) else v)]
    subprocess.run(cmd + ["--formats", "png", "pdf"], env=env, cwd=root, check=True)

if __name__ == "__main__":
    main()
