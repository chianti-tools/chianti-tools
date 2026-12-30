"""Frozen reference replay on an installed Conda package (Python 3.12)."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "qualification/baseline/scientific-baseline-full.json"
assert hashlib.sha256(BASE.read_bytes()).hexdigest() == "e38887f9b0e0247d4e3621b7f4118d2caac69d9f3a8d878b2770e8d0a59394d2"
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("version")
p.add_argument("output", type=Path)
args = p.parse_args()
out = args.output.resolve()
out.mkdir(parents=True, exist_ok=True)
assert sys.version_info[:2] == (3, 12), "Use the reference Python 3.12"
import numpy
import scipy
assert numpy.__version__ == "2.3.5" and scipy.__version__ == "1.17.0", "Use reference NumPy/SciPy"
env = {k: v for k, v in os.environ.items() if not k.startswith(("CHIANTI_TOOLS_", "LD_", "DYLD_")) and k not in ("PYTHONPATH", "PYTHONHOME", "XUVTOP")}
env.update(CHIANTI_TOOLS_NO_PROMPT="1", OPENBLAS_NUM_THREADS="1")
py = sys.executable

def run(cmd, name, cwd, extra=None, allow_fail=False):
    result = subprocess.run([str(x) for x in cmd], cwd=cwd, env=dict(env, **(extra or {})), capture_output=True, text=True)
    (out / (name + ".log")).write_text(result.stdout + result.stderr, encoding="utf-8")
    if not allow_fail:
        result.check_returncode()
    return result

with tempfile.TemporaryDirectory(prefix="ct-conda-qualify-") as tmp:
    work = Path(tmp)
    shutil.copytree(ROOT / "tests", work / "tests", ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copytree(ROOT / "atomic", work / "atomic")
    scripts = work / "qualification/baseline"
    scripts.mkdir(parents=True)
    shutil.copyfile(ROOT / "qualification/baseline/capture_science.py", scripts / "capture_science.py")
    run([py, ROOT / "conda/recipe/test_native.py", args.version], "native-smoke", work)
    doctor = run([py, "-m", "chianti_tools.cli", "doctor", "--json"], "doctor", work)
    (out / "doctor.json").write_text(doctor.stdout)
    captures = []
    for i in (1, 2):
        capture = out / f"science-{i}.json"
        run([py, scripts / "capture_science.py", capture], f"capture-{i}", work, {"PYTHONPATH": str(work / "tests")})
        strict = run([py, ROOT / "qualification/baseline/compare_science.py", BASE, capture], f"strict-{i}", work, allow_fail=True)
        if strict.returncode:
            assert platform.system() == "Linux" and platform.machine() == "aarch64", strict.stderr
            exception = run([py, ROOT / "qualification/native/compare_linux_arm64_exception.py", BASE, capture, out / "doctor.json"], f"exception-{i}", work)
            assert json.loads(exception.stdout)["status"] in ("PASS", "PASS_WITH_AUTHORIZED_EXCEPTION")
        else:
            assert json.loads(strict.stdout)["numeric_leaves"] == 596
        data = json.loads(capture.read_text())
        assert data["version"] == args.version and len(data["science"]) == 29
        assert all(v["usable"] for v in data["backend_status"].values())
        captures.append(data["science"])
    assert captures[0] == captures[1]
print("PASS: installed frozen scientific capture, exact repeatability, existing ARM64 exception only")
