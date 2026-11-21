#!/usr/bin/env python3
"""Run only after the native qualification command exits successfully."""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

out=Path(sys.argv[1])
commit=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip()
if commit != os.environ["GITHUB_SHA"]:
    raise SystemExit("Checked-out revision differs from workflow commit")
baseline=Path("qualification/baseline/scientific-baseline-full.json")
doctor=json.loads((out/"doctor.json").read_text())
record=dict(commit=commit, run_id=os.environ["GITHUB_RUN_ID"],
            run_attempt=os.environ["GITHUB_RUN_ATTEMPT"], version=doctor["version"],
            platform=doctor["platform"], architecture=doctor["architecture"],
            baseline_sha256=hashlib.sha256(baseline.read_bytes()).hexdigest(),
            native_runner_status="EXIT_0")
(out/"closure-provenance.json").write_text(json.dumps(record,indent=2)+"\n")
