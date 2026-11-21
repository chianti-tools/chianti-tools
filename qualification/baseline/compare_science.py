#!/usr/bin/env python3
"""Compare two capture_science outputs. Timings and host paths are not science gates."""
import json
import math
import sys
from pathlib import Path
import numpy as np

a, b = [json.loads(Path(p).read_text()) for p in sys.argv[1:3]]
for data in (a, b):
    assert all(data["backend_status"][k]["usable"] for k in ("cpp", "f90"))
    assert data["science"]["pie_cpp_eval_count"] > 0
count = 0
max_rel = 0.
exact = True
def compare(x, y, path):
    global count, max_rel, exact
    if isinstance(x, dict):
        assert isinstance(y, dict) and x.keys() == y.keys(), path
        for k in x:
            compare(x[k], y[k], path+"/"+k)
    elif isinstance(x, list):
        assert isinstance(y, list) and len(x) == len(y), path
        for i, (u, v) in enumerate(zip(x, y)):
            compare(u, v, path+"/"+str(i))
    elif isinstance(x, (float, int)):
        assert isinstance(y, (float, int)), path
        count += 1
        exact &= x == y
        if x:
            max_rel = max(max_rel, abs((y-x)/x))
        if "pie_cpp_eval_count" in path:
            # This is evidence of actual native execution, not scientific data.
            assert y > 0
        else:
            atol = 1e-13 if path.startswith(("/population_", "/pie_fractions_")) else 0.
            np.testing.assert_allclose(y, x, rtol=1e-10, atol=atol, err_msg=path)
    else:
        assert x == y, path
compare(a["science"], b["science"], "")
# Path strings start with / because the recursion begins at the root.
print(json.dumps({"status":"PASS","numeric_leaves":count,"all_numeric_exact":exact,"max_relative_difference":max_rel},indent=2))
