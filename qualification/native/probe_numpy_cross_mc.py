#!/usr/bin/env python3
"""Qualification-only trace of the frozen coupled NumPy MC fixture."""
import json
import os
import sys
import tempfile
from pathlib import Path
import numpy as np
import chianti_tools as ct
from test_v0194_diagnostic_solvers import make_o3_optical_diagnostic_tree, make_s2_density_diagnostic_tree

root = Path(__file__).resolve().parents[2]
baseline = json.loads((root / "qualification/baseline/scientific-baseline-full.json").read_text())["science"]["cross_mc_numpy"]
np.show_config()
np.show_runtime()
with tempfile.TemporaryDirectory() as tmp:
    p = Path(tmp)
    o = make_o3_optical_diagnostic_tree(p)
    make_s2_density_diagnostic_tree(p)
    common = dict(temp_ion="o_iii", temp_wave_ratio="4363/(5007+4959)",
                  dens_ion="s_ii", dens_wave_ratio="6731/6716",
                  temp_level_num=5, dens_level_num=3, root=o, diag_solver="equib")
    result = ct.calc_cross_temden(
        temp_line_fluxes={"4363": (10., .2), "4959": (250., 5.), "5007": (750., 15.)},
        dens_line_fluxes={"6731": (130., 2.), "6716": (100., 2.)},
        error_method="mc", nsample=32, random_seed=123, keep_samples=True, **common)
    trace = []
    for i, (tr, dr) in enumerate(zip(result[0].ratio_samples, result[1].ratio_samples)):
        detail = ct.calc_cross_temden(temp_ratio=float(tr), dens_ratio=float(dr),
                                     return_info=True, **common)
        trace.append(dict(index=i, temperature_ratio=float(tr), density_ratio=float(dr),
                          temperature=float(result[0].samples[i]), density=float(result[1].samples[i]),
                          baseline_temperature=baseline[0]["samples"][i],
                          baseline_density=baseline[1]["samples"][i],
                          converged=detail["converged"], history=detail["history"]))
    fields = ("value", "err_minus", "err_plus", "samples")
    observed = [{k: np.asarray(getattr(r, k)).tolist() for k in fields} for r in result]
    mismatches = []
    for k in range(2):
        for field in fields:
            x, y = np.asarray(baseline[k][field]), np.asarray(observed[k][field])
            for i in np.flatnonzero(~np.isclose(x, y, rtol=1e-10, atol=0)):
                mismatches.append(dict(quantity=k, field=field, index=int(i),
                                       baseline=float(x.flat[i]), actual=float(y.flat[i])))
    data = dict(version=ct.__version__, numpy=np.__version__,
                runtime_environment={k: os.environ.get(k) for k in
                                     ("OPENBLAS_CORETYPE", "NPY_DISABLE_CPU_FEATURES", "OPENBLAS_NUM_THREADS")},
                mismatches=mismatches, trace=trace, observed=observed)
    Path(sys.argv[1]).write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    print("Coupled NumPy MC mismatches:", len(mismatches))
# A diagnostic, not a replacement for the strict full frozen comparator.
