#!/usr/bin/env python3
"""Capture deterministic science and timing on existing test fixtures; no network.
Run from repository root: PYTHONPATH=src:tests CHIANTI_TOOLS_NO_PROMPT=1
OPENBLAS_NUM_THREADS=1 python qualification/baseline/capture_science.py output.json
"""
import ctypes
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import chianti_tools as ct
from chianti_tools import pie, cpp_backend, f90_backend
from chianti_tools.solver import _solve_populations_numpy_from_rates
from test_v0194_diagnostic_solvers import (
    make_o3_optical_diagnostic_tree, make_s2_density_diagnostic_tree,
)
from test_v0211_abundance_mc import _hbeta_grid
from test_readers import make_scups_tree

ROOT = Path(__file__).resolve().parents[2]
results, timings = {}, {}
def serialize(x):
    if isinstance(x, ct.DiagnosticResult):
        return {k: serialize(getattr(x, k)) for k in ("value", "err_minus", "err_plus", "samples")}
    if isinstance(x, np.ndarray):
        return serialize(x.tolist())
    if isinstance(x, (tuple, list)):
        return [serialize(v) for v in x]
    if isinstance(x, dict):
        return {k: serialize(v) for k, v in x.items()}
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else str(x)
    if isinstance(x, np.integer):
        return int(x)
    return x

def capture(name, call, repeat=3):
    out = call()  # warm-up
    times = []
    for _ in range(repeat):
        t = time.perf_counter()
        out = call()
        times.append(time.perf_counter() - t)
    results[name] = serialize(out)
    timings[name] = {"median_seconds": float(np.median(times)), "seconds": times, "repeats": repeat}

status = ct.compiled_backend_status()
rates = np.array([[0.,2.,0.],[1.,0.,3.],[.5,4.,0.]])
capture("population_numpy", lambda: _solve_populations_numpy_from_rates(rates), 100)
for name, backend in [("cpp", cpp_backend), ("f90", f90_backend)]:
    if status[name]["usable"]:
        capture("population_"+name, lambda b=backend: b.solve_populations_from_rates(rates), 100)
        np.testing.assert_allclose(results["population_"+name], results["population_numpy"], rtol=1e-11, atol=1e-13)
with tempfile.TemporaryDirectory() as tmp:
    p = Path(tmp)
    o = make_o3_optical_diagnostic_tree(p)
    s = make_s2_density_diagnostic_tree(p)
    a = make_scups_tree(p / "abundance")
    for backend in ["numpy", "cpp", "f90"]:
        if backend != "numpy" and not status[backend]["usable"]:
            continue
        capture("emissivity_"+backend, lambda b=backend: ct.calc_emissivity("o_iii", temperature=10000., density=1000., wave="5007", level_num=5, root=o, pop_solver=b))
        solver = "equib" if backend == "numpy" else backend
        fast = "equib" if backend == "numpy" else backend+"_fast"
        tk = dict(density=1000., wave_ratio="4363/(5007+4959)", level_num=5, root=o)
        dk = dict(temperature=10000., wave_ratio="6731/6716", level_num=3, root=s)
        capture("temperature_"+backend, lambda: ct.calc_temperature("o_iii", line_flux_ratio=.01, diag_solver=solver, **tk))
        capture("density_"+backend, lambda: ct.calc_density("s_ii", line_flux_ratio=1.3, diag_solver=solver, **dk))
        mc = dict(error_method="mc", nsample=32, random_seed=123, keep_samples=True)
        capture("temperature_mc_"+backend, lambda: ct.calc_temperature("o_iii", line_fluxes={"4363":(10.,.2),"4959":(250.,5.),"5007":(750.,15.)}, diag_solver=fast, **tk, **mc))
        capture("density_mc_"+backend, lambda: ct.calc_density("s_ii", line_fluxes={"6731":(130.,2.),"6716":(100.,2.)}, diag_solver=fast, **dk, **mc))
        capture("abundance_mc_"+backend, lambda: ct.calc_abundance("o_iii", temperature=(10000.,100.), density=(1000.,50.), line_flux=(100.,5.), hbeta_flux=(100.,2.), wave="883564", h_i_aeff_data=_hbeta_grid(), level_num=3, root=a, pop_solver="numpy" if backend=="numpy" else fast, **mc))
        ck = dict(temp_ion="o_iii",temp_wave_ratio="4363/(5007+4959)",dens_ion="s_ii",dens_wave_ratio="6731/6716",temp_level_num=5,dens_level_num=3,root=o,diag_solver=fast)
        capture("cross_mc_"+backend,lambda: ct.calc_cross_temden(temp_line_fluxes={"4363":(10.,.2),"4959":(250.,5.),"5007":(750.,15.)},dens_line_fluxes={"6731":(130.,2.),"6716":(100.,2.)},**ck,**mc))
    for b in ["cpp","f90"]:
        if status[b]["usable"]:
            np.testing.assert_allclose(results["abundance_mc_"+b]["samples"],results["abundance_mc_numpy"]["samples"],rtol=1e-12,atol=0)
data = pie.load_atomic_rate_data(ROOT/"atomic")
pie_kwargs = dict(teff=103000.,te=11300.,ne=1800.,n_h=1800.,rate_data=data)
for backend in ["python","cpp"]:
    engine = pie.HHeOPIEBackend(**pie_kwargs,backend=backend)
    if backend == "cpp":
        assert engine.cpp_available, engine.cpp_error
    def fractions():
        engine.cache.clear()
        return engine.fractions_for(-3.5,["H","He","O"])
    capture("pie_fractions_"+backend,fractions)
    if backend == "cpp":
        assert engine.cpp_eval_count > 0, "PIE C++ path not exercised"
        results["pie_cpp_eval_count"] = engine.cpp_eval_count
pk = dict(teff=103000.,te=11300.,ne=1800.,o_plus=4.92764e-5,o_plusplus=1.45255e-4,he_plus=4.571410e-2,he_plusplus=1.028380e-1,atomic_data_root=ROOT/"atomic",solver="cpp")
capture("pie_icf_cpp",lambda: {k:v.value for k,v in pie.calc_icfs(**pk).icf.items()})
capture("pie_icf_mc_cpp",lambda: {k: {"value":v.value,"median":v.median,"lower":v.lower,"upper":v.upper} for k,v in pie.calc_icfs(**pk,o_plus_err=2.5e-6,o_plusplus_err=7.3e-6,he_plus_err=2.3e-3,he_plusplus_err=5.1e-3,teff_err=0.,te_err=0.,ne_err=0.,error_method="mc",mc_mode="solution_resample",calib_nsample=8,nsample=20,seed=123).icf.items()})
for k in results["pie_fractions_python"]:
    np.testing.assert_allclose(list(results["pie_fractions_python"][k].values()),list(results["pie_fractions_cpp"][k].values()),rtol=1e-11,atol=1e-13)
Path(sys.argv[1]).write_text(json.dumps({"version":ct.__version__,"backend_status":status,"science":results,"timings":timings},indent=2,allow_nan=False)+"\n")
