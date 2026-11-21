#!/usr/bin/env python3
"""Standalone qualification-only diagnostic: no installed source changes.
Run from chianti-tools v0.3.129.1 root:
PYTHONPATH=src:tests OPENBLAS_NUM_THREADS=1 CHIANTI_TOOLS_NO_PROMPT=1 \
python /path/to/probe_low_temperature_population.py output.json
"""
import json
import sys
import tempfile
from decimal import Decimal, localcontext
from pathlib import Path
import numpy as np
import chianti_tools as ct
from chianti_tools import solver
from test_v0194_diagnostic_solvers import make_o3_optical_diagnostic_tree, make_s2_density_diagnostic_tree

def high_precision(R):
    """Reference solve of the binary64 rates, with 100-digit sums and elimination."""
    with localcontext() as ctx:
        ctx.prec = 100
        rates = [[Decimal.from_float(float(v)) for v in row] for row in R]
        n = len(rates)
        A = [[rates[j][i] if i != j else -sum(rates[i]) for j in range(n)] for i in range(n)]
        A[0] = [Decimal(1)] * n
        b = [Decimal(1)] + [Decimal(0)] * (n - 1)
        for i in range(n):
            k = max(range(i, n), key=lambda j: abs(A[j][i]))
            A[i], A[k] = A[k], A[i]
            b[i], b[k] = b[k], b[i]
            for j in range(i+1, n):
                f = A[j][i] / A[i][i]
                for k in range(i, n):
                    A[j][k] -= f * A[i][k]
                b[j] -= f * b[i]
        x = [Decimal(0)] * n
        for i in reversed(range(n)):
            x[i] = (b[i] - sum(A[i][j]*x[j] for j in range(i+1, n))) / A[i][i]
        return [str(v) for v in x]

def system(R, row):
    M = R.T.copy()
    np.fill_diagonal(M, -np.sum(R, axis=1))
    b = np.zeros(len(R))
    M[row] = 1.
    b[row] = 1.
    return M, b

def stable(R):
    M,b = system(R, 0)
    return solver._clean_population(np.linalg.solve(M,b))

original = solver._solve_populations_numpy_from_rates
baseline = json.loads(Path("qualification/baseline/scientific-baseline-full.json").read_text())["science"]["cross_mc_numpy"]
cases = []
with tempfile.TemporaryDirectory() as tmp:
    p = Path(tmp)
    root = make_o3_optical_diagnostic_tree(p)
    make_s2_density_diagnostic_tree(p)
    for index in (7,15,25):
        for T in (float(np.logspace(np.log10(500.), np.log10(1e7), 4)[0]), 499.99999999999994, 500.):
            def inspect(R):
                M,b = system(R,-1)
                raw = np.linalg.solve(M,b)
                clean = original(R)
                cases.append(dict(index=index, temperature=T, temperature_hex=T.hex(),
                                  density=baseline[1]["samples"][index], rates=R.tolist(),
                                  matrix=M.tolist(), raw=raw.tolist(), clean=clean.tolist(),
                                  first_row_solution=stable(R).tolist(),
                                  high_precision=high_precision(R),
                                  residual=float(np.max(abs(M@raw-b))),
                                  condition_number=float(np.linalg.cond(M))))
                return clean
            solver._solve_populations_numpy_from_rates = inspect
            try:
                ct.calc_populations("o_iii",temperature=T,density=baseline[1]["samples"][index],
                                    root=root,level_num=5,pop_solver="numpy")
            finally:
                solver._solve_populations_numpy_from_rates = original
    common=dict(temp_ion="o_iii",temp_wave_ratio="4363/(5007+4959)",dens_ion="s_ii",
                dens_wave_ratio="6731/6716",temp_level_num=5,dens_level_num=3,root=root,
                diag_solver="equib",temp_line_fluxes={"4363":(10.,.2),"4959":(250.,5.),"5007":(750.,15.)},
                dens_line_fluxes={"6731":(130.,2.),"6716":(100.,2.)},error_method="mc",
                nsample=32,random_seed=123,keep_samples=True)
    def capture():
        r=ct.calc_cross_temden(**common)
        return [{k:np.asarray(getattr(v,k)).tolist() for k in ("value","err_minus","err_plus","samples")} for v in r]
    default=capture()
    solver._solve_populations_numpy_from_rates=stable
    try:
        experimental=capture()
    finally:
        solver._solve_populations_numpy_from_rates=original
data=dict(version=ct.__version__,numpy=np.__version__,cases=cases,default=default,
          experimental_first_row=experimental)
Path(sys.argv[1]).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
print("Diagnostic only. Changed temperature samples:",sum(not np.isclose(x,y,rtol=1e-10,atol=0) for x,y in zip(default[0]["samples"],experimental[0]["samples"])))
