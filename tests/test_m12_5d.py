"""Bracket contracts and real coupled synthetic thermal root."""
import math
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.thermal_equilibrium import _bracketed
from test_m12_4i5 import model, inputs, sec, radiation
from test_m12_5c import kernel

def solve(fn, **kw):
    return _bracketed(lambda t: (*fn(t),None,None),(1e4,1e6),kw.get('tol',1e-6),1e-12,kw.get('maxiter',64))

def test_analytic_root():
    r=solve(lambda t:(1.,t/23456.))
    assert r.converged and abs(r.temperature_K/23456-1)<2.1e-6
    assert r.history[-1].residual<=1e-6

def test_endpoint():
    assert solve(lambda t:(1.,t/1e4)).temperature_K==1e4

def test_no_bracket():
    r=solve(lambda t:(1.,2.)); assert r.status=='no_bracket' and r.temperature_K is None

def test_degenerate():
    assert solve(lambda t:(0.,0.)).status=='degenerate'

def test_failed_evaluation():
    def f(t):
        if 1e4<t<1e6: raise RuntimeError('inner solver')
        return 1.,t/1e5
    r=solve(f); assert r.status=='evaluation_failed' and r.failed_temperature_K is not None

def test_discontinuous_residual():
    assert solve(lambda t:(1.,.5 if t<2e5 else 2.)).status=='residual_not_met'

def test_iteration_budget():
    assert solve(lambda t:(1.,t/23456.),maxiter=1).status=='max_iterations'

def test_nonfinite():
    assert solve(lambda t:(math.inf,1.)).status=='evaluation_failed'

def test_actual_coupled_root(model,kernel):
    d,a,m,k=model
    p=rt.FS10AugerKernels.prepare(d,rt.AugerEnergyKernels.prepare(d,a,k,prescription='energy_balance',invalid='partial'),m)
    f=radiation(k.grid,8000.,1e9); l=k.layout
    c=np.full(l.nstages,1e-14);r=np.full(l.nstages,1e-12)
    c[np.array(l.offsets[1:])-1]=0;r[np.array(l.offsets[:-1])]=0
    tab=rt.ElectronRateTable(l,[1e4,1e6],[c,c],[r,r],np.zeros((2,l.nstages)),'synthetic')
    opts=dict(primary_bands=p,deposition=m)
    rad=rt.ComptonRadiation.from_field(f)
    # Construct a known thermal root using the actual fixed-T ledger at T0.
    t0=3e4; eq=rt.solve_coupled_equilibrium(tab,[t0],[100.],[1.,3e-5],k.branches,f,**opts)
    base=rt.IonCoolingTable(l,[1e4,1e6],np.ones((2,l.nstages))*1e-23)
    z=rt.compton_thermal_diagnostics(eq,base,rad,backend="xstar",kernel=kernel)
    coefficient=1e-23*z.total_heat[0]/z.total_cooling[0]
    cooling=rt.IonCoolingTable(l,[1e4,1e6],np.outer(np.array([1e4,1e6])/t0,np.full(l.nstages,coefficient)))
    sol=rt.solve_thermal_equilibrium(tab,100.,[1.,3e-5],k.branches,f,cooling,rad,backend='xstar',kernel=kernel,temperature_bounds_K=(1e4,1e6),equilibrium_options=opts)
    assert sol.converged,sol
    assert abs(sol.temperature_K/t0-1)<3e-6
    assert sol.equilibrium.stationarity_residual.max()<=1e-9
    assert sol.history[-1].residual<=1e-6
    assert sol.equilibrium.equilibrium.state.temperature_K[0]==sol.temperature_K
    with pytest.raises(ValueError,match='strict'):
        rt.solve_thermal_equilibrium(tab,100.,[1.,3e-5],k.branches,f,cooling,rad,backend='xstar',kernel=kernel,temperature_bounds_K=(100.,1e6),equilibrium_options=opts)
