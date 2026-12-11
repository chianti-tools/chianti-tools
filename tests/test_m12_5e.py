import math
import numpy as np
import pytest
from chianti_tools.rt.thermal_scan import _scan

def curve(t):
    x=math.log10(t);v=-(x-4.3)*(x-5.1)*(x-5.7)
    return 1+max(v,0),1+max(-v,0),None,None

def test_three_roots():
    s=_scan(curve,(1e4,1e6),41)
    assert len(s.roots)==3
    assert [r.stability for r in s.roots]==['stable','unstable','stable']
    assert np.allclose([r.temperature_K for r in s.roots],10**np.array([4.3,5.1,5.7]),rtol=1e-5)

def test_resolution():
    a=_scan(curve,(1e4,1e6),32);b=_scan(curve,(1e4,1e6),81)
    assert len(a.roots)==len(b.roots)==3
    assert np.allclose([r.temperature_K for r in a.roots],[r.temperature_K for r in b.roots],rtol=1e-5)

def test_failure_gap():
    def f(t):
        if 1e5<=t<=2e5:raise RuntimeError('gap')
        return curve(t)
    s=_scan(f,(1e4,1e6),41)
    assert s.failures and s.unresolved_intervals_K and len(s.roots)==2

def test_degenerate():
    s=_scan(lambda t:(0,0,None,None),(1e4,1e6),5)
    assert not s.roots and len(s.unresolved_intervals_K)==4

def test_tangent():
    s=_scan(lambda t:(1+(math.log10(t)-5.03)**2,1,None,None),(1e4,1e6),41)
    assert not s.roots and s.tangent_candidates_K

def test_boundary():
    s=_scan(lambda t:(1,t/1e4,None,None),(1e4,1e6),9)
    assert len(s.roots)==1 and s.roots[0].stability=='indeterminate'

def test_jump():
    s=_scan(lambda t:(1,.5 if t<3e4 else 2,None,None),(1e4,1e6),9)
    assert not s.roots and s.unresolved_intervals_K

def test_tiny_power():
    s=_scan(lambda t:(1e-200,t/3e4*1e-200,None,None),(1e4,1e6),9)
    assert len(s.roots)==1 and s.roots[0].stability=='stable'

def test_invalid_controls():
    with pytest.raises(ValueError):_scan(curve,(1e4,1e6),2)

from chianti_tools import rt
from test_m12_4i5 import model, inputs, sec, radiation
from test_m12_5c import kernel

def test_actual_coupled_scan(model,kernel):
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
    scan=rt.scan_thermal_equilibrium(tab,100.,[1.,3e-5],k.branches,f,cooling,rad,backend='xstar',kernel=kernel,temperature_bounds_K=(1e4,1e6),equilibrium_options=opts,n_temperature=9)
    assert len(scan.roots)==1
    assert scan.roots[0].stability=='stable'
    sol=scan.roots[0].solution
    assert sol.converged,sol
    assert abs(sol.temperature_K/t0-1)<3e-6
    assert sol.equilibrium.stationarity_residual.max()<=1e-9
    assert sol.history[-1].residual<=1e-6
    assert sol.equilibrium.equilibrium.state.temperature_K[0]==sol.temperature_K
