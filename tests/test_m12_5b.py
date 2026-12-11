"""Synthetic fixed-T ledger checks; external atomic datasets not required."""
from dataclasses import replace
import numpy as np
import pytest
from chianti_tools import rt


def fixture():
    l=rt.IonLayout((1,2)); s=rt.PlasmaState(l,[1e4]*3,[100.]*3,[1.,.1],[[0,1,0,0,1]]*3)
    c=rt.IonCoolingTable(l,[1e4,1e8],np.full((2,5),1e-23))
    cool=c.volume_rates(s).total_power
    def sec(h):
        z=np.zeros(3); return rt.SecondaryFeedback(np.zeros((3,5)),np.zeros((3,1)),z,z,np.asarray(h),z)
    h=np.array([0.,cool[1],2*cool[2]])
    led=rt.AugerDepositionLedger(None,sec(h*.75),sec(h*.25))
    eq=rt.EquilibriumResult(s,np.full(3,120.),np.zeros(3),np.ones(3),'synthetic')
    v=rt.CoupledEquilibriumResult(eq,sec(h),np.zeros(3),1,(),None,None,None,np.zeros(3),None,None,led)
    return v,c


def test_ledger():
    v,c=fixture(); r=rt.fixed_temperature_diagnostics(v,c)
    np.testing.assert_allclose(r.total_heat,r.primary_heat+r.auger_heat)
    np.testing.assert_array_equal(r.net_power,r.total_heat-r.cooling.total_power)
    assert r.net_power[0]<0 and r.net_power[1]==0 and r.net_power[2]>0
    np.testing.assert_allclose(r.thermal_energy_density,1.5*1.380649e-16*1e4*230)
    assert np.isinf(r.heating_time_s[0]) and np.isinf(r.net_time_s[1])
    np.testing.assert_allclose(r.cooling_time_s,r.thermal_energy_density/r.cooling.total_power)
    assert not r.net_power.flags.writeable

@pytest.mark.parametrize('change',[{'auger_deposition':None},{'secondary':None},{'stationarity_residual':np.ones(3)},{'feedback_rate_error':np.ones(3)}])
def test_reject_invalid(change):
    v,c=fixture()
    with pytest.raises(ValueError):rt.fixed_temperature_diagnostics(replace(v,**change),c)


def test_inconsistent_heat_and_charge():
    v,c=fixture()
    with pytest.raises(ValueError):rt.fixed_temperature_diagnostics(replace(v,secondary=replace(v.secondary,heat_power=np.ones(3))),c)
    with pytest.raises(ValueError):rt.fixed_temperature_diagnostics(replace(v,equilibrium=replace(v.equilibrium,electron_density_cm3=np.ones(3))),c)


def test_outside():
    v,c=fixture(); s=rt.PlasmaState(v.equilibrium.state.layout,[300]*3,[100]*3,[1,.1],[[0,1,0,0,1]]*3)
    v=replace(v,equilibrium=replace(v.equilibrium,state=s))
    with pytest.raises(ValueError):rt.fixed_temperature_diagnostics(v,c)
    old=rt.IonCoolingTable(c.layout,c.temperature_K,c.coefficients,outside='superwind')
    assert rt.fixed_temperature_diagnostics(v,old).cooling.outside_temperature.all()

# Exercise the real coupled-solver interface with synthetic rate/FS10 data.
from test_m12_4i5 import model, inputs, sec, radiation


def test_coupled_integration(model):
    d,a,m,k=model
    kin=rt.AugerEnergyKernels.prepare(d,a,k,prescription='energy_balance',invalid='partial')
    p=rt.FS10AugerKernels.prepare(d,kin,m)
    f=radiation(k.grid,8000.,1e9)
    l=k.layout
    c=np.full(l.nstages,1e-14); r=np.full(l.nstages,1e-12)
    c[np.array(l.offsets[1:])-1]=0; r[np.array(l.offsets[:-1])]=0
    tab=rt.ElectronRateTable(l,[100.,1e6],[c,c],[r,r],np.zeros((2,l.nstages)),'synthetic')
    v=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,3e-5],k.branches,f,primary_bands=p,deposition=m)
    cooling=rt.IonCoolingTable(l,[1e4,1e8],np.full((2,l.nstages),1e-23))
    out=rt.fixed_temperature_diagnostics(v,cooling)
    assert out.auger_heat[0]>0
    np.testing.assert_allclose(out.total_heat,v.secondary.heat_power,rtol=1e-14)
    np.testing.assert_allclose(out.cooling.total_power,np.sum(v.equilibrium.state.fractions[0]*np.repeat([100.,.003],[2,27])*np.r_[np.arange(2),np.arange(27)])*100*(1+3e-5)*1e-23,rtol=1e-13)
    np.testing.assert_array_equal(out.net_power,out.total_heat-out.cooling.total_power)
