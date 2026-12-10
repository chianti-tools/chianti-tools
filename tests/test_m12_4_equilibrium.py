import numpy as np
import pytest
from pathlib import Path
from chianti_tools import rt

@pytest.mark.parametrize('gamma',[0.,1e-16,1e-13,1e-10])
@pytest.mark.parametrize('coll',[0.,1e-13])
def test_hydrogen(gamma,coll):
    nh=10.;r=1e-12
    sol=rt.solve_equilibrium(rt.IonLayout((1,)),[1e4],[nh],[1.],[coll,0],[0,r],photoionization_s=[gamma,0])
    x=sol.state.fractions[0,1]
    expected=coll/(coll+r) if gamma==0 else max(np.roots([nh*(coll+r),gamma-nh*coll,-gamma]))
    assert x==pytest.approx(expected,rel=2e-10,abs=1e-15)
    assert sol.electron_density_cm3[0]==pytest.approx(nh*x,rel=2e-10)

@pytest.mark.parametrize('jump',[0.,1e-12,1e-9])
def test_jump(jump):
    l=rt.IonLayout((1,2));a=[1,.1];c=np.array([1e-12,0,1e-12,1e-13,0]);r=np.array([0,1e-12,0,1e-12,1e-12]);g=np.array([1e-12,0,1e-12,0,0])
    sol=rt.solve_equilibrium(l,[1e4],[10],a,c,r,photoionization_s=g,upward_jumps=[(2,0,2)],jump_rates_s=[jump]);f=sol.state.fractions[0];ne=sol.electron_density_cm3[0]
    assert f[2]*(ne*c[2]+g[2]+jump)==pytest.approx(f[3]*ne*r[3],rel=1e-11)
    assert f[3]*(ne*c[3]+g[3])+f[2]*jump==pytest.approx(f[4]*ne*r[4],rel=1e-11)

@pytest.mark.parametrize('k',[0.,1e-13,1e-12,1e-11])
def test_cx(k):
    l=rt.IonLayout((1,2));s=rt.solve_equilibrium(l,[1e4],[10],[1,.1],[1e-13,0,1e-13,1e-13,0],[0,1e-12,0,1e-12,1e-12],photoionization_s=[1e-12,0,1e-12,0,0],charge_exchange_reactions=[(2,1,1,0)],charge_exchange_cm3_s=[k]);f=s.state.fractions[0];ne=s.electron_density_cm3[0]
    assert s.stationarity_residual[0]<=1e-11
    assert f[0]*(ne*1e-13+1e-12+k*f[3])==pytest.approx(f[1]*ne*1e-12,rel=1e-9)
    assert f[2]*(ne*1e-13+1e-12)==pytest.approx(f[3]*(ne*1e-12+k*10*f[0]),rel=1e-9)

@pytest.mark.parametrize('bad',[-1.,np.nan,0.])
def test_bad_recombination(bad):
    with pytest.raises(ValueError):rt.solve_equilibrium(rt.IonLayout((1,)),[1e4],[1],[1],[0,0],[0,bad],photoionization_s=[1e-12,0])

def test_table():
    l=rt.IonLayout((1,));t=rt.ElectronRateTable(l,[1e4,1e6],[[1e-14,0],[1e-10,0]],[[0,1e-10],[0,1e-14]],[[0,0],[0,0]],'synthetic')
    c,r,d=t.evaluate([1e5]);assert c[0,0]==pytest.approx(1e-12);assert r[0,1]==pytest.approx(1e-12)
    with pytest.raises(ValueError):t.evaluate([1e3])

def test_secondary():
    p=rt.secondary_energy_partition(1.,np.linspace(0,1,101),assume_high_energy=True)
    assert np.allclose(sum(p[k] for k in ('hydrogen_ionization_power','helium_ionization_power','heat_power','remaining_power')),1.)
    assert np.all(p['remaining_power']>=0)
    with pytest.raises(ValueError):rt.secondary_energy_partition(1.,.1)

def test_chx_fixture(tmp_path):
    p=tmp_path/'CHXDAT.txt';p.write_text('Charge Transfer Data v5.2.0\n4\nH I\n2\n01 02 02 01 01 1 4 1 0 0 0 0\n01 02 02 01 02 4 5 2 0 0 0 0\nHe I\n0\nH II\n0\nHe II\n0\n')
    fit=rt.ChargeExchangeFits(p);k,v,m=fit.evaluate(rt.IonLayout((1,2)),[1e3,1e4,1e6],outside='zero');assert k==((2,1,1,0),);assert v[:,0]==pytest.approx([1e-9,2e-9,0]);assert m[:,0].tolist()==[True,True,False]
    with pytest.raises(ValueError):fit.evaluate(rt.IonLayout((1,2)),[1e6])

def test_auger():
    root=Path(__file__).resolve().parents[1];p=rt.AugerProbabilities(root/'atomic/auger/table2');data=rt.PhotoCrossSections(root/'atomic');l=rt.IonLayout((1,8));g=rt.EnergyGrid.logarithmic(1,1e5,64,thresholds_eV=data.thresholds(l));k=p.kernels(data,l,g,missing='single');assert len(k.upward_jumps)>0
    total=k.adjacent_sigma_cm2.copy()
    for j,(z,q,u) in enumerate(k.upward_jumps):total[l.stage_index(z,q)]+=k.jump_sigma_cm2[j]
    assert np.allclose(total,k.base.sigma_cm2,rtol=2e-14,atol=0)
