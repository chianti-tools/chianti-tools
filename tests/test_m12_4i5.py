"""Mean Auger approximation, preserved separate budgets and feedback."""
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.sed import EV_ERG
from test_m12_4h import sec, radiation
from test_m12_4i3 import inputs

@pytest.fixture
def model(inputs,sec):
    d,a,f,ip,l,_=inputs;m=rt.FS10Deposition(sec)
    g=rt.EnergyGrid.logarithmic(1,1e5,128,thresholds_eV=rt.primary_electron_thresholds(d,l,m.electron_edges_eV))
    k=rt.RelaxationEnergyKernels.prepare(d,a,f,ip,l,g,missing_auger='single',missing_fluorescence='partial')
    return d,a,m,k

@pytest.mark.parametrize('mode',['tabulated','km93_corrected','energy_balance'])
def test_auger_nodes(model,mode):
    d,a,m,k=model;x=rt.AugerEnergyKernels.prepare(d,a,k,prescription=mode,invalid='partial');p=rt.FS10AugerKernels.prepare(d,x,m)
    f=radiation(k.grid,8000.);r=p.rates(f)
    np.testing.assert_allclose(r.auger.primary_power,f.photon_intensity_cm2_s@x.auger_eV_cm2.T*EV_ERG,rtol=1e-14)
    assert np.all(r.auger.channel_power[...,:5].sum(axis=-1)<=r.auger.primary_power[:,None,:]*(1+2e-12))
    ref=np.zeros_like(r.auger.channel_power)
    nodes=np.sqrt(k.grid.edges_eV[:-1]*k.grid.edges_eV[1:])
    for key,c in x.choices.items():
        if not c.accepted_eV:continue
        z,q,n,ell,s=key;fit=next(v for nn,ll,v in d._partial[z,q] if (nn,ll)==(n,ell));u=nodes/fit[2]
        sig=fit[3]*1e-18*((u-1)**2+fit[6]**2)*u**(fit[5]/2-5.5-ell)*(1+np.sqrt(u/fit[4]))**(-fit[5]);sig[nodes<fit[0]]=0
        events=f.photon_intensity_cm2_s@sig*k.vacancies[key].statistical_weight
        ref[:,:,k.layout.stage_index(z,q),:]+=events[:,None,None]*m.node_energy(c.accepted_eV/c.mean_electrons)*c.mean_electrons*EV_ERG
    np.testing.assert_allclose(r.auger.channel_power,ref,rtol=3e-13,atol=0)

def test_combined_feedback(model):
    d,a,m,k=model;x=rt.AugerEnergyKernels.prepare(d,a,k,prescription='energy_balance',invalid='partial');p=rt.FS10AugerKernels.prepare(d,x,m);f=radiation(k.grid,8000.);r=p.rates(f)
    frac=np.zeros((1,k.layout.nstages));frac[0,0:2]=[.8,.2];frac[0,2]=1
    state=rt.PlasmaState(k.layout,[1e4],[100.],[1.,3e-5],frac)
    v=p.feedback(state,r);s=p.ledger(state,f,r)
    assert s.energy.auger_power[0]>0
    for name in v.__dataclass_fields__:
        np.testing.assert_allclose(getattr(v,name),getattr(s.primary,name)+getattr(s.auger,name),rtol=2e-12,atol=1e-35)
    assert s.auger.lya_power[0]<=s.auger.excitation_power[0]
    assert np.all(s.auger.helium_ionization_power==0)
    assert np.all(s.auger.helium_ii_ionization_power==0)
    np.testing.assert_allclose(s.energy.relaxation.absorbed_power,v.band_power_erg_cm3_s.sum(axis=1)+s.energy.relaxation.ionic_potential_power+s.energy.relaxation.known_fluorescence_power+s.remaining_power,rtol=2e-14)

@pytest.mark.parametrize('bare',[False,True])
def test_zero(model,bare):
    d,a,m,k=model;x=rt.AugerEnergyKernels.prepare(d,a,k,prescription='energy_balance',invalid='partial');p=rt.FS10AugerKernels.prepare(d,x,m);f=radiation(k.grid,8000.,1e10 if bare else 0);r=p.rates(f)
    frac=np.zeros((1,k.layout.nstages));frac[0,np.array(k.layout.offsets[1:])-1 if bare else k.layout.offsets[:-1]]=1
    state=rt.PlasmaState(k.layout,[1e4],[100.],[1.,3e-5],frac);s=p.ledger(state,f,r)
    assert not np.any(s.energy.auger_power) and not np.any(s.auger.frequencies_s)
    assert not np.any(s.primary.band_power_erg_cm3_s)

def test_guards(model):
    d,a,m,k=model;x=rt.AugerEnergyKernels.prepare(d,a,k,prescription='energy_balance',invalid='partial');p=rt.FS10AugerKernels.prepare(d,x,m,max_output_bytes=1)
    with pytest.raises(ValueError,match='output exceeds'):p.rates(radiation(k.grid,8000.))
    with pytest.raises(ValueError,match='matching photon grid'):p.auger_rates(rt.RadiationField([1,2],[[1.]]))

def test_self_consistent(model):
    d,a,m,k=model;x=rt.AugerEnergyKernels.prepare(d,a,k,prescription='energy_balance',invalid='partial');p=rt.FS10AugerKernels.prepare(d,x,m);f=radiation(k.grid,8000.,1e9)
    l=k.layout;c=np.full(l.nstages,1e-14);r=np.full(l.nstages,1e-12);c[np.array(l.offsets[1:])-1]=0;r[np.array(l.offsets[:-1])]=0
    tab=rt.ElectronRateTable(l,[100.,1e6],[c,c],[r,r],np.zeros((2,l.nstages)),'synthetic')
    v=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,3e-5],k.branches,f,primary_bands=p,deposition=m)
    assert v.stationarity_residual.max()<1e-9 and v.feedback_rate_error.max()<1e-9
    assert v.auger_deposition.energy.auger_power[0]>0
    np.testing.assert_allclose(v.absorbed_photon_power,v.secondary.band_power_erg_cm3_s.sum(axis=1)+v.unresolved_shell_binding_power,rtol=2e-12)
    old=rt.FS10PrimaryKernels.prepare(d,k.branches,m)
    base=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,3e-5],k.branches,f,primary_bands=old,deposition=m)
    assert base.auger_deposition is None
