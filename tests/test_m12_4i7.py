"""Integrated synthetic network checks; not independent physical atomic validation."""
import numpy as np
import pytest
from chianti_tools import rt
from test_m12_4i5 import model
from test_m12_4i3 import inputs, ROOT
from test_m12_4h import sec, radiation

@pytest.mark.parametrize('flux',[0.,1e9])
def test_full_ledger_and_lines(model,inputs,flux):
    d,a,dep,k=model;fl=inputs[2];l=k.layout
    kin=rt.AugerEnergyKernels.prepare(d,a,k,prescription='energy_balance',invalid='partial')
    bands=rt.FS10AugerKernels.prepare(d,kin,dep)
    lines=rt.FluorescenceLineKernels.prepare(d,fl,l,k.grid,missing='partial');lines.check_relaxation(k)
    c=np.full(l.nstages,1e-14);r=np.full(l.nstages,1e-12);c[np.array(l.offsets[1:])-1]=0;r[np.array(l.offsets[:-1])]=0
    tab=rt.ElectronRateTable(l,[100.,1e6],[c,c],[r,r],np.zeros((2,l.nstages)),'synthetic')
    f=radiation(k.grid,8000.,flux)
    v=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,3e-5],k.branches,f,primary_bands=bands,deposition=dep)
    s=v.secondary;led=v.auger_deposition;rr=led.energy.relaxation;out=lines.volume_rates(v.equilibrium.state,f)
    np.testing.assert_allclose(out.known_fluorescence_power,rr.known_fluorescence_power,rtol=1e-12)
    np.testing.assert_allclose(out.missing_fluorescence_events,rr.missing_fluorescence_events,rtol=1e-12)
    p=s.hydrogen_ionization_power+s.helium_ionization_power+s.helium_ii_ionization_power+s.heat_power+s.excitation_power+s.unresolved_power
    np.testing.assert_allclose(v.absorbed_photon_power,p+rr.ionic_potential_power+out.known_fluorescence_power+led.remaining_power,rtol=1e-12)
    assert max(v.stationarity_residual.max(),v.feedback_rate_error.max())<=1e-9
    assert np.all(v.equilibrium.state.fractions>=0)
    if flux==0:assert np.all(out.photon_emissivity==0) and np.all(p==0)


@pytest.mark.parametrize('flux',[0.,1e9])
def test_integrated_reference(model,inputs,tmp_path,flux,monkeypatch):
    # Read the same synthetic line table independently of the library.
    monkeypatch.syspath_prepend(str(ROOT/'qualification/rt'))
    from qualify_m12_4i7 import audit_state
    from qualify_m12_4i6 import raw_reference
    d,a,dep,k=model;fl=inputs[2];l=k.layout
    ar=tmp_path/'atomic';(ar/'auger').mkdir(parents=True);(ar/'auger/table3').write_bytes((tmp_path/'table3').read_bytes());(ar/'photo').symlink_to(ROOT/'atomic/photo',target_is_directory=True)
    raw=raw_reference(ar,l,k.grid)
    kin=rt.AugerEnergyKernels.prepare(d,a,k,prescription='energy_balance',invalid='partial');bands=rt.FS10AugerKernels.prepare(d,kin,dep)
    lines=rt.FluorescenceLineKernels.prepare(d,fl,l,k.grid,missing='partial')
    # A deliberately synthetic H/Fe CX pair, not CHXDAT scientific data.
    cp=tmp_path/'cx.txt';cp.write_text('Charge Transfer Data v5.2.0\n4\nH I\n1\n01 26 02 01 01 2 5 0.001 0 0 0 0\nHe I\n0\nH II\n1\n01 26 01 01 01 2 5 0.0002 0 0 0 0\nHe II\n0\n');cx=rt.ChargeExchangeFits(cp)
    c=np.full(l.nstages,1e-14);r=np.full(l.nstages,1e-12);c[np.array(l.offsets[1:])-1]=0;r[np.array(l.offsets[:-1])]=0
    tab=rt.ElectronRateTable(l,[100.,1e6],[c,c],[r,r],np.zeros((2,l.nstages)),'synthetic')
    f=radiation(k.grid,8000.,flux)
    kw=dict(charge_exchange=cx,primary_bands=bands,deposition=dep)
    v=rt.solve_coupled_equilibrium(tab,[1e4],[100.],[1.,3e-5],k.branches,f,**kw)
    out=audit_state(v,tab,k.branches,f,cx,lines,raw,1,d,a)
    assert max(out['absorption_energy_error'],out['branch_event_error'],out['line_error'],out['photon_closure'],out['partition'])<1e-12
    assert out['dense']['max_element_L1']<1e-7
    scaled=rt.RadiationField(k.grid.edges_eV,f.photon_intensity_cm2_s*10,f.energy_intensity_erg_cm2_s*10)
    sv=rt.solve_coupled_equilibrium(tab,[1e4],[1000.],[1.,3e-5],k.branches,scaled,**kw)
    np.testing.assert_allclose(v.equilibrium.state.fractions,sv.equilibrium.state.fractions,rtol=1e-6,atol=1e-9)
    np.testing.assert_allclose(v.secondary.heat_power,sv.secondary.heat_power/100,rtol=1e-6,atol=0)
