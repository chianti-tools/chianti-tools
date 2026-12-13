"""Line-resolved KM93 emission: numerical fixtures, no private table3 required."""
from pathlib import Path
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.sed import EV_ERG
from chianti_tools.rt.fluorescence_lines import HC_EV_ANGSTROM
from test_m12_4i3 import inputs, state_field  # same deliberately unequal jj weights

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def prepared(inputs):
    d,a,f,p,l,g = inputs
    k = rt.FluorescenceLineKernels.prepare(d,f,l,g,missing='partial')
    ledger = rt.RelaxationEnergyKernels.prepare(*inputs,missing_auger='single',missing_fluorescence='partial')
    return k,ledger


def test_original_line_identity_and_units(prepared):
    k,ledger=prepared
    state,field=state_field(ledger)
    rates=k.volume_rates(state,field)
    assert [(r.Z,r.q,r.shell,r.delta,r.line_id) for r in rates.records]==[(26,0,1,0,1),(26,0,3,0,1),(26,0,4,0,1)]
    assert all(r.emitting_charge==1 for r in rates.records)
    np.testing.assert_array_equal(rates.energy_eV,[7000.,100.,90.])
    np.testing.assert_array_equal(rates.energy_keV,[7.,.1,.09])
    assert rates.source_sha256["table3"]==k.source_sha256["table3"]
    assert rates.missing_shells==k.missing_shells
    np.testing.assert_allclose(rates.wavelength_angstrom*rates.energy_eV,12398.419843320026,rtol=2e-15)
    np.testing.assert_allclose(rates.energy_emissivity,rates.photon_emissivity*rates.energy_eV*EV_ERG,rtol=2e-15,atol=0)
    with pytest.raises(ValueError):rates.photon_emissivity[0,0]=0


def test_independent_v95_line_contractions(inputs,prepared):
    d,_,_,_,l,g=inputs;k,ledger=prepared
    state,field=state_field(ledger)
    result=k.volume_rates(state,field)
    e=np.sqrt(g.edges_eV[:-1]*g.edges_eV[1:]);sig={}
    for n,ell,p in d._partial[26,0]:
        x=e/p[2];s=p[3]*1e-18*((x-1)**2+p[6]**2)*x**(p[5]/2-5.5-ell)*(1+np.sqrt(x/p[4]))**(-p[5]);s[e<p[0]]=0
        sig[n,ell]=s
    expected=np.array([field.photon_intensity_cm2_s[0]@sig[1,0]*.5,
                       field.photon_intensity_cm2_s[0]@sig[2,1]/3*.5,
                       field.photon_intensity_cm2_s[0]@sig[2,1]*2/3])*100*3e-5
    np.testing.assert_allclose(result.photon_emissivity[0],expected,rtol=3e-14,atol=0)
    assert np.all(result.photon_emissivity[1:]==0)


@pytest.mark.parametrize('moment',[False,True])
def test_relaxation_ledger_closure(prepared,moment):
    k,ledger=prepared;k.check_relaxation(ledger)
    state,field=state_field(ledger,moment)
    a=k.volume_rates(state,field);b=ledger.volume_rates(state,field)
    np.testing.assert_allclose(a.known_fluorescence_power,b.known_fluorescence_power,rtol=3e-14,atol=0)
    np.testing.assert_allclose(a.missing_fluorescence_events,b.missing_fluorescence_events,rtol=3e-14,atol=0)
    np.testing.assert_allclose(a.absorption_events,b.absorption_events,rtol=3e-14,atol=0)
    assert a.missing_fluorescence_events[0]>0
    assert a.missing_absorption_fraction[0]==a.missing_fluorescence_events[0]/a.absorption_events[0]
    assert np.isnan(a.missing_absorption_fraction[1:]).all()
    assert np.all(a.absorption_events[1:]==0)


def test_strict_and_grid_guards(inputs):
    d,_,f,_,l,g=inputs
    with pytest.raises(ValueError,match='missing active fluorescence'):rt.FluorescenceLineKernels.prepare(d,f,l,g)
    with pytest.raises(ValueError,match='missing-data policy'):rt.FluorescenceLineKernels.prepare(d,f,l,g,missing='zero')
    with pytest.raises(ValueError,match='threshold-aligned'):rt.FluorescenceLineKernels.prepare(d,f,l,rt.EnergyGrid([1,1e5]),missing='partial')
    with pytest.raises(ValueError,match='memory limit'):rt.FluorescenceLineKernels.prepare(d,f,l,g,missing='partial',max_kernel_bytes=8)


def test_source_mismatch(inputs,prepared,tmp_path):
    d,_,f,_,l,g=inputs;_,ledger=prepared
    path=tmp_path/'changed_table3';path.write_text(''.join(f'{r.Z:3d}{r.q+1:3d}{r.shell:3d}{r.delta:3d}{r.line_id:3d}{r.energy_eV:8.1f}{r.photon_yield*2:7.4f}\n' for r in f.records.values()))
    k=rt.FluorescenceLineKernels.prepare(d,rt.FluorescenceYields(path),l,g,missing='partial')
    with pytest.raises(ValueError,match='source mismatch'):k.check_relaxation(ledger)


def test_hydrogen_only_and_empty_lines(inputs):
    d,_,f,_,_,_=inputs;l=rt.IonLayout((1,))
    g=rt.EnergyGrid.logarithmic(1,1e5,10,thresholds_eV=d.thresholds(l,model='subshell'))
    k=rt.FluorescenceLineKernels.prepare(d,f,l,g)
    s=rt.PlasmaState(l,[1e4],[100],[1],[[1,0]])
    field=rt.RadiationField(g.edges_eV,np.ones((1,len(g.edges_eV)-1)))
    r=k.volume_rates(s,field)
    assert r.records==() and r.photon_emissivity.shape==(1,0)
    assert r.absorption_events[0]>0 and r.missing_fluorescence_events[0]==0
    assert r.known_fluorescence_power[0]==0
    assert not np.any(r.bin_spectrum([1,10]).photon_emissivity)


def test_binning_edges_and_loss_budgets(prepared):
    k,ledger=prepared;state,field=state_field(ledger);r=k.volume_rates(state,field)
    b=r.bin_spectrum([90,100,7000])
    np.testing.assert_array_equal(b.photon_emissivity[:,0],r.photon_emissivity[:,2])
    np.testing.assert_allclose(b.photon_emissivity[:,1],r.photon_emissivity[:,:2].sum(axis=1),rtol=1e-15,atol=0)
    assert np.all(b.below_photons==0) and np.all(b.above_photons==0)
    c=r.bin_spectrum([95,200])
    np.testing.assert_array_equal(c.below_photons,r.photon_emissivity[:,2])
    np.testing.assert_array_equal(c.above_photons,r.photon_emissivity[:,0])
    np.testing.assert_allclose(c.photon_emissivity.sum(axis=1)+c.below_photons+c.above_photons,r.known_photon_rate,rtol=2e-15,atol=0)
    np.testing.assert_allclose(c.energy_emissivity.sum(axis=1)+c.below_energy+c.above_energy,r.known_fluorescence_power,rtol=2e-15,atol=0)
    with pytest.raises(ValueError):r.bin_spectrum([1,2,2])
    with pytest.raises(ValueError,match='memory limit'):r.bin_spectrum([1,2],max_output_bytes=8)


def test_batch_threads_and_moment_invariance(prepared):
    k,ledger=prepared;s,f=state_field(ledger);_,f0=state_field(ledger,False)
    a=k.volume_rates(s,f,threads=1);b=k.volume_rates(s,f0,threads=8)
    for name in ('photon_emissivity','energy_emissivity','absorption_events','missing_fluorescence_events'):
        np.testing.assert_array_equal(getattr(a,name),getattr(b,name))
    for j in range(len(s.temperature_K)):
        sub=rt.PlasmaState(s.layout,s.temperature_K[j:j+1],s.hydrogen_density_cm3[j:j+1],s.abundance_per_H,s.fractions[j:j+1])
        q=rt.RadiationField(f.energy_edges_eV,f.photon_intensity_cm2_s[j:j+1])
        c=k.volume_rates(sub,q,threads=8)
        np.testing.assert_array_equal(a.photon_emissivity[j:j+1],c.photon_emissivity)


def test_volume_guard_and_layout(prepared):
    k,ledger=prepared;s,f=state_field(ledger)
    with pytest.raises(ValueError,match='memory limit'):k.volume_rates(s,f,max_output_bytes=8)
    with pytest.raises(ValueError,match='grid mismatch'):k.volume_rates(s,rt.RadiationField([1,2],[[1],[1],[1]]))
    with pytest.raises(ValueError,match='dimensions'):k.volume_rates(s,rt.RadiationField(f.energy_edges_eV,f.photon_intensity_cm2_s[:1]))
    with pytest.raises(ValueError):k.volume_rates(s,f,threads=0)
    with pytest.raises(ValueError):k.vacancy_sigma_cm2[0,0]=0


def test_zero_yield_and_cascade_identity(inputs,tmp_path):
    d,_,_,_,l,g=inputs
    rows=[(26,1,1,0,1,7000.,0.),(26,1,1,1,1,7000.,.5),(26,1,1,2,1,7000.,.25)]
    path=tmp_path/'table3';path.write_text(''.join(f'{z:3d}{st:3d}{s:3d}{delta:3d}{line:3d}{e:8.1f}{y:7.4f}\n' for z,st,s,delta,line,e,y in rows))
    k=rt.FluorescenceLineKernels.prepare(d,rt.FluorescenceYields(path),l,g,missing='partial')
    s=rt.PlasmaState(l,[1e4],[100],[1.,3e-5],[[1,0]+[1]+[0]*26]);f=rt.RadiationField(g.edges_eV,np.ones((1,len(g.edges_eV)-1))*1e9)
    r=k.volume_rates(s,f)
    assert [v.emitting_charge for v in r.records]==[1,2,3]
    assert r.photon_emissivity[0,0]==0
    assert r.photon_emissivity[0,1]==2*r.photon_emissivity[0,2]>0
    assert r.bin_spectrum([6999,7000]).photon_emissivity[0,0]==r.known_photon_rate[0]
