"""M12.5i.2: independent fixed-state contractions and guarded radiation ledger.

Synthetic electron balance and cooling coefficients exercise the existing native
PIE/Auger solver; original GF2012 and the two archived SEDs remain real data.
No test claims full CHIANTI PIE curve qualification.
"""
from dataclasses import replace
from pathlib import Path
import numpy as np
import pytest
from chianti_tools import rt
from test_m12_4i5 import model
from test_m12_4i3 import inputs
from test_m12_4h import sec, radiation

ROOT=Path(__file__).resolve().parents[1]
SED_DIR=ROOT/'qualification/private/sed_reference'


@pytest.fixture(scope='module')
def sed():
    return rt.SED.from_starburst99(SED_DIR/'standard.spectrum1',age_myr=1)


def test_dark_field():
    g=rt.EnergyGrid.logarithmic(1,1e5,20,thresholds_eV=[1000.])
    f=rt.prescribed_pie_field(None,g,[1.,10.]);assert f.photon_intensity_cm2_s.shape==(2,len(g.edges_eV)-1)
    assert not f.photon_intensity_cm2_s.any() and not f.energy_intensity_erg_cm2_s.any()


def test_inverse_square(sed):
    g=rt.EnergyGrid.logarithmic(1,1e5,40)
    f=rt.prescribed_pie_field(sed,g,[10.,20.])
    assert f.photon_intensity_cm2_s[0].sum()>0
    np.testing.assert_allclose(f.photon_intensity_cm2_s[0],4*f.photon_intensity_cm2_s[1],rtol=1e-15)
    np.testing.assert_allclose(f.energy_intensity_erg_cm2_s[0],4*f.energy_intensity_erg_cm2_s[1],rtol=1e-15)


def test_hard_filter_no_renormalization():
    sed=rt.SED.from_shape(SED_DIR/'pg1211_spectrum.dat',format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)
    g=rt.EnergyGrid.logarithmic(1,1e5,41,thresholds_eV=[1000.]);keep=g.edges_eV[:-1]>=1000.
    f=rt.prescribed_pie_field(sed,g,[1000.]);h=rt.prescribed_pie_field(sed,g,[1000.],cutoff_eV=1000.)
    assert h.photon_intensity_cm2_s.sum()>0 and h.photon_intensity_cm2_s.sum()<f.photon_intensity_cm2_s.sum()
    np.testing.assert_array_equal(h.photon_intensity_cm2_s,f.photon_intensity_cm2_s*keep)
    np.testing.assert_array_equal(h.energy_intensity_erg_cm2_s,f.energy_intensity_erg_cm2_s*keep)


def test_field_guards(sed):
    g=rt.EnergyGrid.logarithmic(1,1e5,41)
    with pytest.raises(ValueError):rt.prescribed_pie_field(sed,g,[0.])
    with pytest.raises(ValueError):rt.prescribed_pie_field(sed,g,[1.],cutoff_eV=1234.5)
    with pytest.raises(ValueError):rt.prescribed_pie_field(sed,g,[np.nan])


@pytest.fixture
def case(model):
    d,a,m,k=model;l=k.layout
    p=rt.FS10AugerKernels.prepare(d,rt.AugerEnergyKernels.prepare(d,a,k,prescription='energy_balance',invalid='partial'),m)
    c=np.full(l.nstages,1e-14);r=np.full(l.nstages,1e-12);c[np.array(l.offsets[1:])-1]=0;r[np.array(l.offsets[:-1])]=0
    tab=rt.ElectronRateTable(l,[100.,1e6],[c,c],[r,r],np.zeros((2,l.nstages)),'synthetic')
    t=np.array([1e4,2e4]);f=radiation(k.grid,8000.,1e9);field=rt.RadiationField(k.grid.edges_eV,np.r_[f.photon_intensity_cm2_s,np.zeros_like(f.photon_intensity_cm2_s)],np.r_[f.energy_intensity_erg_cm2_s,np.zeros_like(f.energy_intensity_erg_cm2_s)])
    sol=rt.solve_coupled_equilibrium(tab,t,[100.,100.],[1.,3e-5],k.branches,field,primary_bands=p,deposition=m)
    coefficients=np.arange(2*l.nstages*3,dtype=float).reshape(2,l.nstages,3)*1e-26
    coefficients[:,np.array(l.offsets[1:])-1]=0
    b=rt.ChiantiCoolingTable(l,t,coefficients,missing_cel=np.zeros(l.nstages,bool))
    rr=np.ones((2,l.nstages))*1e-25;rr[:,l.offsets[:-1]]=0;dr=rr*.2;dr[:,np.array(l.offsets[1:])-1]=0
    rec=rt.RecombinationThermalCoefficients(l,t,np.zeros_like(rr),np.zeros_like(rr),rr,dr,np.zeros(l.nstages,bool),np.zeros((l.nstages,2),bool),{}, {})
    gf=rt.GnatFerlandCooling(ROOT/'atomic/cooling')
    return sol,gf,dict(baseline=b,recombination=rec,gaunt=1.2)


def test_actual_kernel_matched_cooling(case):
    sol,gf,kw=case;d=rt.compare_pie_cooling(sol,gf,**kw);s=sol.equilibrium.state
    np.testing.assert_array_equal(d['fractions'],s.fractions)
    np.testing.assert_allclose(d['gf_cooling_power'],gf.prepare_table(s.layout).volume_rates(s).total_power,rtol=1e-14)
    v=rt.modern_thermal_losses(s,kw['baseline'],kw['recombination'],gaunt_factor=kw['gaunt'])
    np.testing.assert_allclose(d['modern_cooling_power'],v.electron_cooling,rtol=1e-14)
    np.testing.assert_allclose(d['modern_process_power'].sum(1),d['modern_cooling_power'],rtol=1e-14)
    assert d['radiation_energy_closure_error'].max()<5e-12


def test_actual_kernel_photoheat(case):
    sol,gf,kw=case;d=rt.compare_pie_cooling(sol,gf,**kw)
    assert d['auger_heat'][0]>0 and d['primary_heat'][0]>0
    np.testing.assert_allclose(d['photoheat'],sol.secondary.heat_power,rtol=2e-12,atol=0)
    np.testing.assert_array_equal(d['modern_partial_net_heating'],d['photoheat']-d['modern_cooling_power'])
    np.testing.assert_allclose(d['absorbed_photon_power'],d['primary_kinetic_power']+d['auger_kinetic_power']+d['ionic_potential_power']+d['known_fluorescence_power']+d['signed_relaxation_remainder'],rtol=5e-12,atol=0)
    assert 'cx_potential_power' not in d


def test_dark_no_heat(case):
    sol,gf,kw=case;d=rt.compare_pie_cooling(sol,gf,**kw)
    for key in ('photoheat','primary_heat','auger_heat','absorbed_photon_power','radiation_energy_closure_error'):
        assert d[key][1]==0
    assert d['modern_partial_net_heating'][1]==-d['modern_cooling_power'][1]<0


def test_missing_or_unconverged(case):
    sol,gf,kw=case
    with pytest.raises(ValueError,match='FS10 deposition'):rt.compare_pie_cooling(replace(sol,auger_deposition=None),gf,**kw)
    with pytest.raises(ValueError,match='qualified'):rt.compare_pie_cooling(replace(sol,stationarity_residual=np.ones(2)),gf,**kw)
    with pytest.raises(ValueError,match='qualified'):rt.compare_pie_cooling(replace(sol,feedback_rate_error=np.ones(2)),gf,**kw)


def test_charge_and_energy_guards(case):
    sol,gf,kw=case
    eq=replace(sol.equilibrium,electron_density_cm3=2*sol.equilibrium.electron_density_cm3)
    with pytest.raises(ValueError,match='charge balance'):rt.compare_pie_cooling(replace(sol,equilibrium=eq),gf,**kw)
    with pytest.raises(ValueError,match='energy ledger'):rt.compare_pie_cooling(replace(sol,absorbed_photon_power=2*sol.absorbed_photon_power),gf,**kw)
    p=replace(sol.auger_deposition.primary,heat_power=2*sol.auger_deposition.primary.heat_power)
    with pytest.raises(ValueError,match='partition'):rt.compare_pie_cooling(replace(sol,auger_deposition=replace(sol.auger_deposition,primary=p)),gf,**kw)


def test_signed_remainder_and_lya(case):
    sol,gf,kw=case;d=rt.compare_pie_cooling(sol,gf,**kw)
    # Signed remainder need not be nonnegative; Ly-alpha is included in excitation.
    np.testing.assert_array_equal(d['signed_relaxation_remainder'],sol.auger_deposition.remaining_power)
    for label in ('primary','auger'):
        assert np.all(d[label+'_lya_power']<=d[label+'_excitation_power'])
        channels=['heat_power','hydrogen_ionization_power','helium_ionization_power','helium_ii_ionization_power','excitation_power','unresolved_power']
        np.testing.assert_allclose(sum(d[label+'_'+k] for k in channels),d[label+'_kinetic_power'],rtol=5e-12,atol=0)


def test_cx_mismatch_guard(case,inputs):
    sol,gf,kw=case;_,_,_,ip,_,_=inputs
    cx=rt.ChargeExchangeFits(ROOT/'atomic/cx/CHXDAT.txt')
    with pytest.raises(ValueError,match='CX and ionization potentials'):rt.compare_pie_cooling(sol,gf,**kw,cx=cx)
    # This manufactured solution deliberately did not enable CX.
    with pytest.raises(ValueError,match='solved CX reaction network'):rt.compare_pie_cooling(sol,gf,**kw,cx=cx,ip=ip)


def test_batch_merge(monkeypatch):
    import sys
    monkeypatch.syspath_prepend(str(ROOT/'examples'))
    from rt_compare_pie_cooling import concatenate
    rows=[{'temperature_K':np.array([t]),'fractions':np.array([[.2,.8]]),'missing_cel':np.array([False,True])} for t in (1e4,2e4)]
    d=concatenate(rows);np.testing.assert_array_equal(d['temperature_K'],[1e4,2e4]);assert d['fractions'].shape==(2,2);assert d['missing_cel'].shape==(2,)
    with pytest.raises(ValueError,match='atomic mask'):concatenate([rows[0],dict(rows[1],missing_cel=np.array([False,False]))])
