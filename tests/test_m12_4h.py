"""M12.4h: synthetic table fixture; original FS10 data are external/private."""
from pathlib import Path
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.fs10 import _C_X, ION_EV
from chianti_tools.rt.sed import EV_ERG
ROOT=Path(__file__).resolve().parents[1]

@pytest.fixture(scope='module')
def sec(tmp_path_factory):
    p=tmp_path_factory.mktemp('sec');(p/'x_int_tables').mkdir()
    # Match dimensions, but deliberately synthetic coefficients, not FS10 data.
    E=np.geomspace(10,9937.21,258)
    for x in _C_X:
        name=f'log_xi_{np.log10(x):.1f}.dat' if x<.3 else f'xi_{x:.3f}.dat'
        ion=np.column_stack([(1-x)*.2*(E>=13.6),(1-x)*.04*(E>=24.6),x*.03*(E>=54.4)])
        ex=(1-x)*.1*(E>=10.2);heat=1-ion.sum(axis=1)-ex
        v=np.column_stack([E,ion.sum(axis=1),heat,ex,ex*E/10.2*.8,ion*E[:,None]/ION_EV,heat])
        np.savetxt(p/'x_int_tables'/name,v,header=f'fHI fHeI fHeII z T(K)\n{1-x:.10g} {1-x:.10g} {x:.10g} 10 100\nenergy f_ion f_heat f_exc n_Lya n_HI n_HeI n_HeII Shull',comments='')
    return p


def test_nodes_and_validation(sec):
    m=rt.FS10Deposition(sec)
    assert m.values.shape==(14,258,8) and len(m.source_sha256)==14
    assert np.allclose(m.raw(m.energy_eV[None,:],m.ionized_fraction[:,None],reference=False),m.values,rtol=2e-14,atol=1e-15)
    with pytest.raises(ValueError):m.raw(-1,.1)
    with pytest.raises(ValueError):m.raw(100,2)
    with pytest.raises(ValueError):rt.FS10Deposition(sec,high_energy='invent')


def test_budget_and_thresholds(sec):
    m=rt.FS10Deposition(sec);E=np.r_[0,1,10,10.1,13.59,24.59,54.39,np.geomspace(10,1e5,1000)]
    v=m.node_energy(E)
    assert np.all(v>=0) and np.all(v[:,:,:5].sum(axis=-1)<=E[:,None]*(1+1e-14))
    for i,I in enumerate(ION_EV):assert np.all(v[E<I,:,i]==0)
    assert np.all(v[E<10.2,:,3]==E[E<10.2,None]) and np.all(v[E<10.2,:,4:]==0)
    assert np.all(v[:,:,5]<=v[:,:,4]) and np.all(v[E>m.energy_eV[-1]]==0)


def test_asymptotic_fractions_not_fixed_counts(sec):
    m=rt.FS10Deposition(sec,high_energy='asymptotic')
    E=m.energy_eV[-1];v=m.node_energy([E,2*E]);assert np.allclose(v[1],2*v[0])


def test_outside_x(sec):
    m=rt.FS10Deposition(sec,ionized_outside='raise')
    with pytest.raises(ValueError,match='outside'):m.interpolate_nodes(np.zeros((1,14,6)),np.array([0.]))


@pytest.fixture(scope='module')
def model(sec):
    l=rt.IonLayout((1,2));d=rt.PhotoCrossSections(ROOT/'atomic');a=rt.AugerProbabilities(ROOT/'atomic/auger/table2');m=rt.FS10Deposition(sec)
    g=rt.EnergyGrid.logarithmic(1,1e5,128,thresholds_eV=rt.primary_electron_thresholds(d,l,m.electron_edges_eV));b=a.kernels(d,l,g,missing='single');p=rt.FS10PrimaryKernels.prepare(d,b,m)
    c=[1e-14,0,1e-14,1e-15,0];r=[0,3e-13,0,1e-12,2e-12]
    tab=rt.ElectronRateTable(l,[100,1e6],[c,c],[r,r],np.zeros((2,5)),'synthetic')
    return l,d,a,m,g,b,p,tab


def radiation(g,E,flux=1e10):
    ph=np.zeros((1,len(g.edges_eV)-1));ph[0,np.searchsorted(g.edges_eV,E,side='right')-1]=flux
    return rt.RadiationField(g.edges_eV,ph,ph*E*EV_ERG)


@pytest.mark.parametrize('E',[20.,25.,100.,1000.,20000.])
def test_group_moments(model,E):
    l,d,a,m,g,b,p,tab=model;f=radiation(g,E);r=p.rates(f)
    assert np.allclose(r.primary_power,b.base.rates(f)[1],rtol=3e-12,atol=0)
    assert np.all(r.channel_power[...,:5].sum(axis=-1)<=r.primary_power[:,None,:]*(1+3e-12))


def test_coupling_and_absent_targets(model):
    l,d,a,m,g,b,p,tab=model;f=radiation(g,200.);r=p.rates(f)
    s=rt.PlasmaState(l,[1e4],[100],[1.,.083],[[.8,.2,.7,.2,.1]])
    dep=p.feedback(s,r)
    assert dep.helium_ii_ionization_power[0]>0 and dep.excitation_power[0]>=dep.lya_power[0]>0
    assert np.allclose(dep.band_power_erg_cm3_s.sum(axis=1),dep.hydrogen_ionization_power+dep.helium_ionization_power+dep.helium_ii_ionization_power+dep.heat_power+dep.excitation_power+dep.unresolved_power,rtol=2e-14)
    absent=rt.PlasmaState(l,[1e4],[100],[1.,.083],[[0.,1.,0.,0.,1.]])
    no=p.feedback(absent,r);assert np.all(no.frequencies_s==0) and no.excitation_power[0]==0
    sol=rt.solve_coupled_equilibrium(tab,[1e4],[100],[1,.083],b,f,primary_bands=p,deposition=m)
    assert sol.stationarity_residual[0]<1e-9 and sol.feedback_rate_error[0]<1e-9
    assert sol.secondary.helium_ii_ionization_power[0]>0
    dark=rt.solve_coupled_equilibrium(tab,[1e4],[100],[1,.083],b,radiation(g,200.,0.),primary_bands=p,deposition=m)
    assert dark.feedback_iterations==1 and not np.any(dark.secondary.frequencies_s)


def test_moment_and_memory_guards(model):
    l,d,a,m,g,b,p,tab=model;f=radiation(g,100.)
    with pytest.raises(ValueError,match='moments'):p.rates(rt.RadiationField(g.edges_eV,f.photon_intensity_cm2_s))
    small=rt.FS10PrimaryKernels.prepare(d,b,m,max_output_bytes=1)
    with pytest.raises(ValueError,match='output exceeds'):small.rates(f)
    g0=rt.EnergyGrid.logarithmic(1,1e5,32,thresholds_eV=d.thresholds(l,model='subshell'))
    with pytest.raises(ValueError,match='thresholds'):rt.FS10PrimaryKernels.prepare(d,a.kernels(d,l,g0,missing='single'),m)
