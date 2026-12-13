"""Ground-state potential and partial fluorescence ledger, no heating."""
from pathlib import Path
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.sed import EV_ERG
from chianti_tools.rt.electron_rates import _CM_EV

ROOT=Path(__file__).resolve().parents[1]


def iproot(tmp_path, text=None):
    (tmp_path/'VERSION').write_text('11.0.2\n')
    (tmp_path/'ip').mkdir()
    if text is None:
        text=''.join(f'{z} {q+1} {10*(q+1)/_CM_EV:.17g}\n' for z in (1,26) for q in range(z))
    (tmp_path/'ip/chianti.ip').write_text(text+'-1\n% bibliography\n')
    return tmp_path


def test_ip_units_and_chain(tmp_path):
    p=rt.IonizationPotentials(iproot(tmp_path))
    assert p.energy_eV(26,1,4)==pytest.approx(90.)
    assert p.energy_eV(26,26,26)==0
    assert p.values_eV[1,0]==pytest.approx(10.)
    with pytest.raises(KeyError): p.energy_eV(2,0,1)
    with pytest.raises(ValueError): p.energy_eV(26,4,1)
    with pytest.raises(TypeError): p.values_eV[1,0]=0


@pytest.mark.parametrize('text',['1 1 0\n','1 1 1\n1 1 2\n','1 2 3\n','1 1 nan\n','1.5 1 2\n'])
def test_bad_ip(tmp_path,text):
    with pytest.raises(ValueError): rt.IonizationPotentials(iproot(tmp_path,text))


@pytest.fixture
def inputs(tmp_path):
    p=rt.IonizationPotentials(iproot(tmp_path)); a=rt.AugerProbabilities(ROOT/'atomic/auger/table2')
    # Artificial fluorescence yields deliberately unequal for the 2p pair.
    rows=[(26,1,1,0,1,7000.,.5),(26,1,3,0,1,100.,.5),(26,1,4,0,1,90.,1.)]
    fpath=tmp_path/'table3';fpath.write_text(''.join(f'{z:3d}{st:3d}{s:3d}{d:3d}{il:3d}{e:8.1f}{y:7.4f}\n' for z,st,s,d,il,e,y in rows))
    f=rt.FluorescenceYields(fpath); d=rt.PhotoCrossSections(ROOT/'atomic'); l=rt.IonLayout((1,26));g=rt.EnergyGrid.logarithmic(1,1e5,64,thresholds_eV=d.thresholds(l,model='subshell'))
    return d,a,f,p,l,g


@pytest.fixture
def kernels(inputs):
    return rt.RelaxationEnergyKernels.prepare(*inputs,missing_auger='single',missing_fluorescence='partial')


def test_strict_policies(inputs):
    with pytest.raises(ValueError,match='missing active Auger'):rt.RelaxationEnergyKernels.prepare(*inputs)
    with pytest.raises(ValueError,match='missing active fluorescence'):rt.RelaxationEnergyKernels.prepare(*inputs,missing_auger='single')
    with pytest.raises(ValueError):rt.RelaxationEnergyKernels.prepare(*inputs,missing_fluorescence='zero')


def test_ionic_energy_branches(inputs,kernels):
    _,_,_,p,l,_=inputs;b=kernels.branches
    expected=np.zeros_like(b.base.sigma_cm2)
    for z in l.atomic_numbers:
        for q in range(z): expected[l.stage_index(z,q)]=b.adjacent_sigma_cm2[l.stage_index(z,q)]*p.energy_eV(z,q,q+1)
    for j,(z,q,u) in enumerate(b.upward_jumps):expected[l.stage_index(z,q)]+=b.jump_sigma_cm2[j]*p.energy_eV(z,q,u)
    np.testing.assert_array_equal(expected,kernels.ionic_potential_eV_cm2)


def test_weighted_fluorescence_and_coverage(inputs,kernels):
    d,a,f,p,l,g=inputs;v=kernels.vacancies
    assert v[26,0,2,1,3].statistical_weight==1/3
    assert v[26,0,2,1,4].statistical_weight==2/3
    assert v[26,0,2,1,3].fluorescence_eV==50
    assert v[26,0,2,1,4].fluorescence_eV==90
    assert v[26,0,2,0,2].fluorescence_eV is None
    assert v[1,0,1,0,1].fluorescence_eV==0
    i=l.stage_index(26,0);nodes=np.sqrt(g.edges_eV[:-1]*g.edges_eV[1:]);ref=np.zeros_like(nodes)
    for n,ell,x in d._partial[26,0]:
        xx=nodes/x[2];s=x[3]*1e-18*((xx-1)**2+x[6]**2)*xx**(.5*x[5]-5.5-ell)*(1+np.sqrt(xx/x[4]))**(-x[5]);s[nodes<x[0]]=0
        if (n,ell)==(1,0):ref+=s*3500
        if (n,ell)==(2,1):ref+=s*(50/3+90*2/3)
    np.testing.assert_allclose(kernels.known_fluorescence_eV_cm2[i],ref,rtol=3e-14,atol=0)
    assert np.all(kernels.incomplete_sigma_cm2<=kernels.branches.base.sigma_cm2*(1+2e-14))
    assert set(k for k,r in v.items() if r.missing_auger)==set(kernels.branches.missing_shells)


def test_signed_remainder_not_clipped(inputs,kernels):
    # Large synthetic ionization energies can make the remainder negative.
    assert np.any(kernels.remaining_eV_cm2<0)
    np.testing.assert_array_equal(kernels.remaining_eV_cm2,kernels.binding_eV_cm2-kernels.ionic_potential_eV_cm2-kernels.known_fluorescence_eV_cm2)
    assert kernels.vacancies[26,0,2,0,2].remaining_eV is None


def state_field(kernels,moment=True):
    l=kernels.layout;g=kernels.grid;f=np.zeros((3,l.nstages));f[:,l.offsets[:-1]]=1.;f[2]=0.;f[2,np.array(l.offsets[1:])-1]=1.
    state=rt.PlasmaState(l,[1e4]*3,[100.]*3,[1.,3e-5],f)
    phi=np.ones((3,len(g.edges_eV)-1))*1e9;phi[1]=0.;e=np.sqrt(g.edges_eV[:-1]*g.edges_eV[1:]);field=rt.RadiationField(g.edges_eV,phi,phi*e*EV_ERG if moment else None)
    return state,field


@pytest.mark.parametrize('moment',[False,True])
def test_volume_contraction(kernels,moment):
    state,field=state_field(kernels,moment);r=kernels.volume_rates(state,field)
    den=state.hydrogen_density_cm3[:,None]*state.abundance_per_H.repeat(np.diff(state.layout.offsets))*state.fractions
    for name,k in [('binding_power',kernels.binding_eV_cm2),('ionic_potential_power',kernels.ionic_potential_eV_cm2),('known_fluorescence_power',kernels.known_fluorescence_eV_cm2)]:
        ref=np.sum(den*(field.photon_intensity_cm2_s@k.T),axis=1)*EV_ERG
        np.testing.assert_allclose(getattr(r,name),ref,rtol=3e-14,atol=0)
    for name in r.__dataclass_fields__:assert np.all(getattr(r,name)[1:]==0)
    np.testing.assert_allclose(r.absorbed_power,r.primary_power+r.binding_power,rtol=0,atol=0)


def test_grid_guard_and_immutability(kernels):
    state,field=state_field(kernels)
    with pytest.raises(ValueError):kernels.volume_rates(state,rt.RadiationField([1,2],[[1],[1],[1]]))
    with pytest.raises(ValueError):kernels.known_fluorescence_eV_cm2[0,0]=1
    with pytest.raises(TypeError):kernels.vacancies[1,0,1,0,1]=None
