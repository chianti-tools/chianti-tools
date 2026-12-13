"""Mean Auger-energy choices do not imply physical electron spectra."""
from dataclasses import replace
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.auger_energy import _choice
from test_m12_4i3 import inputs,kernels,state_field

@pytest.mark.parametrize('mode,expected',[('tabulated',40.),('km93_corrected',30.),('energy_balance',60.)])
def test_prescriptions(mode,expected):
    v=rt.VacancyEnergy(1.,100.,20.,20.,False)
    r=rt.AugerRecord(6,0,1,100.,40.,100)
    c=_choice(v,r,[0,1],6,mode)
    assert c.accepted_eV==expected
    assert c.residual_eV==60-expected
    assert c.mean_electrons==1

@pytest.mark.parametrize('v,r,p,mode,reason',[
    (rt.VacancyEnergy(1,100,20,None,False),rt.AugerRecord(6,0,1,100,40,0),[0,1],'tabulated','incomplete'),
    (rt.VacancyEnergy(1,100,20,20,False),rt.AugerRecord(6,0,1,100,4,100),[0,1],'km93_corrected','negative_candidate'),
    (rt.VacancyEnergy(1,100,20,20,False),rt.AugerRecord(6,0,1,100,70,0),[0,1],'tabulated','over_budget'),
    (rt.VacancyEnergy(1,100,20,20,False),rt.AugerRecord(6,0,1,100,40,0),[1,0],'energy_balance','no_auger_electrons'),
    (rt.VacancyEnergy(1,100,80,40,False),rt.AugerRecord(6,0,1,100,40,0),[0,1],'energy_balance','negative_candidate'),
])
def test_rejections(v,r,p,mode,reason):
    c=_choice(v,r,p,6,mode)
    assert c.reason==reason and c.accepted_eV is None

def test_one_electron():
    c=_choice(rt.VacancyEnergy(1,100,90,0,False),None,None,1,'energy_balance')
    assert c.accepted_eV==0 and c.mean_electrons==0 and c.residual_eV==10

@pytest.mark.parametrize('mode',['tabulated','km93_corrected','energy_balance'])
def test_kernels(inputs,kernels,mode):
    d,a,*_=inputs
    with pytest.raises(ValueError,match='rejected'):rt.AugerEnergyKernels.prepare(d,a,kernels,prescription=mode)
    k=rt.AugerEnergyKernels.prepare(d,a,kernels,prescription=mode,invalid='partial')
    assert k.relaxation is kernels
    assert np.all(k.auger_eV_cm2>=0)
    assert np.all(k.rejected_sigma_cm2<=kernels.branches.base.sigma_cm2*(1+2e-14))
    state,field=state_field(kernels);r=k.volume_rates(state,field)
    den=state.hydrogen_density_cm3[:,None]*state.abundance_per_H.repeat(np.diff(state.layout.offsets))*state.fractions
    ref=np.sum(den*(field.photon_intensity_cm2_s@k.auger_eV_cm2.T),axis=1)*1.602176634e-12
    np.testing.assert_allclose(r.auger_power,ref,rtol=3e-14)
    assert np.all(r.auger_power[1:]==0)
    np.testing.assert_array_equal(r.remaining_power,r.relaxation.remaining_power-r.auger_power)
    with pytest.raises(TypeError):k.choices[1]=None
    with pytest.raises(ValueError):k.auger_eV_cm2[0,0]=1
