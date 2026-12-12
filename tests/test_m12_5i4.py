"""Prescribed spherical state reconstruction, independent of CHIANTI."""
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.superwind_audit import reconstruct_eos, PC, V_UNIT
from test_m12_5i3 import synthetic_snapshot, historical

@pytest.fixture
def case(historical):
    s,c=synthetic_snapshot(historical,[9999.999,2e4,2e8],nei=True,heated=False,rt_on=False)
    c['mesh'].update(nx1='3',nx2='1',nx3='1',x1min='1',x1max='4')
    c['hydro']={'gamma':str(5/3)};c['atomic_tables']={'abund_base':'ism'}
    s.update(time=.1,cycles=4,solid_angle_hdf5=np.cos(1.)-np.cos(2.))
    s['prim'].update(vel1=np.ones(3),vel2=np.zeros(3),vel3=np.zeros(3))
    return s,c,historical.a


def test_state_and_order(case):
    s=rt.reconstruct_superwind_state(*case); assert s.plasma_state.layout.nstages==112
    assert s.fraction_origin=='primitive_passive_scalars' and s.time_Myr==.1 and s.cycles==4
    assert np.all(s.plasma_state.fractions[:,0]==1)
    np.testing.assert_allclose(s.plasma_state.temperature_K,[9999.999,2e4,2e8],rtol=1e-14)


def test_masks_and_no_clipping(case):
    s=rt.reconstruct_superwind_state(*case)
    for name,mask in [('warm',[False,True,False]),('cold_range',[True,False,False]),('outside',[False,False,True]),('floor_ambiguous',[True,False,False])]:np.testing.assert_array_equal(s.masks[name],mask)
    assert not s.masks['cold_exact_node'].any()
    assert s.select(s.masks['cold_range']).temperature_K[0]<1e4


def test_density_conventions(case):
    raw,c,a=case;c['ionization']['ion_fraction_mode']='cie'
    f=np.column_stack([x for k,x in raw['uov'].items() if k.startswith('f_')]);e=reconstruct_eos(raw['prim']['rho'],raw['prim']['press'],f,a,nei=False)
    raw['uov'].update(mu_local=e['mu'],ne_local=e['ne'])
    s=rt.reconstruct_superwind_state(raw,c,a);assert s.fraction_origin=='archived_uov_cie'
    assert np.all(s.ne_historical_cm3>0) and np.all(s.ne_ionic_cm3==0)


def test_integrals(case):
    s=rt.reconstruct_superwind_state(*case);i=s.integrals();w=s.integrals(wedge=True)
    assert i['volume_cm3']==pytest.approx(4*np.pi/3*PC**3*(4**3-1),rel=1e-14)
    assert i['mass_g']==pytest.approx(s.density_g_cm3[0]*i['volume_cm3'],rel=1e-14)
    assert i['kinetic_energy_erg']==pytest.approx(.5*i['mass_g']*V_UNIT**2,rel=1e-14)
    for k in i: assert w[k]==pytest.approx(i[k]*s.solid_angle_input_sr/(4*np.pi),rel=1e-14)


def test_readonly(case):
    s=rt.reconstruct_superwind_state(*case)
    for a in [s.radius_pc,s.ne_ionic_cm3,s.masks['warm'],s.diagnostics['cooling_rate'],s.plasma_state.fractions]:
        with pytest.raises(ValueError):a.flat[0]=0

@pytest.mark.parametrize('kind',['gap','overlap','wrong_count','wrong_eos','wrong_fraction','wrong_mode','missing_rt'])
def test_rejections(case,kind):
    raw,c,a=case
    if kind=='gap':raw['lo'][1]+=.1
    if kind=='overlap':raw['lo'][1]-=.1
    if kind=='wrong_count':c['mesh']['nx1']='4'
    if kind=='wrong_eos':raw['uov']['mu_local']*=2
    if kind=='wrong_fraction':raw['prim']['r1']=np.ones(3)
    if kind=='wrong_mode':c['ionization']['ion_fraction_mode']='pie'
    if kind=='missing_rt':c['radiation_transfer']['enabled']='true'
    with pytest.raises(ValueError):rt.reconstruct_superwind_state(raw,c,a)


def test_empty_selection(case):
    s=rt.reconstruct_superwind_state(*case)
    with pytest.raises(ValueError):s.select(np.zeros(3,bool))
    with pytest.raises(ValueError):s.select([1,0,0])
