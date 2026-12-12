"""Manufactured radial policy and ledger tests (no actual CHIANTI required)."""
from dataclasses import replace
from types import MappingProxyType
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.superwind_audit import (KB,MP,V_UNIT,Z_PRIORITY,SYMBOLS,reconstruct_eos)
from test_m12_5i3 import historical,synthetic_snapshot,populations


@pytest.fixture
def radial(historical,tmp_path):
    def build(t,*,nei=True,neutral=False,disabled=False):
        t=np.asarray(t,float);n=len(t);raw,c=synthetic_snapshot(historical,t,nei=nei,heated=False,rt_on=False)
        c['mesh'].update(nx1=str(n),nx2='1',nx3='1',x1min='1',x1max=str(n+1));c['hydro']={'gamma':str(5/3)};c['atomic_tables']={'abund_base':'ism'}
        if disabled:c['cooling']['enable_cooling']='none'
        raw.update(time=.1,cycles=4,solid_angle_hdf5=np.cos(1.)-np.cos(2.));p,u=raw['prim'],raw['uov'];p.update(vel1=np.ones(n),vel2=np.zeros(n),vel3=np.zeros(n))
        f=populations(n,stripped=not neutral)
        if not neutral:
            # Mix neutral and stripped states so all six synthetic thermal
            # contributions can be tested independently.
            for z,i in zip(Z_PRIORITY,rt.IonLayout(Z_PRIORITY).offsets):f[:,i]=.25;f[:,i+z]=.75
        i=1;j=0
        for z,sym in zip(Z_PRIORITY,SYMBOLS):
            for q in range(z+1):u[f'f_{sym}{q}'+('p' if q else '')]=f[:,j+q];p[f'r{i+z-q}']=f[:,j+q]
            i+=z+1;j+=z+1
        e=reconstruct_eos(p['rho'],p['press'],f,historical.a,nei=nei);p['press']=p['rho']*KB*t/(e['mu']*MP*V_UNIT**2)
        u.update(mu_local=e['mu'],ne_local=e['ne']);s=rt.reconstruct_superwind_state(raw,c,historical.a)
        # Supply consistent historical diagnostics, including a chosen active
        # branch in the floor band, to the immutable reconstructed state.
        diag=dict(s.diagnostics);diag['cooling_rate']=np.where(s.masks['floor_ambiguous'],1e-30,0.) if not disabled else np.zeros(n)
        s=replace(s,diagnostics=MappingProxyType(diag),masks=MappingProxyType(dict(s.masks,stored_cooling_active=diag['cooling_rate']>0)))
        h=rt.historical_radial_cooling(s,historical,c);diag['cooling_rate']=h['historical_cooling'];diag['cooling_lambda']=h['historical_lambda'];s=replace(s,diagnostics=MappingProxyType(diag),masks=MappingProxyType(dict(s.masks,stored_cooling_active=diag['cooling_rate']>0)))
        return s,rt.GnatFerlandCooling(tmp_path/'cooling'),historical,c
    return build


def fake_modern(layout):
    # Manufactured coefficients; never a substitute for actual CHIANTI data.
    n=layout.nstages;g=np.ones((2,n,3))*1e-24;g[:,np.array(layout.offsets[1:])-1,:]=0
    b=rt.ChiantiCoolingTable(layout,[1e4,1e8],g)
    class Rec:
        calls=[]
        def evaluate(self,l,t,**kw):
            self.calls.append(np.array(t));x=np.full((len(t),n),1e-24);x[:,np.array(l.offsets[:-1])]=0
            return rt.RecombinationThermalCoefficients(l,np.asarray(t),x,x,2*x,3*x,np.zeros(n,bool),np.zeros((n,2),bool),{}, {})
    class Cont:
        source_sha256={}
        def apply_mao(self,r,**kw):return r,np.zeros(r.rr_loss.shape,bool)
        def gaunt_factor(self,l,t,**kw):return np.ones((len(t),n)),np.zeros((len(t),n),bool)
    return b,Rec(),Cont()


def test_temperature_policies(radial):
    s,*_=radial([9999.999,10000.001,11000.,8000.,2e8]);t=s.plasma_state.temperature_K.copy()
    m,x=rt.radial_temperature_selection(s,'strict_warm');np.testing.assert_array_equal(m,[0,1,1,0,0]);np.testing.assert_array_equal(x[m],t[m]);assert np.isnan(x[~m]).all()
    m,x=rt.radial_temperature_selection(s,'floor_boundary');np.testing.assert_array_equal(m,[1,1,1,0,0]);np.testing.assert_array_equal(x[:2],1e4);assert x[2]==t[2];np.testing.assert_array_equal(s.plasma_state.temperature_K,t)
    with pytest.raises(ValueError):rt.radial_temperature_selection(s,'clip')


def test_floor_not_general_cold_interpolation(radial):
    s,*_=radial([9999.,9999.98,9999.999]);m,_=rt.radial_temperature_selection(s,'floor_boundary');np.testing.assert_array_equal(m,[0,0,1])


def test_integral_and_cumulative():
    c,p=rt.integrate_radial_power([1.,np.nan,3.],[2.,7.,5.],np.array([True,False,True]));np.testing.assert_array_equal(c,[2.,2.,17.]);assert p==17.
    c,p=rt.integrate_radial_power([[1.,2.],[np.nan,np.nan],[3.,4.]],[2.,7.,5.],np.array([True,False,True]));np.testing.assert_array_equal(p,[17.,24.]);np.testing.assert_array_equal(c[-1],p)


@pytest.mark.parametrize('p,v,m',[([1.,0.],[1.,1.],[True,False]),([np.nan,1.],[1.,1.],[True,True]),([1.,1.],[1.,0.],[True,True]),([-1.,1.],[1.,1.],[True,True]),([1.,1.],[1.,1.],[1,1])])
def test_invalid_integral(p,v,m):
    with pytest.raises(ValueError):rt.integrate_radial_power(p,v,m)


def test_gf_policies_and_coverage(radial):
    s,g,h,c=radial([9999.999,10000.001,11000.,8000.,2e8]);out=rt.compare_superwind_cooling(s,g,h,c);a=out['policies']['strict_warm'];b=out['policies']['floor_boundary']
    assert a['coverage']['cells']==2 and b['coverage']['cells']==3 and not b['coverage']['complete'];assert b['boundary_substituted'].sum()==2
    assert np.isnan(a['power']['gf_same'][~a['evaluated']]).all();assert 'modern_total' not in a['power']
    assert b['integrated']['gf_same']>a['integrated']['gf_same'];assert b['integrated']['gf_same_plus_published_extra']>=b['integrated']['gf_same']
    assert max(b['checks'].values())<1e-12
    assert b['coverage']['mass_fraction']==pytest.approx((s.volume_cm3*s.density_g_cm3)[b['evaluated']].sum()/(s.volume_cm3@s.density_g_cm3),rel=1e-14)
    np.testing.assert_allclose(b['integrated']['gf_ion'].sum(),b['integrated']['gf_same'],rtol=1e-14)


def test_zero_electron_not_undefined_coefficient(radial):
    s,g,h,c=radial([1e4,1.1e4],neutral=True);d=rt.compare_superwind_cooling(s,g,h,c)['policies']['floor_boundary'];assert np.all(d['coefficient']['gf_same']>0);assert np.all(d['power']['gf_same']==0)


def test_historical_disabled_control(radial):
    s,g,h,c=radial([1e4,1.1e4],nei=False,disabled=True);o=rt.compare_superwind_cooling(s,g,h,c);assert not o['historical']['historical_cooling'].any();assert o['policies']['floor_boundary']['integrated']['gf_same']>0


def test_historical_nei_printed_and_cutoff(radial):
    s,g,h,c=radial([9999.,9999.999,11000.]);o=rt.historical_radial_cooling(s,h,c);np.testing.assert_array_equal(o['historical_active'],[0,1,1]);np.testing.assert_array_equal(o['historical_cooling'],o['historical_printed_cooling']);assert o['historical_cooling'][1]>0


def test_historical_cie_printed_and_fixed_density(radial):
    s,g,h,c=radial([11000.,11500.],nei=False);d=rt.historical_radial_cooling(s,h,c);assert np.any(d['historical_cooling']!=d['historical_printed_cooling']);np.testing.assert_allclose(d['historical_cooling'],h.cie(s.plasma_state.temperature_K)*s.ne_historical_cm3*s.plasma_state.hydrogen_density_cm3,rtol=1e-14)


def test_modern_actual_path_manufactured(radial):
    s,g,h,c=radial([9999.999,10000.001,11000.,8000.]);modern=fake_modern(s.plasma_state.layout);o=rt.compare_superwind_cooling(s,g,h,c,modern=modern);assert len(modern[1].calls)==1;np.testing.assert_allclose(modern[1].calls[0],[1e4,10000.001,11000.],rtol=1e-14)
    for d in o['policies'].values():
        m=d['evaluated'];assert np.isnan(d['power']['modern_ion'][~m]).all();assert np.all(d['power']['modern_process'][m]>0);np.testing.assert_allclose(d['power']['modern_process'][m].sum(1),d['power']['modern_total'][m],rtol=1e-14);assert max(d['checks'].values())<1e-12;np.testing.assert_allclose(d['integrated']['modern_ion'].sum(),d['integrated']['modern_total'],rtol=1e-14);assert d['atomic_masks']['mao_used'].shape==(len(m),112)


def test_empty_evaluation(radial):
    s,g,h,c=radial([9000.,9500.]);modern=fake_modern(s.plasma_state.layout);o=rt.compare_superwind_cooling(s,g,h,c,modern=modern);assert not modern[1].calls
    for d in o['policies'].values():assert d['coverage']['cells']==0 and not d['coverage']['complete'] and np.isnan(d['power']['modern_total']).all() and d['integrated']['modern_total']==0


def test_irradiated_state_preserves_stored_heating(radial):
    s,g,h,c=radial([1.1e4,1.15e4]);s=replace(s,diagnostics=MappingProxyType(dict(s.diagnostics,photoheating_rate=np.array([1e-20,2e-20]))));d=rt.compare_superwind_cooling(s,g,h,c)['policies']['floor_boundary'];np.testing.assert_array_equal(d['power']['stored_heating'],s.diagnostics['photoheating_rate']);assert d['integrated']['stored_heating']==pytest.approx(s.volume_cm3@s.diagnostics['photoheating_rate'],rel=1e-14)
