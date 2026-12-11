"""M12.5g thermal moment tests (manufactured atomic fits)."""
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.thermal_losses import _K, _EV, FF_CONSTANT
from test_m12_5f import raw_hydrogen

@pytest.mark.parametrize('kind',[1,2,3])
def test_rr_derivative(tmp_path,kind):
    p=tmp_path/'rr';row={1:'1 2 0 1e-10 .6 100 1e6',2:'1 2 0 1e-10 .6 100 1e6 .2 2e5',3:'1 2 1e-12 .7'}[kind];p.write_text(f'{kind}\n{row}\n-1\n')
    t=np.geomspace(2e4,5e7,11);r,m=rt.rr_kinetic_moment(p,1,1,t);h=1e-4
    from chianti_tools.rt.electron_rates import _rr
    # Independent five-point derivative of T^1.5 alpha.
    f=lambda x:np.exp(1.5*x)*_rr(p,1,1,t*np.exp(x))
    expected=_K*t*(f(-2*h)-8*f(-h)+8*f(h)-f(2*h))/(12*h)
    np.testing.assert_allclose(m,expected,rtol=2e-9);assert np.all(m>0)
    if kind==3:np.testing.assert_allclose(m,.8*_K*t*r,rtol=1e-14)

@pytest.mark.parametrize('kind',[1,2])
def test_dr_moment(tmp_path,kind):
    p=tmp_path/'dr';p.write_text('1\n2 2 1e4 2e4\n2 2 1e-3 3e-3\n-1\n' if kind==1 else '2\n2 2 1e-3 3 1e4 1e4\n-1\n');t=np.geomspace(1e4,1e8,17);r,m=rt.dr_kinetic_moment(p,2,1,t)
    x=1e-3*np.exp(-1e4/t)/t**1.5;y=3e-3*np.exp(-2e4/t)/t**1.5
    np.testing.assert_allclose(r,x+y,rtol=1e-14);np.testing.assert_allclose(m,_K*(1e4*x+2e4*y),rtol=1e-14)


def test_rr_maxwellian_integral(tmp_path):
    from scipy.integrate import quad
    p=tmp_path/'rr';p.write_text('3\n1 2 1e-12 .7\n-1\n');r,m=rt.rr_kinetic_moment(p,1,1,[1e4]);# alpha proportional to T^-0.7 => kernel E^-0.2
    mean=quad(lambda x:x**.8*np.exp(-x),0,np.inf)[0]/quad(lambda x:x**(-.2)*np.exp(-x),0,np.inf)[0]
    np.testing.assert_allclose(m/r,mean*_K*1e4,rtol=1e-9)


def test_free_free():
    l=rt.IonLayout((1,2));a=rt.free_free_coefficients(l,[1e4,1e6],gaunt_factor=1.2);np.testing.assert_allclose(a,FF_CONSTANT*np.sqrt([[1e4],[1e6]])*1.2*np.array([0,1,0,1,4]));
    with pytest.raises(ValueError):rt.free_free_coefficients(l,[1e4],gaunt_factor=0)
    with pytest.raises(ValueError):rt.free_free_coefficients(l,[100],gaunt_factor=1)


def test_hydrogen_contraction(tmp_path):
    raw_hydrogen(tmp_path);l=rt.IonLayout((1,));t=[1e4,1e6];b=rt.ChiantiCooling(tmp_path).prepare_table(l,t);p=rt.RecombinationThermalLosses(tmp_path);rec=p.evaluate(l,t);s=rt.PlasmaState(l,t,[100,0],[1],[[.5,.5],[0,1]]);v=rt.modern_thermal_losses(s,b,rec,gaunt_factor=1.2)
    np.testing.assert_allclose(v.ion_rr_power[:,1],[2500*.8*_K*1e4*1e-12,0]);assert not np.any(v.ion_dr_power);assert v.signed_partial_cooling is None;assert v.electron_cooling[1]==0;assert len(rec.source_sha256)==2
    np.testing.assert_allclose(v.electron_cooling,v.baseline.total_power+v.ion_rr_power.sum(1)+v.ion_free_free_power.sum(1));assert rec.rr_loss[0,0]==0
    with pytest.raises(ValueError):rt.modern_thermal_losses(rt.PlasmaState(l,[2e4,1e6],[100,0],[1],[[.5,.5],[0,1]]),b,rec,gaunt_factor=1)


def test_tr_policy(tmp_path):
    raw_hydrogen(tmp_path);l=rt.IonLayout((1,));p=tmp_path/'h/h_2/h_2.trparams';p.write_text('2\n1e4 1e-12\n1e6 1e-13\n-1\n');r=rt.RecombinationThermalLosses(tmp_path)
    with pytest.raises(ValueError):r.evaluate(l,[1e4,1e6])
    a=r.evaluate(l,[1e4,1e6],missing='partial');assert a.total_override[1] and a.missing_moment[1,0] and not np.any(a.rr_loss)
    b=r.evaluate(l,[1e4,1e6],total_policy='rr_dr_diagnostic');assert b.total_override[1] and np.all(b.rr_loss[:,1]>0)


def test_signed_cx():
    class CX:
        sha256='synthetic';
        def evaluate(self,l,t,**kw):return ((2,1,1,0),(1,1,2,0)),np.array([[2e-9,1e-9]]),np.ones((1,2),bool)
    class IP:
        sha256='synthetic';
        def energy_eV(self,z,q,u):return {1:13.6,2:24.6}[z]
    s=rt.PlasmaState(rt.IonLayout((1,2)),[1e4],[100],[1,.1],[[.5,.5,.5,.5,0]])
    a=rt.charge_exchange_energy_rates(s,CX(),IP());b=rt.charge_exchange_energy_rates(s,CX(),IP(),thermal_model='ground_state_kinetic');np.testing.assert_allclose(a.ground_defect_eV,[-11,11]);np.testing.assert_allclose(a.event_rate,[[5e-7,2.5e-7]]);assert a.signed_thermal_cooling is None;np.testing.assert_allclose(b.signed_thermal_cooling,b.event_rate*b.ground_defect_eV*_EV)


def test_missing_negative_rr(tmp_path):
    raw_hydrogen(tmp_path);l=rt.IonLayout((1,));p=tmp_path/'h/h_2/h_2.rrparams';p.write_text('3\n1 2 1e-12 1.6\n-1\n');r=rt.RecombinationThermalLosses(tmp_path)
    with pytest.raises(ValueError):r.evaluate(l,[1e4])
    a=r.evaluate(l,[1e4],missing='partial');assert a.missing_moment[1,0] and a.rr_loss[0,1]==0

from pathlib import Path
CONT=Path(__file__).resolve().parents[1]/'qualification/private/m12_5/m12_5g/continuum_reference/chianti'

def test_actual_continuum():
    from scipy.interpolate import splrep,splev
    p=rt.ChiantiContinuumLosses(CONT);l=rt.IonLayout((1,2,6,7,8,10,12,14,16,26));t=np.geomspace(1e4,1e8,31)
    assert len(p.mao_records)==255 and sum((z,q) in p.mao_records for z in l.atomic_numbers for q in range(1,z+1))==74
    g,mask=p.gaunt_factor(l,t,outside="clip");assert mask.any();q=np.concatenate([np.arange(z+1) for z in l.atomic_numbers]);x=np.log10(13.605693122994*_EV*q[q>0]**2/(_K*t[:,None]));np.testing.assert_allclose(g[:,q>0],splev(np.clip(x,-4,4).ravel(),splrep(p.nodes,p.factors)).reshape(x.shape),rtol=1e-13)
    np.testing.assert_allclose(p.mao_factor(1,1,[1e4,1e6]),[.78052272,.39610495],rtol=1e-7)

@pytest.mark.parametrize('method',['itoh_nonrel','itoh_rel'])
def test_actual_itoh(method):
    p=rt.ChiantiContinuumLosses(CONT);l=rt.IonLayout((1,26));t=np.array([1e6,1e7]);g,mask=p.gaunt_factor(l,t,method=method,outside='clip');assert np.all(g>0)
    for i,T in enumerate(t):
        q=26;j=l.stage_index(26,q)
        if method=='itoh_nonrel':
            x=(np.clip(np.log10(13.605693122994*_EV*q*q/(_K*T)),-3,2)+.5)/2.5;expected=sum(a*x**k for k,a in enumerate(p.itoh_nonrel))
        else:
            x=(q-14.5)/13.5;y=(np.log10(T)-7.25)/1.25;expected=sum(p.itoh_rel[k,m]*x**k*y**m for k in range(11) for m in range(11))
        np.testing.assert_allclose(g[i,j],expected,rtol=1e-13)
    with pytest.raises(ValueError):p.gaunt_factor(l,[1e4],method=method)


def test_mao_replacement(tmp_path):
    raw_hydrogen(tmp_path);l=rt.IonLayout((1,));p=rt.ChiantiContinuumLosses(CONT);c=rt.RecombinationThermalLosses(tmp_path).evaluate(l,[1e4,1e8]);v,m=p.apply_mao(c);assert m[:,1].tolist()==[True,False];assert v.rr_loss[1,1]==c.rr_loss[1,1];np.testing.assert_allclose(v.rr_loss[0,1],_K*1e4*c.rr_rate[0,1]*p.mao_factor(1,1,[1e4])[0]);assert np.array_equal(v.dr_loss,c.dr_loss)
    with pytest.raises(ValueError):p.apply_mao(c,unavailable='raise')
