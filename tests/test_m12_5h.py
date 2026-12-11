"""Cold numerical diagnostics, manufactured atoms and actual continuum data."""
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.thermal_losses import _K,_EV,FF_CONSTANT
from chianti_tools.rt.cold_cooling import scups_domain_counts
from test_m12_5f import raw_hydrogen, atom
from test_m12_5g import CONT


def test_cold_scope_and_warm_default(tmp_path):
    raw_hydrogen(tmp_path);p=tmp_path/'h/h_2/h_2.rrparams'
    with pytest.raises(ValueError):rt.rr_kinetic_moment(p,1,1,[100])
    t=np.array([100.,300.,1e4]);r,m=rt.rr_kinetic_moment(p,1,1,t,temperature_scope='cold_diagnostic')
    np.testing.assert_allclose(r,1e-12*(t/1e4)**(-.7),rtol=1e-14);np.testing.assert_allclose(m,.8*_K*t*r,rtol=1e-14)
    a,b=rt.rr_kinetic_moment(p,1,1,[1e4]);assert a[0]==r[-1] and b[0]==m[-1]
    for T in [99,1e9]:
        with pytest.raises(ValueError):rt.rr_kinetic_moment(p,1,1,[T],temperature_scope='cold_diagnostic')


def test_cold_dr(tmp_path):
    p=tmp_path/'dr';p.write_text('1\n2 2 200 10000\n2 2 1e-3 3e-3\n-1\n');t=np.array([100.,300.,1e4]);a,b=rt.dr_kinetic_moment(p,2,1,t,temperature_scope='cold_diagnostic');r=np.exp(-np.array([200.,10000.])/t[:,None])*[1e-3,3e-3]/t[:,None]**1.5;np.testing.assert_allclose(a,r.sum(1),rtol=1e-14);np.testing.assert_allclose(b,_K*(r*[200,10000]).sum(1),rtol=1e-14)


def test_cold_nodes_and_boundary(tmp_path):
    raw_hydrogen(tmp_path);l=rt.IonLayout((1,));p=rt.ColdAtomicCooling(tmp_path);t=np.array(rt.COLD_NODES);c=p.prepare_nodes(l,t)
    assert np.array_equal(c.coefficients[-1],p.warm_table.coefficients[0]);assert p.boundary_error<1e-10;assert not c.missing_cel.any();assert c.missing_cel.dtype==bool
    assert c.coefficients[0,0,0]==0 and c.coefficients[-1,0,0]>0
    with pytest.raises(ValueError):c.evaluate([150.])
    with pytest.raises(ValueError):c.evaluate([10001.])
    assert not c.coefficients.flags.writeable


def test_cold_actual_continuum():
    c=rt.ChiantiContinuumLosses(CONT);l=rt.IonLayout((1,26));t=np.array([100.,300.,1e4]);g,m=c.gaunt_factor(l,t,outside='clip',temperature_scope='cold_diagnostic');q=np.concatenate([np.arange(z+1) for z in l.atomic_numbers]);x=np.log10(13.605693122994*_EV*q[q>0]**2/(_K*t[:,None]));assert np.array_equal(m[:,q>0],(x<-4)|(x>4));assert m.any();assert (g>0).all()
    with pytest.raises(ValueError):c.gaunt_factor(l,t,temperature_scope='cold_diagnostic')
    with pytest.raises(ValueError):c.mao_factor(26,26,[100.],temperature_scope='cold_diagnostic')
    assert c.mao_factor(1,1,[100.],temperature_scope='cold_diagnostic')[0]>0
    assert np.array_equal(g[-1:],c.gaunt_factor(l,[1e4],outside='clip')[0])


def test_cold_ledger(tmp_path):
    raw_hydrogen(tmp_path);l=rt.IonLayout((1,));p=rt.ColdAtomicCooling(tmp_path);nodes=p.prepare_nodes(l,[100.,1e4]);c=rt.ChiantiContinuumLosses(CONT);rec=rt.RecombinationThermalLosses(tmp_path);s=rt.PlasmaState(l,[100.,100.],[100.,0.],[1.],[[.5,.5],[.5,.5]])
    v=rt.cold_thermal_losses(s,nodes,rec,c);r=v.rates;assert v.fit_validity_unverified.all() and v.mao_used[:,1].all();assert r.electron_cooling[1]==0
    np.testing.assert_allclose(r.electron_cooling,r.baseline.total_power+r.ion_rr_power.sum(1)+r.ion_dr_power.sum(1)+r.ion_free_free_power.sum(1))
    assert r.cx is None and r.signed_partial_cooling is None
    warm=rt.PlasmaState(l,[1e4],[100.],[1.],[[.5,.5]]);a=rt.cold_thermal_losses(warm,nodes,rec,c);b=rec.evaluate(l,[1e4]);b,_=c.apply_mao(b);g,_=c.gaunt_factor(l,[1e4]);old=rt.modern_thermal_losses(warm,p.warm_table,b,gaunt_factor=g);assert np.array_equal(a.rates.electron_cooling,old.electron_cooling)
    with pytest.raises(ValueError):rt.cold_thermal_losses(rt.PlasmaState(l,[100.,1e4],[100.,100.],[1.],[[.5,.5]]*2),nodes,rec,c)


def test_cold_masks_and_missing():
    l=rt.IonLayout((1,));a=np.zeros((2,2,3));a[1,0,0]=1e-20;m=np.array([[True,False],[False,False]]);c=rt.ColdCoolingNodes(l,[100.,1e4],a,m,np.zeros_like(m),np.zeros_like(m,int),{(100.,1,0):'test'},{});s=rt.PlasmaState(l,[100.,1e4],[100.,100.],[1.],[[.5,.5]]*2);r=c.volume_rates(s);assert np.array_equal(r.missing_cel,m);assert r.line_power[0]==0 and r.line_power[1]>0


def test_cold_scups_domain():
    from dataclasses import replace
    m=atom();m.rows=[replace(m.rows[0],scaled_x=np.array([.1,.5,1.]))];assert scups_domain_counts(m,[100.,1e4]).tolist()==[1,0]


def test_cold_cx_unresolved():
    class CX:
        sha256='test'
        def evaluate(self,l,t,**kw):return ((2,1,1,0),),np.array([[2e-9]]),np.ones((1,1),bool)
    class IP:
        sha256='test'
        def energy_eV(self,z,q,u):return {1:13.6,2:24.6}[z]
    s=rt.PlasmaState(rt.IonLayout((1,2)),[100.],[100.],[1,.1],[[.5,.5,.5,.5,0]])
    v=rt.charge_exchange_energy_rates(s,CX(),IP(),temperature_scope='cold_diagnostic');assert v.signed_thermal_cooling is None and v.potential_power[0,0]<0
    with pytest.raises(ValueError):rt.charge_exchange_energy_rates(s,CX(),IP())


def test_cold_partial_strict_guard(tmp_path):
    raw_hydrogen(tmp_path);l=rt.IonLayout((1,));a=np.zeros((1,2,3));m=np.array([[True,False]]);c=rt.ColdCoolingNodes(l,[100.],a,m,np.zeros_like(m),np.zeros_like(m,int),{(100.,1,0):'missing'},{});s=rt.PlasmaState(l,[100.],[100.],[1.],[[.5,.5]])
    with pytest.raises(ValueError,match='partial cold CEL'):rt.cold_thermal_losses(s,c,rt.RecombinationThermalLosses(tmp_path),rt.ChiantiContinuumLosses(CONT))
    v=rt.cold_thermal_losses(s,c,rt.RecombinationThermalLosses(tmp_path),rt.ChiantiContinuumLosses(CONT),missing='partial');assert v.rates.baseline.missing_cel[0,0] and v.rates.electron_cooling[0]>0
    a[0,1,0]=1e-20
    with pytest.raises(ValueError,match='bare CEL'):rt.ColdCoolingNodes(l,[100.],a,m,np.zeros_like(m),np.zeros_like(m,int),{}, {})


def test_cold_manufactured_metastable(tmp_path):
    # Two radiative sinks and a fine-structure excitation with an analytical
    # low-density collision ratio. The 1e4 K warm limit is recovered exactly.
    from chianti_tools import io
    from chianti_tools.rt.chianti_cooling import _Ion,_CM_EV,_RYD,_EA_CONST
    levels=[io.Level(i,'','',1,'S',0.,2.,e,e,e) for i,e in [(1,0.),(2,40.),(3,80.)]]
    cols=[io.CollisionTransition(i,j,(levels[j-1].energy-levels[i-1].energy)*_CM_EV/_RYD,0.,0.,2,1.,np.array([0.,.5,1.]),np.ones(3),'scups') for i,j in [(1,2),(1,3),(2,3)]]
    m=_Ion(levels,[io.RadiativeTransition(1,3,0.,0.,1.),io.RadiativeTransition(2,3,0.,0.,1.)],cols);meta=rt.MetastableCoolingModel(m)
    for T in (100.,300.,1e4):
        u,d=m.coefficients([T]);u=u[0];d=d[0];k01=u[0]+.5*u[1];k10=d[0]+.5*u[2];p1=k01/(k01+k10);v,coll,p=meta.evaluate(T);expected=((1-p1)*u[1]+p1*u[2])*60*_CM_EV*_EV
        np.testing.assert_allclose(p,[1-p1,p1,0.],rtol=1e-13,atol=1e-16);np.testing.assert_allclose(v,expected,rtol=1e-13);np.testing.assert_allclose(coll,v,rtol=1e-13)


def test_cold_recombination_nodewise_invalid(tmp_path):
    raw_hydrogen(tmp_path);p=tmp_path/'h/h_2/h_2.rrparams';p.write_text('3\n1 2 1e-12 1.6\n-1\n');l=rt.IonLayout((1,));rec=rt.RecombinationThermalLosses(tmp_path)
    v=rec.evaluate(l,[100.],missing='partial',temperature_scope='cold_diagnostic');assert v.missing_moment[1,0] and v.rr_loss[0,1]==0 and v.rr_rate[0,1]>0
    with pytest.raises(ValueError):rec.evaluate(l,[100.],temperature_scope='cold_diagnostic')
