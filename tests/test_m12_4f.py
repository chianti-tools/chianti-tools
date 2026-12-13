"""M12.4f quadrature, numerical scope and bounded lookup tests."""
import numpy as np
import pytest
from scipy.integrate import quad
from chianti_tools import rt
from chianti_tools.rt import electron_rates as er


@pytest.mark.parametrize('temperature',[100.,1e4,1e6,1e8])
def test_split_quadrature_constant_shells(monkeypatch,temperature):
    """Analytical <sigma v> for two constant cross sections above thresholds."""
    s=er._NonnegativeDISpline(np.array([0.,.05,.5,1.]),np.array([0.,1.,2.,3.]))
    fits=[(2.,13.6,s),(3.,50.,s)]
    def cross(E, fits, **kwargs):
        return np.where(E>fits[0][1],1e-18,0.)
    monkeypatch.setattr(er,'_di_cross',cross)
    t=np.array([temperature]);kt=t*er._K_EV
    exact=np.sqrt(8*er._K*t/(np.pi*er._ME))*sum(
        1e-18*np.exp(-th/kt)*(1+th/kt) for _,th,_ in fits)
    val=er._split_di_rate(t,13.6,fits,z=2,n=2,sequence=False,order=24,negative='error')
    assert np.allclose(val,exact,rtol=2e-13,atol=1e-300)


@pytest.mark.parametrize('temperature',[1e4,1e6,1e8])
def test_split_quadrature_against_adaptive(temperature):
    t=np.array([temperature]);kt=t[0]*er._K_EV
    s=er._NonnegativeDISpline(np.array([0.,.05,.1,.2,.4,.6,.8,1.]),
                              np.array([0.,.6813,3.007,7.196,10.59,13.22,14.27,6.103]))
    th=23.338; scale=2.5; fits=[(scale,th,s)]
    def integrand(x):
        sigma=er._di_cross(np.array([th+kt*x]),fits,negative='error')[0]
        return (x+th/kt)*sigma*1e18*np.exp(-x)
    # Independent scipy adaptive integration, with exact transformed knots.
    breaks=(th*(1+np.exp(np.log(scale)/(1-s.x[s.x<1]))-scale)-th)/kt
    points=np.unique(breaks[(breaks>0)&(breaks<100)])
    integ=quad(integrand,0.,100.,points=points,epsabs=1e-12,epsrel=1e-11,limit=500)[0]
    exact=integ*1e-18*np.sqrt(8*er._K*t/(np.pi*er._ME))*np.exp(-th/kt)
    a=er._split_di_rate(t,th,fits,z=16,n=15,sequence=False,order=24,negative='error')
    b=er._split_di_rate(t,th,fits,z=16,n=15,sequence=False,order=48,negative='error',tail_xmax=100.)
    assert np.allclose(a,exact,rtol=2e-10,atol=0)
    assert np.allclose(a,b,rtol=2e-12,atol=0)


def test_scope_and_quadrature_guards(tmp_path):
    (tmp_path/'VERSION').write_text('11.0.2\n')
    (tmp_path/'ip').mkdir();(tmp_path/'ip/chianti.ip').write_text('1 1 109678.8\n-1\n')
    p=rt.ChiantiElectronRates(tmp_path); l=rt.IonLayout((1,))
    with pytest.raises(ValueError,match='nonrelativistic investigation window'):
        p.prepare_table(l,[100.,1e9],temperature_scope='nonrelativistic')
    with pytest.raises(ValueError,match='nonrelativistic investigation window'):
        p.prepare_table(l,[10.,1e4],temperature_scope='nonrelativistic')
    with pytest.raises(ValueError,match='invalid temperature scope'):
        p.prepare_table(l,[100.,1e8],temperature_scope='unknown')
    with pytest.raises(ValueError,match='split quadrature requires'):
        p.prepare_table(l,[100.,1e8],quadrature='split')
    with pytest.raises(ValueError,match='invalid DI quadrature'):
        p.prepare_table(l,[100.,1e8],quadrature='unknown')


def test_batched_balance_matches_one_call():
    l=rt.IonLayout((1,2));t=np.array([100.,1e4,1e8]);c=np.array([[1e-40,0,1e-20,1e-30,0],[1e-15,0,1e-10,1e-15,0],[1e-8,0,1e-9,1e-9,0]])
    r=np.tile([0,1e-12,0,1e-12,1e-12],(3,1));d=np.zeros_like(r);tr=np.zeros_like(r);tr[:,3]=[1e-10,1e-11,1e-13]
    tab=rt.ElectronRateTable(l,t,c,r,d,'synthetic',tr);q=np.geomspace(100,1e8,37)
    expected=tab.evaluate_balance(q);parts=list(tab.iter_balance(q,batch_size=8))
    assert [x[0] for x in parts]==[slice(0,8),slice(8,16),slice(16,24),slice(24,32),slice(32,37)]
    for i in [0,1]: assert np.array_equal(np.concatenate([p[i+1] for p in parts]),expected[i])
    with pytest.raises(ValueError,match='positive'): list(tab.iter_balance(q,batch_size=0))
    with pytest.raises(ValueError,match='outside'): list(tab.iter_balance([10.]))
    assert list(tab.iter_balance([]))==[]
