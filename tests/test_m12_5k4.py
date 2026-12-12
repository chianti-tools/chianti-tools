"""Manufactured NumPy evaluator tests; actual cached data in qualifier."""
import math
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt import cooling_evaluation as ce
from test_m12_5k2 import table, L


def state(t=(1e4,3e4,1e5,3e4), *, neutral=False, density=None):
    t=np.asarray(t,float); rng=np.random.default_rng(842)
    f=rng.random((len(t),L.nstages))
    for lo,hi in zip(L.offsets[:-1],L.offsets[1:]):
        f[:,lo:hi]/=f[:,lo:hi].sum(axis=1,keepdims=True)
        if neutral: f[:,lo:hi]=0; f[:,lo]=1
    a=np.array([1.,.1,.001,.002,.003,.004,.005,.006,.007,.008])
    return rt.PlasmaState(L,t,np.arange(len(t))+1. if density is None else density,a,f)


@pytest.mark.parametrize('method',['linear','log_linear','log_log'])
@pytest.mark.parametrize('chunk',[1,3,8192])
def test_scalar(method,chunk):
    nodes=table([1e4,1e5]); s=state()
    r=rt.evaluate_modern_cooling_table(nodes,s,method=method,chunk_size=chunk)
    for i,t in enumerate(s.temperature_K):
        c=rt.interpolate_modern_cooling_nodes(nodes,t,method=method)
        weights=[s.abundance_per_H[j]*s.fractions[i,k] for j,(lo,hi) in enumerate(zip(L.offsets[:-1],L.offsets[1:])) for k in range(lo,hi)]
        q=[q for z in L.atomic_numbers for q in range(z+1)]
        h=s.hydrogen_density_cm3[i]; ne=h*math.fsum(w*v for w,v in zip(weights,q))
        expected=[math.fsum(w*v for w,v in zip(weights,c.coefficients[0,:,k]))*h*ne for k in range(6)]
        np.testing.assert_allclose(r.process_cooling[i],expected,rtol=1e-12,atol=0)
        assert r.electron_density_cm3[i]==pytest.approx(ne,rel=1e-12,abs=0)
        assert r.total_cooling[i]==pytest.approx(math.fsum(expected),rel=1e-12,abs=0)
        assert np.array_equal(r.mao_used[i],c.mao_used[0])
        assert np.array_equal(r.gaunt_outside[i],c.gaunt_outside[0])


@pytest.mark.parametrize('chunk',[1,2,3,7,100])
def test_chunks(chunk):
    s=state(); a=table([1e4,1e5]); x=rt.evaluate_modern_cooling_table(a,s,chunk_size=chunk)
    y=rt.evaluate_modern_cooling_table(a,s,chunk_size=4)
    for k in ('total_cooling','process_cooling','electron_density_cm3','mao_used','gaunt_outside'):
        np.testing.assert_array_equal(getattr(x,k),getattr(y,k))


@pytest.mark.parametrize('kw',[{'chunk_size':0},{'chunk_size':-1},{'chunk_size':1.5},{'chunk_size':True},{'method':'bad'},{'return_dynamic_masks':1}])
def test_invalid_options(kw):
    with pytest.raises(ValueError):rt.evaluate_modern_cooling_table(table([1e4,1e5]),state(),**kw)


@pytest.mark.parametrize('t',[9999.,100001.])
def test_no_extrapolation(t):
    with pytest.raises(ValueError):rt.evaluate_modern_cooling_table(table([1e4,1e5]),state([t]))


def test_zero_density():
    r=rt.evaluate_modern_cooling_table(table([1e4,1e5]),state(density=np.zeros(4)))
    assert not r.total_cooling.any() and not r.process_cooling.any() and not r.electron_density_cm3.any()


def test_neutral():
    r=rt.evaluate_modern_cooling_table(table([1e4,1e5]),state(neutral=True))
    assert not r.total_cooling.any() and not r.electron_density_cm3.any()


def test_mask_omission_and_ownership():
    a=table([1e4,1e5]);s=state();r=rt.evaluate_modern_cooling_table(a,s,return_dynamic_masks=False)
    assert r.mao_used is None and r.gaunt_outside is None
    assert r.source_sha256==a.source_sha256 and r.processes==a.processes
    for k in ('total_cooling','process_cooling','electron_density_cm3','missing_cel','partial_cel','missing_moment','total_override'):
        assert not getattr(r,k).flags.writeable
    np.testing.assert_array_equal(r.process_cooling,rt.evaluate_modern_cooling_table(a,s).process_cooling)


def test_bounded_interpolator(monkeypatch):
    calls=[]; original=ce.interpolate_modern_cooling_nodes
    def wrapped(nodes,t,**kw):
        calls.append(len(t));return original(nodes,t,**kw)
    monkeypatch.setattr(ce,'interpolate_modern_cooling_nodes',wrapped)
    rt.evaluate_modern_cooling_table(table([1e4,1e5]),state(np.geomspace(1e4,1e5,101)),chunk_size=13)
    assert sum(calls)==101 and max(calls)==13 and len(calls)==8


def test_layout():
    s=rt.PlasmaState(rt.IonLayout((1,)),[1e4],[1],[1],[[0,1]])
    with pytest.raises(ValueError):rt.evaluate_modern_cooling_table(table([1e4,1e5]),s)


def test_types():
    with pytest.raises(TypeError):rt.evaluate_modern_cooling_table(None,state())
    with pytest.raises(TypeError):rt.evaluate_modern_cooling_table(table([1e4,1e5]),None)


def test_unguarded():
    a=table([1e4,1e8],transitions=True)
    with pytest.raises(ValueError):rt.evaluate_modern_cooling_table(a,state([1e6]))


def test_guarded():
    a=table(np.geomspace(1e4,1e8,801),transitions=True)
    g=rt.modern_cooling_guard_temperatures(a)
    a=rt.merge_modern_cooling_nodes(a,table(g,transitions=True))
    t=np.r_[g,1e7*(1+5e-11),4e7*(1-5e-11)]
    r=rt.evaluate_modern_cooling_table(a,state(t),chunk_size=2)
    c=rt.interpolate_modern_cooling_nodes(a,t)
    np.testing.assert_array_equal(r.mao_used,c.mao_used)
    np.testing.assert_array_equal(r.gaunt_outside,c.gaunt_outside)


def test_density_scaling():
    a=table([1e4,1e5]);r=rt.evaluate_modern_cooling_table(a,state(density=np.ones(4)))
    s=rt.evaluate_modern_cooling_table(a,state(density=np.full(4,2.)))
    np.testing.assert_array_equal(s.process_cooling,4*r.process_cooling)
