"""Prepared total cooling, exact native parity and lifecycle regression."""
import copy
import pickle
import numpy as np
import pytest
from chianti_tools import rt
from test_m12_5k2 import table
from test_m12_5k4 import state


@pytest.fixture(scope='module',autouse=True)
def native_available():
    if not rt.native_rt_status()['available']:
        pytest.skip('build optional libctrt first')


@pytest.mark.parametrize('method',['linear','log_linear','log_log'])
@pytest.mark.parametrize('neutral',[False,True])
def test_exact_parity(method,neutral):
    n=table([1e4,1e5]);s=state(neutral=neutral)
    ref=rt.evaluate_modern_cooling_table(n,s,method=method,backend='native')
    with rt.prepare_modern_cooling_total(n,method=method) as p:
        for _ in range(2):
            got=p.evaluate(s)
            for k in ('total_cooling','electron_density_cm3','missing_cel','partial_cel','missing_moment','total_override'):
                np.testing.assert_allclose(getattr(got,k),getattr(ref,k),rtol=1e-12,atol=0)
                assert not getattr(got,k).flags.writeable
            assert got.source_sha256==n.source_sha256 and got.method==method
            assert not hasattr(got,'process_cooling')
    assert p.closed


@pytest.mark.parametrize('threads',[1,2,4,8])
def test_thread_counts(threads):
    if threads>1 and not rt.native_rt_status()['openmp']:pytest.skip('OpenMP build required')
    with rt.prepare_modern_cooling_total(table([1e4,1e5])) as p:
        s=state(np.geomspace(1e4,1e5,81));a=p.evaluate(s);b=p.evaluate(s,threads=threads)
        np.testing.assert_array_equal(a.total_cooling,b.total_cooling)
        np.testing.assert_array_equal(a.electron_density_cm3,b.electron_density_cm3)


@pytest.mark.parametrize('method',['linear','log_linear','log_log'])
def test_guard_parity(method):
    from chianti_tools.rt.cooling_native import _cutoffs
    n=table(np.geomspace(1e4,1e8,801),transitions=True);n=rt.merge_modern_cooling_nodes(n,table(rt.modern_cooling_guard_temperatures(n),transitions=True))
    cuts=np.concatenate([x[np.isfinite(x)] for x in [_cutoffs(n,'mao_used'),_cutoffs(n,'gaunt_outside')]])
    s=state(np.r_[cuts,np.nextafter(cuts,0),np.nextafter(cuts,np.inf),n.temperature_K])
    ref=rt.evaluate_modern_cooling_table(n,s,method=method,backend='native')
    with rt.prepare_modern_cooling_total(n,method=method) as p:
        np.testing.assert_allclose(p.evaluate(s).total_cooling,ref.total_cooling,rtol=1e-12,atol=0)


def test_snapshot_and_lifetime():
    n=table([1e4,1e5]);s=state();p=rt.prepare_modern_cooling_total(n);ref=p.evaluate(s)
    n.coefficients.setflags(write=True);n.coefficients[:]=0
    del n
    np.testing.assert_array_equal(p.evaluate(s).total_cooling,ref.total_cooling)
    p.close();p.close();assert p.closed
    with pytest.raises(RuntimeError):p.evaluate(s)
    with pytest.raises(RuntimeError):p.__enter__()


@pytest.mark.parametrize('fn',[copy.copy,copy.deepcopy,pickle.dumps])
def test_no_handle_copy(fn):
    with rt.prepare_modern_cooling_total(table([1e4,1e5])) as p:
        with pytest.raises(TypeError):fn(p)


@pytest.mark.parametrize('threads',[0,True,1.5,1025])
def test_invalid_threads(threads):
    with rt.prepare_modern_cooling_total(table([1e4,1e5])) as p:
        with pytest.raises(ValueError):p.evaluate(state(),threads=threads)


@pytest.mark.parametrize('t',[9999.,100001.])
def test_no_extrapolation(t):
    with rt.prepare_modern_cooling_total(table([1e4,1e5])) as p:
        with pytest.raises(ValueError):p.evaluate(state([t]))


def test_unguarded_rejected_at_preparation():
    with pytest.raises(ValueError):rt.prepare_modern_cooling_total(table([1e4,1e8],transitions=True))


def test_zero_density():
    r=rt.evaluate_modern_cooling_total(table([1e4,1e5]),state(density=np.zeros(4)))
    assert not r.total_cooling.any() and not r.electron_density_cm3.any()


def test_invalid_method():
    with pytest.raises(ValueError):rt.prepare_modern_cooling_total(table([1e4,1e5]),method='bad')


def test_invalid_backend():
    with pytest.raises(ValueError):rt.evaluate_modern_cooling_total(table([1e4,1e5]),state(),backend='numpy')


def test_missing_library():
    with pytest.raises(RuntimeError):rt.prepare_modern_cooling_total(table([1e4,1e5]),library='/nonexistent/libctrt.so')


@pytest.mark.parametrize('key,value',[('fractions',np.nan),('fractions',0.),('hydrogen_density_cm3',-1.),('temperature_K',np.inf),('abundance_per_H',-1.)])
def test_mutated_state(key,value):
    s=state();a=getattr(s,key);a.setflags(write=True);a.flat[0]=value
    with rt.prepare_modern_cooling_total(table([1e4,1e5])) as p:
        with pytest.raises(ValueError):p.evaluate(s)


def test_mutated_state_shape():
    s=state();s.fractions.shape=(4*112,)
    with rt.prepare_modern_cooling_total(table([1e4,1e5])) as p:
        with pytest.raises(ValueError):p.evaluate(s)


def test_static_mask_mutation_rejected():
    n=table([1e4,1e5]);n.missing_cel.setflags(write=True);n.missing_cel[2]=True
    with pytest.raises(ValueError):rt.prepare_modern_cooling_total(n)


def test_no_rebind_on_evaluation(monkeypatch):
    from chianti_tools.rt import cooling_total as mod
    with rt.prepare_modern_cooling_total(table([1e4,1e5])) as p:
        def fail(*a,**kw):raise AssertionError('unexpected repeat preparation')
        monkeypatch.setattr(mod,'_bind',fail)
        p.evaluate(state());p.evaluate(state())


def test_native_owned_memory():
    n=table([1e4,1e5]);p=rt.prepare_modern_cooling_total(n)
    assert p.owned_native_bytes>=2*n.coefficients.nbytes
    p.close();assert p.owned_native_bytes==0


def test_context_exception():
    with pytest.raises(RuntimeError,match='example'):
        with rt.prepare_modern_cooling_total(table([1e4,1e5])) as p:
            raise RuntimeError('example')
    assert p.closed


def test_independent_handles():
    n=table([1e4,1e5]);s=state()
    with rt.prepare_modern_cooling_total(n,method='linear') as a, rt.prepare_modern_cooling_total(n) as b:
        x=a.evaluate(s);y=b.evaluate(s);assert not np.array_equal(x.total_cooling,y.total_cooling)
        a.close();np.testing.assert_array_equal(b.evaluate(s).total_cooling,y.total_cooling)


def test_zero_endpoint():
    from dataclasses import replace
    n=table([1e4,1e5]);c=n.coefficients.copy();c[0,2,0]=0;n=replace(n,coefficients=c)
    s=state([1e4,3e4,1e5]);ref=rt.evaluate_modern_cooling_table(n,s,backend='native')
    r=rt.evaluate_modern_cooling_total(n,s)
    np.testing.assert_allclose(r.total_cooling,ref.total_cooling,rtol=1e-12,atol=0)
