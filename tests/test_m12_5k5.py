"""Native six-process tests; actual accepted cache in targeted qualifier."""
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
@pytest.mark.parametrize('masks',[True,False])
def test_parity(method,masks):
    n=table([1e4,1e5]);s=state()
    a=rt.evaluate_modern_cooling_table(n,s,method=method,return_dynamic_masks=masks)
    b=rt.evaluate_modern_cooling_table(n,s,method=method,backend='native',return_dynamic_masks=masks)
    for k in ('electron_density_cm3','process_cooling','total_cooling'):
        np.testing.assert_allclose(getattr(a,k),getattr(b,k),rtol=1e-12,atol=0)
        assert not getattr(b,k).flags.writeable
    assert b.backend=='native' and a.backend=='numpy'
    for k in ('mao_used','gaunt_outside'):
        if masks: np.testing.assert_array_equal(getattr(a,k),getattr(b,k))
        else: assert getattr(b,k) is None

@pytest.mark.parametrize('method',['linear','log_linear','log_log'])
def test_exact(method):
    n=table([1e4,1e5]);
    for i,t in enumerate(n.temperature_K):
        c,m,g=rt.native_modern_cooling_coefficients(n,t,method=method)
        np.testing.assert_array_equal(c.view(np.uint64),n.coefficients[i].view(np.uint64))
        np.testing.assert_array_equal(m,n.mao_used[i]);np.testing.assert_array_equal(g,n.gaunt_outside[i])

@pytest.mark.parametrize('threads',[1,2,4,8])
def test_threads(threads):
    if threads>1 and not rt.native_rt_status()['openmp']:pytest.skip('OpenMP build required')
    n=table([1e4,1e5]);s=state(np.geomspace(1e4,1e5,33));a=rt.evaluate_modern_cooling_table(n,s,backend='native');b=rt.evaluate_modern_cooling_table(n,s,backend='native',threads=threads)
    for k in ('total_cooling','process_cooling','electron_density_cm3','mao_used','gaunt_outside'):
        np.testing.assert_array_equal(getattr(a,k),getattr(b,k))

@pytest.mark.parametrize('method',['linear','log_linear','log_log'])
def test_guards(method):
    from chianti_tools.rt.cooling_native import _cutoffs
    n=table(np.geomspace(1e4,1e8,801),transitions=True);n=rt.merge_modern_cooling_nodes(n,table(rt.modern_cooling_guard_temperatures(n),transitions=True))
    cuts=np.concatenate([x[np.isfinite(x)] for x in [_cutoffs(n,'mao_used'),_cutoffs(n,'gaunt_outside')]])
    for t in np.r_[cuts,np.nextafter(cuts,0),np.nextafter(cuts,np.inf)]:
        c,m,g=rt.native_modern_cooling_coefficients(n,t,method=method);a=rt.interpolate_modern_cooling_nodes(n,t,method=method)
        np.testing.assert_allclose(c,a.coefficients[0],rtol=1e-12,atol=0);np.testing.assert_array_equal(m,a.mao_used[0]);np.testing.assert_array_equal(g,a.gaunt_outside[0])

@pytest.mark.parametrize('kw',[{'threads':0},{'threads':True},{'threads':1.5},{'threads':1025},{'method':'bad'},{'return_dynamic_masks':1},{'chunk_size':0}])
def test_invalid_options(kw):
    with pytest.raises(ValueError):rt.evaluate_modern_cooling_table(table([1e4,1e5]),state(),backend='native',**kw)

@pytest.mark.parametrize('t',[9999.,100001.])
def test_no_extrapolation(t):
    with pytest.raises(ValueError):rt.evaluate_modern_cooling_table(table([1e4,1e5]),state([t]),backend='native')

def test_unguarded():
    with pytest.raises(ValueError):rt.evaluate_modern_cooling_table(table([1e4,1e8],transitions=True),state([1e6]),backend='native')

@pytest.mark.parametrize('neutral',[True,False])
def test_zeros(neutral):
    n=table([1e4,1e5]);s=state(neutral=neutral,density=None if neutral else np.zeros(4));r=rt.evaluate_modern_cooling_table(n,s,backend='native')
    assert not r.total_cooling.any() and not r.process_cooling.any() and not r.electron_density_cm3.any()

def test_missing_library():
    with pytest.raises(RuntimeError):rt.evaluate_modern_cooling_table(table([1e4,1e5]),state(),backend='native',library='/nonexistent/libctrt.so')

def test_mutated_state():
    s=state();s.fractions.setflags(write=True);s.fractions[0,0]=np.nan
    with pytest.raises(ValueError):rt.evaluate_modern_cooling_table(table([1e4,1e5]),s,backend='native')

def test_mutated_table_shape():
    n=table([1e4,1e5]);n.coefficients.shape=(2,672)
    with pytest.raises(ValueError):rt.evaluate_modern_cooling_table(n,state(),backend='native')

def test_no_python_interpolator(monkeypatch):
    from chianti_tools.rt import cooling_evaluation as ce
    def fail(*a,**kw):raise AssertionError('unexpected Python interpolation')
    monkeypatch.setattr(ce,'interpolate_modern_cooling_nodes',fail)
    rt.evaluate_modern_cooling_table(table([1e4,1e5]),state(),backend='native')
