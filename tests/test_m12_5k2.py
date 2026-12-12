"""M12.5k.2 manufactured interpolation, mask and qualifier checks.

These tests do not claim live CHIANTI off-grid qualification.
"""
from dataclasses import replace
import importlib.util
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.cooling_interpolation import RY_EV,_EV,_K

L=WARM_LAYOUT; N=L.nstages


def table(t, *, transitions=False, power=2.):
    t=np.array(t,dtype=float)
    neutral=np.array(L.offsets[:-1]);bare=np.array(L.offsets[1:])-1
    c=np.broadcast_to((t[:,None,None]/1e4)**power*1e-25,(len(t),N,6)).copy()
    c[:,bare,:3]=0;c[:,bare,4]=0;c[:,neutral,3:]=0
    missing=np.zeros(N,bool);missing[0]=True;c[:,0,0]=0
    partial=np.zeros(N,bool);partial[2]=True
    moment=np.zeros((N,2),bool);moment[6]=True;c[:,6,3:5]=0
    override=np.zeros(N,bool);override[6]=True
    mao=np.zeros((len(t),N),bool);gaunt=np.zeros_like(mao)
    if transitions:
        for z,q in ((1,1),(2,1),(2,2)):
            j=L.stage_index(z,q);mao[:,j]=t<=1e7*z*z;c[~mao[:,j],j,3]*=10
        j=L.stage_index(26,26);gaunt[:,j]=np.log10(RY_EV*_EV*26**2/(_K*t))>4
    return rt.ModernCoolingNodes(t,c,missing,partial,moment,override,mao,gaunt,{'a':'a'*64})


@pytest.mark.parametrize('method',['linear','log_linear','log_log'])
def test_exact_nodes(method):
    a=table(np.geomspace(1e4,1e8,801),transitions=True)
    b=rt.interpolate_modern_cooling_nodes(a,a.temperature_K[::-1],method=method)
    assert np.array_equal(b.coefficients.view(np.uint64),a.coefficients[::-1].view(np.uint64))
    assert np.array_equal(b.mao_used,a.mao_used[::-1])
    assert np.array_equal(b.gaunt_outside,a.gaunt_outside[::-1])
    assert b.source_sha256==a.source_sha256 and b.processes==a.processes


@pytest.mark.parametrize('method',['linear','log_linear','log_log'])
def test_analytic_interpolants(method):
    a=table([1e4,1e5]);t=3e4
    b=rt.interpolate_modern_cooling_nodes(a,t,method=method)
    w=(t-1e4)/9e4 if method=='linear' else np.log(t/1e4)/np.log(10.)
    expected=1e-25*(1+99*w) if method!='log_log' else 9e-25
    assert b.coefficients[0,0,1]==pytest.approx(expected,rel=2e-14,abs=0)
    assert b.coefficients.shape==(1,N,6)


def test_order_duplicates_and_ownership():
    a=table([1e4,1e5]);t=np.array([2e4,1e4,2e4])
    b=rt.interpolate_modern_cooling_nodes(a,t);t[:]=0
    assert np.array_equal(b.temperature_K,[2e4,1e4,2e4])
    assert np.array_equal(b.coefficients[0],b.coefficients[2])
    with pytest.raises(ValueError):b.coefficients[0,0,1]=0
    with pytest.raises(ValueError):b.mao_used[0,0]=True


@pytest.mark.parametrize('bad',[9999.,1e8+1,np.nan,np.inf,-1,[],[[1e4]], [1e4,np.nan]])
def test_invalid_queries(bad):
    with pytest.raises(ValueError):rt.interpolate_modern_cooling_nodes(table([1e4,1e8]),bad)


def test_bad_method():
    with pytest.raises(ValueError):rt.interpolate_modern_cooling_nodes(table([1e4,1e8]),2e4,method='cubic')


def test_bad_type():
    with pytest.raises(TypeError):rt.interpolate_modern_cooling_nodes(None,2e4)
    with pytest.raises(TypeError):rt.modern_cooling_guard_temperatures(None)
    with pytest.raises(ValueError,match='extrapolation'):rt.interpolate_modern_cooling_nodes(table([2e4,3e4]),1e4)


@pytest.mark.parametrize('side',[0,1])
def test_zero_endpoint_fallback(side):
    a=table([1e4,1e5]);c=a.coefficients.copy();c[side,0,1]=0
    a=replace(a,coefficients=c)
    t=np.sqrt(1e9)
    b=rt.interpolate_modern_cooling_nodes(a,t)
    assert b.coefficients[0,0,1]==pytest.approx(c[1-side,0,1]/2,rel=2e-14,abs=0)
    assert np.all(b.coefficients[:,0,3:]==0)


def test_structural_and_missing_zeros():
    a=table([1e4,1e5]);b=rt.interpolate_modern_cooling_nodes(a,[2e4,3e4])
    for k in ('missing_cel','partial_cel','missing_moment','total_override'):
        assert np.array_equal(getattr(a,k),getattr(b,k))
    assert not np.any(b.coefficients[:,np.array(L.offsets[:-1]),3:])
    assert not np.any(b.coefficients[:,np.array(L.offsets[1:])-1,:3])
    assert not np.any(b.coefficients[:,a.missing_cel,0])
    assert not np.any(b.coefficients[:,a.total_override,3:5])


def test_guard_inventory():
    a=table(np.geomspace(1e4,1e8,801),transitions=True)
    g=rt.modern_cooling_guard_temperatures(a)
    assert len(g)==8 and not np.intersect1d(g,a.temperature_K).size
    assert np.all(np.diff(g)>0)
    b=table(np.sort(np.r_[a.temperature_K,g]),transitions=True)
    assert len(rt.modern_cooling_guard_temperatures(b))==0


@pytest.mark.parametrize('boundary',[1e7,4e7,RY_EV*_EV*26**2/(_K*1e4)])
def test_unguarded_boundary_rejected(boundary):
    a=table([boundary*.99,boundary*1.01],transitions=True)
    with pytest.raises(ValueError,match='unguarded'):
        rt.interpolate_modern_cooling_nodes(a,boundary*(1+1e-12))


@pytest.mark.parametrize('method',['linear','log_linear','log_log'])
def test_guarded_policy_selection(method):
    base=table(np.geomspace(1e4,1e8,801),transitions=True)
    guard=rt.modern_cooling_guard_temperatures(base)
    a=table(np.sort(np.r_[base.temperature_K,guard]),transitions=True)
    boundaries=[1e7,4e7,RY_EV*_EV*26**2/(_K*1e4)]
    t=np.sort([b*(1+d) for b in boundaries for d in [-5e-11,0,5e-11]])
    ref=table(t,transitions=True);b=rt.interpolate_modern_cooling_nodes(a,t,method=method)
    assert np.array_equal(b.mao_used,ref.mao_used)
    assert np.array_equal(b.gaunt_outside,ref.gaunt_outside)
    np.testing.assert_allclose(b.coefficients,ref.coefficients,rtol=3e-9,atol=0)


def test_unknown_policy_transition():
    a=table([1e4,2e4]);m=a.mao_used.copy();m[0,1]=True
    a=replace(a,mao_used=m)
    with pytest.raises(ValueError,match='unrecognized'):rt.modern_cooling_guard_temperatures(a)


@pytest.fixture(scope='module')
def qualifier():
    folder=Path(__file__).resolve().parents[1]/'qualification/rt'
    sys.path.insert(0,str(folder))
    try:
        spec=importlib.util.spec_from_file_location('qualifier_k2',folder/'qualify_m12_5k2.py')
        mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
        yield mod
    finally:sys.path.remove(str(folder))


def test_nested_grids_and_merge(qualifier):
    a=table(np.geomspace(1e4,1e8,801));b=table(qualifier.midpoint(a.temperature_K))
    c=qualifier.merge_nodes(a,b)
    assert len(c.temperature_K)==1601
    np.testing.assert_array_equal(c.coefficients[::2],a.coefficients)
    assert len(qualifier.subset(c,slice(None,None,8)).temperature_K)==201
    with pytest.raises(ValueError,match='duplicate'):qualifier.merge_nodes(a,a)
    with pytest.raises(TypeError):rt.merge_modern_cooling_nodes()
    np.testing.assert_array_equal(rt.merge_modern_cooling_nodes(b,a).coefficients,c.coefficients)


def test_merge_rejects_changed_hash(qualifier):
    a=table([1e4,2e4]);b=replace(table([3e4,4e4]),source_sha256={'a':'b'*64})
    with pytest.raises(ValueError,match='provenance'):qualifier.merge_nodes(a,b)


def test_evidence_roundtrip(qualifier,tmp_path):
    a=table([1e4,2e4]);path=tmp_path/'nodes.npz';qualifier.export(path,a)
    b=qualifier.load_nodes(path,a.source_sha256)
    np.testing.assert_array_equal(a.coefficients,b.coefficients)
    np.testing.assert_array_equal(a.missing_moment,b.missing_moment)


def test_direct_checkpoint(qualifier,tmp_path,monkeypatch):
    t=np.array([1e4,2e4]);a=table(t);args=SimpleNamespace(out_dir=tmp_path,resume=True,chianti_root=tmp_path)
    monkeypatch.setattr(rt,'prepare_modern_cooling_nodes',lambda *args,**kw:table(kw['temperature_K']))
    b=qualifier.direct_block('test',t,args,{'identity':'one'},a)
    def no_call(*args,**kwargs):raise AssertionError('unexpected direct recomputation')
    monkeypatch.setattr(rt,'prepare_modern_cooling_nodes',no_call)
    c=qualifier.direct_block('test',t,args,{'identity':'one'},a)
    np.testing.assert_array_equal(b.coefficients,c.coefficients)
    with pytest.raises(ValueError,match='stale'):qualifier.direct_block('test',t,args,{'identity':'two'},a)
    path=tmp_path/'direct_blocks/test.npz';path.write_bytes(path.read_bytes()+b'x')
    with pytest.raises(ValueError,match='corrupt'):qualifier.direct_block('test',t,args,{'identity':'one'},a)


def test_error_metric(qualifier):
    a=np.array([[0.,1.],[0.,2.]])
    error,idx=qualifier.scaled_error(a,a);assert error==0
    b=a.copy();b[1,1]=2.01
    error,idx=qualifier.scaled_error(b,a);assert error==pytest.approx(.005);assert idx==[1,1]
    with pytest.raises(ValueError):qualifier.scaled_error(b*np.nan,a)
    b=a.copy();b[0,0]=1e-310
    assert qualifier.scaled_error(b,a)[0]>=1.


def test_candidate_qualification_manufactured(qualifier):
    a=table(np.geomspace(1e4,1e8,21));t=np.array([1.5e4,2.5e5,3e7]);b=table(t)
    w=np.ones((len(t),N))/N
    p=(b.coefficients*w[...,None]).sum(1)
    radial=[dict(name='manufactured',t=t,w=w,factor=np.ones(len(t)),ref=p.sum(1),proc=p,
                 volume=np.ones(len(t)),masks={k:getattr(b,k) for k in qualifier.MASKS})]
    result=qualifier.check_candidate(a,'log_log',b,{'manufactured':w},radial)
    assert result['passed'] and result['exact_nodes'] and result['masks_exact']
    result=qualifier.check_candidate(a,'linear',b,{'manufactured':w},radial)
    assert not result['passed']
