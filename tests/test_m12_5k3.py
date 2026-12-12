"""Manufactured cache tests, separate from pinned actual-data qualification."""
from dataclasses import replace
import hashlib
from pathlib import Path
import zipfile
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt import cooling_cache as cc
from test_m12_5k2 import table

@pytest.fixture
def fixture(tmp_path,monkeypatch):
    root=tmp_path/'atomic';root.mkdir();(root/'VERSION').write_text('11.0.2\n');(root/'a').write_bytes(b'atomic test')
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in root.iterdir()}
    nodes=replace(table([1e4,1e5,1e8]),source_sha256=hashes)
    specs={}
    for k in cc._KEYS:
        v=np.ascontiguousarray(getattr(nodes,k),dtype='<f8' if k in cc._KEYS[:2] else '|b1')
        specs[k]={'shape':list(v.shape),'dtype':v.dtype.str,'sha256':cc._digest(v.tobytes())}
    ref=dict(cc._REFERENCE, arrays=specs,source_sha256=hashes,base_nodes=3,guarded_nodes=3)
    monkeypatch.setattr(cc,'_REFERENCE',ref)
    p=tmp_path/'cache.npz';rt.save_modern_cooling_cache(nodes,p)
    return nodes,p,root


def test_roundtrip(fixture):
    a,p,r=fixture;b=rt.load_modern_cooling_cache(p,chianti_root=r)
    for k in cc._KEYS:
        assert getattr(a,k).tobytes()==getattr(b,k).tobytes()
        assert not getattr(b,k).flags.writeable
    assert b.source_sha256==a.source_sha256


def test_offline(fixture):
    a,p,r=fixture;assert rt.load_modern_cooling_cache(p,verify=False).coefficients.shape==a.coefficients.shape

@pytest.mark.parametrize('kwargs',[{}, {'verify':None},{'verify':1},{'verify':'false'}])
def test_no_implicit_offline(fixture,kwargs):
    with pytest.raises((ValueError,TypeError)):rt.load_modern_cooling_cache(fixture[1],**kwargs)


def test_offline_root_conflict(fixture):
    with pytest.raises(ValueError):rt.load_modern_cooling_cache(fixture[1],verify=False,chianti_root=fixture[2])

@pytest.mark.parametrize('name',['a','VERSION'])
@pytest.mark.parametrize('action',['alter','remove'])
def test_stale_atomic(fixture,name,action):
    a,p,r=fixture
    if action=='alter':(r/name).write_bytes(b'changed')
    else:(r/name).unlink()
    with pytest.raises(ValueError):rt.load_modern_cooling_cache(p,chianti_root=r)

@pytest.mark.parametrize('member',['temperature_K','coefficients','missing_cel','partial_cel','missing_moment','total_override','mao_used','gaunt_outside','metadata'])
def test_payload_tamper(fixture,member,tmp_path):
    a,p,r=fixture;bad=tmp_path/'bad.npz'
    with zipfile.ZipFile(p) as z,zipfile.ZipFile(bad,'w') as out:
        for name in z.namelist():
            data=bytearray(z.read(name))
            if name==member+'.npy':data[-1]^=1
            out.writestr(name,data)
    with pytest.raises(ValueError):rt.load_modern_cooling_cache(bad,verify=False)

@pytest.mark.parametrize('mode',['extra','missing','duplicate','truncated'])
def test_bad_container(fixture,mode,tmp_path):
    _,p,_=fixture;bad=tmp_path/'bad.npz'
    if mode=='truncated':bad.write_bytes(p.read_bytes()[:30])
    else:
        with zipfile.ZipFile(p) as z,zipfile.ZipFile(bad,'w') as out:
            for n in z.namelist():
                if mode=='missing' and n=='metadata.npy':continue
                out.writestr(n,z.read(n))
            if mode=='extra':out.writestr('unexpected.npy',b'x')
            if mode=='duplicate':
                with pytest.warns(UserWarning):out.writestr('metadata.npy',z.read('metadata.npy'))
    with pytest.raises(ValueError):rt.load_modern_cooling_cache(bad,verify=False)


def test_wrong_table(fixture):
    a,p,r=fixture;c=a.coefficients.copy();c[0,0,1]*=2
    before=p.read_bytes()
    with pytest.raises(ValueError):rt.save_modern_cooling_cache(replace(a,coefficients=c),p)
    assert p.read_bytes()==before


def test_failed_replace_preserves_old(fixture,monkeypatch):
    a,p,r=fixture;before=p.read_bytes()
    def fail(*args):raise OSError('simulated replacement failure')
    monkeypatch.setattr(cc.os,'replace',fail)
    with pytest.raises(OSError):rt.save_modern_cooling_cache(a,p)
    assert p.read_bytes()==before and not list(p.parent.glob('.cache.npz.*.tmp'))


def test_wrong_archive(fixture):
    with pytest.raises(ValueError):rt.import_modern_cooling_evidence(fixture[1])


def test_wrong_kernel(fixture,monkeypatch):
    ref=dict(cc._REFERENCE,kernel_sha256={'rt/cooling_table.py':'0'*64});monkeypatch.setattr(cc,'_REFERENCE',ref)
    with pytest.raises(ValueError,match='incompatible cooling kernel'):rt.load_modern_cooling_cache(fixture[1],verify=False)


def test_interp_parity(fixture):
    a,p,r=fixture;b=rt.load_modern_cooling_cache(p,chianti_root=r)
    t=np.geomspace(1e4,1e8,37)
    c=rt.interpolate_modern_cooling_nodes(a,t);d=rt.interpolate_modern_cooling_nodes(b,t)
    assert c.coefficients.tobytes()==d.coefficients.tobytes()
