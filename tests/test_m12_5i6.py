"""Unit coverage of offline evidence qualification; no external archives needed."""
import importlib.util
from pathlib import Path
import json
import numpy as np
import pytest

P=Path(__file__).resolve().parents[1]/'qualification/rt/qualify_m12_5i6.py'
S=importlib.util.spec_from_file_location('qualify_i6',P)
q=importlib.util.module_from_spec(S);S.loader.exec_module(q)

def test_exact_zero_and_nan():
    assert q.error([0,np.nan,1],[0,np.nan,1])==0
    assert q.error([0,1],[1,1])==1

def test_nonfinite_and_shape_rejected():
    assert np.isinf(q.error([np.nan],[0]))
    assert np.isinf(q.error([np.inf],[np.inf]))
    assert np.isinf(q.error([1],[1,2]))

def test_elemental_packed_order():
    x=np.arange(112.)
    np.testing.assert_array_equal(q.elemental(x,0),[x[l:h].sum() for l,h in zip(q.OFF[:-1],q.OFF[1:])])
    y=np.broadcast_to(x[None,:,None],(2,112,6)); assert q.elemental(y,-2).shape==(2,10,6)

def fixture():
    g=np.arange(1.,113.)[None,:]; m=g[:,:,None]*np.arange(1.,7.)
    return dict(gf_ion=g,gf_element=q.elemental(g,-1),gf_same=g.sum(-1),modern_ion=m,modern_element=q.elemental(m,-2),modern_process=m.sum(-2),modern_total=m.sum((-1,-2)),ratio=m.sum((-1,-2))/g.sum(-1))

def test_curve_contraction():
    assert q.curve_check(fixture())<1e-14

def test_corrupted_ionic_coefficient_detected():
    r=fixture();r['modern_ion'][0,1,0]*=10
    assert q.curve_check(r)>q.LIMIT

def test_corrupted_ratio_detected():
    r=fixture();r['ratio']*=1.01
    assert q.curve_check(r)>q.LIMIT

def test_gate_status_requires_all_and_correct_count():
    assert q.passed({'gates':{'a':True},'pass':True},1)
    assert not q.passed({'gates':{'a':False},'pass':True},1)
    assert not q.passed({'gates':{'a':True},'pass':True},2)
    assert q.passed({'checks':[{'passed':True}],'passed':1,'total':1},1)

def test_missing_evidence_fails_closed(tmp_path):
    out=tmp_path/'result.json'; assert q.main(['--evidence-dir',str(tmp_path),'--out',str(out),'--out-dir',str(tmp_path/'plots'),'--no-plots'])==1
    assert json.loads(out.read_text())['pass'] is False

def test_corrupt_archive_fails_closed(tmp_path):
    (tmp_path/'artifacts-v0.6.4-m12.5i1.tar.gz').write_bytes(b'not the original archive')
    out=tmp_path/'result.json'; assert q.main(['--evidence-dir',str(tmp_path),'--out',str(out),'--out-dir',str(tmp_path/'plots'),'--no-plots'])==1
    j=json.loads(out.read_text());assert j['pass'] is False and 'checksum mismatch' in j['summary']['error']
