"""M12.5j integrity and replay guard regression tests (no private data needed)."""
import importlib.util
import io
import json
from pathlib import Path
import tarfile
import zipfile
import numpy as np
import pytest

SPEC=importlib.util.spec_from_file_location('m12_5j',Path(__file__).resolve().parents[1]/'qualification/rt/qualify_m12_5j.py')
j=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(j)


def test_source_hashes(tmp_path):
    p=tmp_path/'a';p.write_bytes(b'atomic data');files={'a':j.digest(p)}
    assert j.verify_hashes(tmp_path,files)==1
    p.write_bytes(b'changed')
    with pytest.raises(ValueError,match='changed file'):j.verify_hashes(tmp_path,files)


def test_unsafe_paths(tmp_path):
    for n in ('../a','/a','..\\a',''):
        with pytest.raises(ValueError):j.safe(tmp_path,n)
    (tmp_path/'a').symlink_to(tmp_path/'missing')
    with pytest.raises(ValueError):j.safe(tmp_path,'a')


def test_empty_inventory(tmp_path):
    with pytest.raises(ValueError):j.verify_hashes(tmp_path,{})


def test_unexpected_source(tmp_path):
    (tmp_path/'src').mkdir();p=tmp_path/'src/a.py';p.write_text('x=1')
    manifest={'version':'0.6.4','milestone':'M12.5j','files':{'src/a.py':j.digest(p)}}
    assert j.verify_source(tmp_path,manifest)==1
    (tmp_path/'src/new.py').write_text('x=2')
    with pytest.raises(ValueError,match='Unexpected source'):j.verify_source(tmp_path,manifest)


def test_qualified_gate_names_and_mode():
    r={'mode':'full','pass':True,'gates':{'a':True,'b':True},'not_run':[]}
    assert j.check_qualification(r,r['gates'],'full')==2
    for expected,mode in [({'a':True},'full'),(r['gates'],'local')]:
        with pytest.raises(ValueError):j.check_qualification(r,expected,mode)


def test_failed_and_unrun_gates():
    with pytest.raises(ValueError):j.check_qualification({'mode':'full','pass':False,'gates':{'a':False}},{'a':True},'full')
    with pytest.raises(ValueError):j.check_qualification({'mode':'full','pass':True,'gates':{'a':True},'not_run':['b']},{'a':True},'full')
    with pytest.raises(ValueError):j.gate_map({'pass':True,'gates':{'a':1}})


def test_checks_format():
    r={'mode':'full','checks':[{'name':'x','passed':True}],'passed':1,'total':1}
    assert j.check_qualification(r,{'x':True},'full')==1
    r['checks'].append({'name':'x','passed':True})
    with pytest.raises(ValueError):j.gate_map(r)


def test_regression_summary_is_final_and_skip_free(tmp_path):
    p=tmp_path/'pytest.log';p.write_text('progress\n1115 passed in 79.57s (0:01:19)\n')
    assert j.regression_summary(p,1115)==79.57
    for text in ('1115 passed in 79.57s\nERROR', '1115 passed, 1 skipped in 2s', '1114 passed in 2s'):
        p.write_text(text)
        with pytest.raises(ValueError):j.regression_summary(p,1115)


def test_archive_duplicate_member_rejected(tmp_path):
    p=tmp_path/'a.tar.gz'
    with tarfile.open(p,'w:gz') as t:
        for _ in range(2):
            m=tarfile.TarInfo('q.json');m.size=2;t.addfile(m,io.BytesIO(b'{}'))
    with pytest.raises(ValueError):j.read_member(p,'q.json')


def test_scaled_replay_and_zero_mask():
    a=np.array([[1.,0.],[0.,np.nan]]);b=np.array([[1.000001,1e-9],[0.,np.nan]])
    assert j.normalized_error(a,b,np.array([1.,1.]))==pytest.approx(1.001e-6)
    assert j.normalized_error([0.],[0.])==0.
    with pytest.raises(ValueError):j.normalized_error([np.nan],[0.])
    with pytest.raises(ValueError):j.same([False,True],[False,False],'mask')


def test_distribution_private_data_boundary(tmp_path):
    p=tmp_path/'a.whl'
    with zipfile.ZipFile(p,'w') as z:z.writestr('chianti_tools/a.py','pass')
    assert j.distribution_boundary(p)==1
    with zipfile.ZipFile(p,'a') as z:z.writestr('chianti_tools/atomic/cooling/datafile1A.txt','private')
    with pytest.raises(ValueError):j.distribution_boundary(p)


def test_receipt_cannot_certify_modified_output(tmp_path):
    r=j.Runner.__new__(j.Runner);r.out=tmp_path;r.root=tmp_path;r.context={'source_manifest_sha256':'abc'}
    d=tmp_path/'preflight';d.mkdir();p=d/'evidence.json';p.write_text('{}')
    j.write(d/'receipt.json',{'stage':'preflight','pass':True,'context':r.context,'outputs':{'evidence.json':j.digest(p)}})
    assert r.receipt('preflight')['pass']
    p.write_text('{"changed":true}')
    with pytest.raises(ValueError):r.receipt('preflight')
