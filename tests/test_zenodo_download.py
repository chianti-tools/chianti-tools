"""Offline tests of pinned Zenodo records and verified installation."""
import hashlib
import json
import tarfile
from pathlib import Path
import pytest
from chianti_tools import data, io


def record(version='11.0.2', payload=b'archive', name=None):
    return {'id':data.ZENODO_RECORDS[version], 'conceptrecid':str(data.ZENODO_CONCEPT_ID),
            'metadata':{'version':version}, 'files':[
        {'key':name or f'CHIANTI_{version}_database.tar.gz','size':len(payload),
         'checksum':'md5:'+hashlib.md5(payload).hexdigest()}]}


def test_real_metadata(monkeypatch):
    fixture=json.loads((Path(__file__).parent/'data/zenodo_25105774.json').read_text())
    monkeypatch.setattr(data,'_record',lambda rid: fixture if rid==25105774 else pytest.fail('wrong record'))
    monkeypatch.setattr(data,'_get_json',lambda url: fixture if url.endswith('/25104155') else pytest.fail('wrong concept URL'))
    a=data.resolve_chianti_archive('latest')
    assert a.size==607363221
    assert a.checksum=='md5:d7c16c6dc0d50f9b5c091150675ccb40'
    assert a.url=='https://zenodo.org/records/25105774/files/CHIANTI_11.0.2_database.tar.gz?download=1'
    assert data.CHIANTI_DATABASE_URLS['11.0.2']==a.url


@pytest.mark.parametrize('version,rid',list(data.ZENODO_RECORDS.items()))
def test_pinned_versions(monkeypatch,version,rid):
    monkeypatch.setattr(data,'_record',lambda requested: record(version) if requested==rid else pytest.fail('wrong record'))
    assert data.resolve_chianti_archive(version).record_id==rid


@pytest.mark.parametrize('alias,version',[('11.0','11.0.0'),('10','10.1.0'),('6.01','6.0.1'),('11','11.0.2')])
def test_legacy_aliases(monkeypatch,alias,version):
    monkeypatch.setattr(data,'_record',lambda rid:record(version))
    assert data.resolve_chianti_version(alias)[0]==version


def test_old_filename(monkeypatch):
    monkeypatch.setattr(data,'_record',lambda rid:record('6.0.1',name='CHIANTI_6.01_database.tar.gz'))
    assert data.resolve_chianti_archive('6').filename=='CHIANTI_6.01_database.tar.gz'


def test_wrong_record(monkeypatch):
    monkeypatch.setattr(data,'_record',lambda rid:record('10.1.0'))
    with pytest.raises(RuntimeError,match='Unexpected Zenodo'):data.resolve_chianti_archive('11')


def test_ambiguous_rejected(monkeypatch):
    r=record();r['files']*=2
    monkeypatch.setattr(data,'_record',lambda rid:r)
    with pytest.raises(RuntimeError,match='found 2'):data.resolve_chianti_archive('11')


def test_checksum_failure_keeps_existing(tmp_path,monkeypatch):
    dest=tmp_path/'chianti';dest.mkdir();(dest/'VERSION').write_text('11.0.2')
    monkeypatch.setattr(data,'_record',lambda rid:record())
    monkeypatch.setattr(io,'_download_with_progress',lambda url,path,**kw:path.write_bytes(b'corrupt'))
    with pytest.raises(RuntimeError,match='integrity check failed'):
        io.download_chianti('11',dest=dest,overwrite=True,clean=False)
    assert (dest/'VERSION').read_text()=='11.0.2'


def test_existing_database_no_network(tmp_path,monkeypatch):
    dest=tmp_path/'chianti';dest.mkdir();(dest/'VERSION').write_text('11.0.2')
    monkeypatch.setattr(data,'_record',lambda rid:pytest.fail('unexpected network'))
    monkeypatch.setattr(io,'set_root',lambda p:p)
    assert io.download_chianti('11',dest=dest)==dest


@pytest.mark.parametrize('actual,valid',[('10.1',False),('11.0.2',True)])
def test_install(tmp_path,monkeypatch,actual,valid):
    dest=tmp_path/'chianti';dest.mkdir();(dest/'VERSION').write_text('11.0.2')
    source=tmp_path/'VERSION';source.write_text(actual)
    archive=tmp_path/'fixture.tar.gz'
    with tarfile.open(archive,'w:gz') as f:f.add(source,arcname='VERSION')
    payload=archive.read_bytes()
    monkeypatch.setattr(data,'_record',lambda rid:record(payload=payload))
    monkeypatch.setattr(io,'_download_with_progress',lambda url,path,**kw:path.write_bytes(payload))
    monkeypatch.setattr(io,'set_root',lambda p:p)
    if valid: assert io.download_chianti('11',dest=dest,overwrite=True,clean=False)==dest
    else:
        with pytest.raises(RuntimeError,match='does not match'):io.download_chianti('11',dest=dest,overwrite=True,clean=False)
    assert (dest/'VERSION').read_text()=='11.0.2'


def test_latest_future_release_uncached(monkeypatch):
    r=record()
    future=record()
    future.update(id=99999999, metadata={'version':'12.0.0'})
    future['files'][0]['key']='CHIANTI_12.0.0_database.tar.gz'
    responses=iter([r,future])
    def fetch(url):
        assert url.endswith('/25104155')
        return next(responses)
    monkeypatch.setattr(data,'_get_json',fetch)
    assert data.resolve_chianti_archive('latest').version=='11.0.2'
    a=data.resolve_chianti_archive('latest')
    assert (a.version,a.record_id)==('12.0.0',99999999)
    assert '99999999/files/CHIANTI_12.0.0' in a.url


def test_latest_wrong_concept(monkeypatch):
    r=record();r['conceptrecid']='123'
    monkeypatch.setattr(data,'_get_json',lambda url:r)
    with pytest.raises(RuntimeError,match='Unexpected Zenodo'):
        data.resolve_chianti_archive('latest')


def test_latest_existing_no_network(tmp_path,monkeypatch):
    dest=tmp_path/'chianti';dest.mkdir();(dest/'VERSION').write_text('11.0.2')
    monkeypatch.setattr(data,'_get_json',lambda url:pytest.fail('unexpected network'))
    monkeypatch.setattr(io,'set_root',lambda p:p)
    assert io.download_chianti('latest',dest=dest)==dest


def test_latest_future_install(tmp_path,monkeypatch):
    source=tmp_path/'VERSION';source.write_text('12.0.0')
    archive=tmp_path/'fixture.tar.gz'
    with tarfile.open(archive,'w:gz') as f:f.add(source,arcname='VERSION')
    payload=archive.read_bytes()
    r=record(payload=payload);r.update(id=99999999,metadata={'version':'12.0.0'})
    r['files'][0]['key']='CHIANTI_12.0.0_database.tar.gz'
    monkeypatch.setattr(data,'_get_json',lambda url:r)
    monkeypatch.setattr(io,'_download_with_progress',lambda url,path,**kw:path.write_bytes(payload))
    monkeypatch.setattr(io,'set_root',lambda p:p)
    dest=tmp_path/'chianti'
    assert io.download_chianti('latest',dest=dest,clean=False)==dest
    assert (dest/'VERSION').read_text()=='12.0.0'


def test_default_pinned_and_full_tree(tmp_path, monkeypatch):
    source = tmp_path/'source'; source.mkdir()
    files = {'VERSION': b'11.0.2', 'continuum/test': b'continuum',
             'o/o_3/o_3.psplups': b'proton', 'ioneq/alternate.ioneq': b'other'}
    for name, contents in files.items():
        p = source/name; p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(contents)
    archive = tmp_path/'fixture.tar.gz'
    with tarfile.open(archive, 'w:gz') as f:
        f.add(source, arcname='CHIANTI_DB')
    payload = archive.read_bytes()
    monkeypatch.setattr(data, '_record', lambda rid: record(payload=payload) if rid == 25105774 else pytest.fail('wrong record'))
    monkeypatch.setattr(data, '_get_json', lambda url: pytest.fail('unexpected concept request'))
    monkeypatch.setattr(io, '_download_with_progress', lambda url,path,**kw:path.write_bytes(payload))
    monkeypatch.setattr(io, 'set_root', lambda p:p)
    monkeypatch.setattr(io, 'clean_chianti_folder', lambda *a,**kw:pytest.fail('unexpected cleaning'))
    assert data.resolve_chianti_archive().version == '11.0.2'
    dest = tmp_path/'chianti'
    assert io.download_chianti(dest=dest) == dest
    for name, contents in files.items():
        assert (dest/name).read_bytes() == contents
