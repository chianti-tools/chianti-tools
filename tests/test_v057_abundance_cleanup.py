"""Downloader regression: archived abundances and references survive cleanup."""
import tarfile
import hashlib
from chianti_tools import data as dbdata
from pathlib import Path
import shutil
import pytest
from chianti_tools import io


@pytest.mark.parametrize('version,nested',[('6.01',False),('7.1.4',True),('8.0.7',False),('9.0.1',True),('10.1',False),('11.0.2',True)])
def test_download_preserves_full_abundance_tree(tmp_path,monkeypatch,version,nested):
    source=tmp_path/'fixture'; source.mkdir()
    fields={'VERSION':(version+'\n').encode(),'README_CHIANTI':b'keep',
        'abundance/sun.abund':b'1 12.0\n2 10.91\n-1\n% bibliographic reference\n',
        'abundance/archive/old.abund':b'1 12.0\n-1\n% older reference\n',
        'abundance/version_3/README':b'preserve all abundance metadata',
        'masterlist/README':b'keep','ioneq/chianti.ioneq':b'keep',
        'ioneq/archive/old.ioneq':b'remove','o/o_3/o_3.elvlc':b'keep',
        'o/o_3/o_3.wgfa':b'keep','o/o_3/o_3.scups':b'keep','o/o_3/o_3.splups':b'keep',
        'o/o_3/o_3.psplups':b'remove','continuum/unused':b'remove'}
    for name,data in fields.items():
        file=source/name; file.parent.mkdir(parents=True,exist_ok=True); file.write_bytes(data)
    (source/'abundance/empty').mkdir()
    archive=tmp_path/'mock.tar.gz'
    with tarfile.open(archive,'w:gz') as f:
        if nested: f.add(source,arcname='CHIANTI_DB')
        else:
            for p in source.iterdir(): f.add(p,arcname=p.name)
    canonical = dbdata._version_key(version)
    rid = dbdata.ZENODO_RECORDS[canonical]
    filename = f'CHIANTI_{version}_database.tar.gz'
    record = {'id': rid, 'conceptrecid': str(dbdata.ZENODO_CONCEPT_ID),
              'metadata': {'version': canonical}, 'files': [
                  {'key': filename, 'size': archive.stat().st_size,
                   'checksum': 'md5:'+hashlib.md5(archive.read_bytes()).hexdigest()}]}
    monkeypatch.setattr(dbdata, '_record', lambda requested: record if requested == rid else pytest.fail('wrong record'))
    monkeypatch.setattr(io,'_download_with_progress',lambda url,path,**kw:shutil.copyfile(archive,path))
    monkeypatch.setattr(io,'set_root',lambda p:p)
    dest=tmp_path/'chianti'; io.download_chianti(version,dest=dest,clean=True)
    for name,data in fields.items():
        if data==b'remove': assert not (dest/name).exists()
        else: assert (dest/name).read_bytes()==data
    assert (dest/'abundance/empty').is_dir()
    assert not (dest/'ioneq/archive').exists() and not (dest/'continuum').exists()
    # Old distributions without abundance/ must not be broken or have a fake tree.
    shutil.rmtree(dest/'abundance'); io.clean_chianti_folder(dest,yes=True)
    assert not (dest/'abundance').exists()
