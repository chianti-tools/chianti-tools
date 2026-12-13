"""Fixed-width fluorescence input and expected photon counts."""
from dataclasses import FrozenInstanceError
import pytest
from chianti_tools import rt


def row(z=6, st=1, s=1, d=1, il=5, e=6.5, y=1.3611):
    return f'{z:3d}{st:3d}{s:3d}{d:3d}{il:3d}{e:8.1f}{y:7.4f}\n'


def load(tmp_path, text):
    p = tmp_path/'table3'
    p.write_text(text)
    return rt.FluorescenceYields(p)


def test_fields_and_emitting_charge(tmp_path):
    a = load(tmp_path, row())
    r = a.records[6,0,1,1,5]
    assert (r.Z,r.q,r.shell,r.delta,r.line_id,r.emitting_charge)==(6,0,1,1,5,2)
    assert r.energy_eV==6.5 and r.photon_yield==1.3611
    assert r.mean_energy_eV==pytest.approx(8.84715)


def test_aggregate_no_normalization(tmp_path):
    a=load(tmp_path,row()+row(d=0,il=1,e=276.8,y=.0026)+row(s=2,d=0,y=1))
    assert a.mean_photon_number(6,0,1)==pytest.approx(1.3637)
    assert a.mean_energy_eV(6,0,1)==pytest.approx(1.3611*6.5+.0026*276.8)
    assert len(a.by_vacancy[6,0,1])==2


def test_missing_and_immutable(tmp_path):
    a=load(tmp_path,row())
    with pytest.raises(KeyError): a.mean_energy_eV(6,0,2)
    with pytest.raises(KeyError): a.mean_photon_number(6,0,2)
    with pytest.raises(TypeError): a.records[6,0,1,1,5]=None
    with pytest.raises(FrozenInstanceError): a.records[6,0,1,1,5].delta=2


@pytest.mark.parametrize('text',[row()[:-3],row()+row(),row(st=6,d=0),row(d=-1),row(s=8),row(il=23),row(e=0),row(y=-.1),row(e=float('nan')),row(y=float('inf')), ''])
def test_invalid(tmp_path,text):
    with pytest.raises(ValueError): load(tmp_path,text)


def test_source_hash_and_order(tmp_path):
    import hashlib
    text='# original\n'+row(il=6)+row(il=5)
    a=load(tmp_path,text)
    assert a.sha256==hashlib.sha256(text.encode()).hexdigest()
    assert [r.line_id for r in a.by_vacancy[6,0,1]]==[6,5]
