"""KM93 energy metadata must not alter established charge branching."""
from dataclasses import FrozenInstanceError
from pathlib import Path
import hashlib
import numpy as np
import pytest
from chianti_tools import rt

TABLE=Path(__file__).resolve().parents[1]/'atomic/auger/table2'


def test_all_published_records():
    a=rt.AugerProbabilities(TABLE)
    assert len(a.records)==len(a.rows)==1090
    assert a.sha256==hashlib.sha256(TABLE.read_bytes()).hexdigest()
    for line in TABLE.read_text().splitlines():
        key=(int(line[:2]),int(line[2:5])-1,int(line[5:7]))
        r=a.records[key]
        assert (r.Z,r.q,r.shell)==key
        assert r.threshold_eV==float(line[7:14])
        assert r.auger_energy_eV==float(line[14:21])
        assert r.epsilon_milli==int(line[21:25])
        assert r.epsilon==int(line[21:25])/1000
        p=np.array([int(line[26+5*j:31+5*j]) for j in range(10)],float)
        np.testing.assert_array_equal(a.rows[key],p/p.sum())


def test_fe_k_and_signed_correction():
    a=rt.AugerProbabilities(TABLE);r=a.records[26,0,1]
    assert (r.threshold_eV,r.auger_energy_eV,r.epsilon_milli)==(7117.,4661.6,11)
    assert r.corrected_auger_energy_eV==pytest.approx(4583.313)
    assert sum(r.epsilon<0 for r in a.records.values())==37
    assert sum(r.corrected_auger_energy_eV<0 for r in a.records.values())==29


def test_immutable_and_missing():
    a=rt.AugerProbabilities(TABLE);r=a.records[26,0,1]
    with pytest.raises(FrozenInstanceError):r.epsilon_milli=0
    with pytest.raises(TypeError):a.records[26,0,1]=r
    with pytest.raises(KeyError):a.records[1,0,1]
    with pytest.raises(ValueError):a.rows[26,0,1][0]=0


@pytest.mark.parametrize('start,end,value',[(7,14,'    nan'),(7,14,'    0.0'),(14,21,'   -1.0'),(14,21,'    inf'),(21,25,' bad')])
def test_invalid_metadata(tmp_path,start,end,value):
    line=TABLE.read_text().splitlines()[0];p=tmp_path/'table2'
    p.write_text(line[:start]+value+line[end:]+'\n')
    with pytest.raises(ValueError,match='energy metadata'):rt.AugerProbabilities(p)
