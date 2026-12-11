"""Synthetic GF2012-format fixtures; no private data or native library needed."""
import numpy as np
import pytest
from chianti_tools import rt


@pytest.fixture
def source(tmp_path):
    # Different original knot grids expose accidental resampling/smoothing.
    h=np.array([[1e4,1e-23,4e-23,3e-23],[2e4,4e-23,2e-23,3e-23],[1e8,8e-23,9e-23,9e-23]])
    he=np.array([[1e4,1e-22,2e-22,3e-22,2e-22],[3e4,3e-22,4e-22,9e-22,4e-22],[1e8,1e-21,2e-21,3e-21,2e-21]])
    for name,data in [('A',h),('B',he)]:
        with (tmp_path/f'datafile1{name}.txt').open('w') as f:
            f.write('Title: synthetic fixture\n----------------\n'); np.savetxt(f,data,fmt='%.16e')
    return rt.GnatFerlandCooling(tmp_path),h,he


def test_original_columns_and_exact_nodes(source):
    gf,h,he=source
    t,c,cie=gf.element_table(1)
    np.testing.assert_array_equal(t,h[:,0]); np.testing.assert_array_equal(c,h[:,1:-1]);np.testing.assert_array_equal(cie,h[:,-1])
    assert not c.flags.writeable
    table=gf.prepare_table(rt.IonLayout((1,2)))
    np.testing.assert_array_equal(table.evaluate(h[:,0])[:,:2],h[:,1:-1])
    np.testing.assert_array_equal(table.evaluate(he[:,0])[:,2:],he[:,1:-1])
    assert len(table.source_sha256)==2
    assert gf.cie_coefficient(1,1e4)==h[0,-1]


def test_interpolation_and_inserted_knots(source):
    gf,h,_=source; l=rt.IonLayout((1,2)); a=gf.prepare_table(l); b=gf.prepare_table(l,[1e4,1e5,1e8]);
    assert 2e4 in b.temperature_K and 3e4 in b.temperature_K
    np.testing.assert_allclose(a.evaluate(np.sqrt(2)*1e4)[:2],np.sqrt(h[0,1:3]*h[1,1:3]),rtol=3e-14)
    np.testing.assert_allclose(a.evaluate(np.geomspace(1e4,1e8,100)),b.evaluate(np.geomspace(1e4,1e8,100)),rtol=3e-14)


def test_strict_and_explicit_legacy_boundaries(source):
    gf,h,_=source;l=rt.IonLayout((1,)); t=gf.prepare_table(l)
    for bad in [300,1e9,0,np.nan,np.inf,[[1e4]]]:
        with pytest.raises(ValueError):t.evaluate(bad)
    old=gf.prepare_table(l,outside='superwind')
    np.testing.assert_array_equal(old.evaluate(300),h[0,1:3]);np.testing.assert_allclose(old.evaluate(4e8),2*h[-1,1:3])
    state=rt.PlasmaState(l,[300,1e4,4e8],[1,1,1],[1],[[0,1]]*3)
    np.testing.assert_array_equal(old.volume_rates(state).outside_temperature,[True,False,True])
    with pytest.raises(ValueError):gf.prepare_table(l,[2e4,1e8],outside='superwind')


def test_volumetric_ledger_and_density_scaling(source):
    gf,*_=source;l=rt.IonLayout((1,2));t=gf.prepare_table(l)
    f=[[.4,.6,.2,.3,.5],[0,1,0,0,1],[1,0,1,0,0],[0,1,0,0,1]];nh=np.array([10,20,30,0.]);a=[1,.1];T=[1e4]*4
    s=rt.PlasmaState(l,T,nh,a,f); r=t.volume_rates(s)
    np.testing.assert_allclose(r.electron_density_cm3,[7.3,24,0,0],rtol=1e-14)
    expect=r.electron_density_cm3[:,None]*nh[:,None]*np.asarray(f)*np.repeat(a,[2,3])*t.evaluate(T)
    np.testing.assert_allclose(r.ion_power,expect,rtol=1e-14);np.testing.assert_allclose(r.total_power,expect.sum(1),rtol=1e-14)
    np.testing.assert_allclose(r.element_power[:,1],expect[:,2:].sum(1),rtol=1e-14)
    scaled=t.volume_rates(rt.PlasmaState(l,T,nh*10,a,f));np.testing.assert_allclose(scaled.total_power,100*r.total_power,rtol=1e-14)
    for i in range(4):
        one=t.volume_rates(rt.PlasmaState(l,[T[i]],[nh[i]],a,[f[i]]));np.testing.assert_array_equal(one.ion_power[0],r.ion_power[i])
    assert not r.ion_power.flags.writeable


@pytest.mark.parametrize('body',['1e4 1 2 3\n1e4 1 2 3\n','1e4 1 2 3\n2e4 -1 2 3\n','1e4 1 2 3\n2e4 nan 2 3\n','1e4 1 2 3\n2e4 1 2\n','1e4 1 2 3\nBROKEN\n'])
def test_malformed_data_rejected(tmp_path,body):
    (tmp_path/'datafile1A.txt').write_text(body)
    with pytest.raises(ValueError):rt.GnatFerlandCooling(tmp_path).element_table(1)


def test_missing_and_invalid_layout(source):
    gf,*_=source
    with pytest.raises(FileNotFoundError):gf.prepare_table(rt.IonLayout((1,8)))
    with pytest.raises(ValueError):gf.element_table(31)
    with pytest.raises(ValueError):gf.prepare_table(rt.IonLayout((1,)),[1e3,1e4])
    with pytest.raises(ValueError):gf.prepare_table(rt.IonLayout((1,)),[1e4,1e4])
    t=gf.prepare_table(rt.IonLayout((1,)))
    with pytest.raises(ValueError):t.volume_rates(rt.PlasmaState(rt.IonLayout((1,2)),[1e4],[1],[1,.1],[[0,1,0,0,1]]))
