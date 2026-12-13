"""Benchmark-only GF2012 adapter, timing and reporting safeguards."""
import sys
from pathlib import Path
import numpy as np
import pytest
from chianti_tools import rt
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
import qualify_m12_5k7 as b


def make_state(n=17, zero=False):
    layout=rt.IonLayout((1,2,8));rng=np.random.default_rng(42);f=rng.random((n,layout.nstages))
    for lo,hi in zip(layout.offsets[:-1],layout.offsets[1:]): f[:,lo:hi]/=f[:,lo:hi].sum(axis=1,keepdims=True)
    return rt.PlasmaState(layout,np.geomspace(1e4,1e8,n),np.zeros(n) if zero else np.geomspace(.001,100,n),[1,.1,.001],f)


@pytest.mark.parametrize('chunk',[1,3,17,1024])
@pytest.mark.parametrize('zero',[False,True])
def test_gf_adapter(chunk,zero):
    s=make_state(zero=zero);t=rt.GnatFerlandCooling(b.ROOT/'atomic/cooling').prepare_table(s.layout)
    r=t.volume_rates(s);ne,total=b.gf2012_total(t,s,chunk)
    np.testing.assert_array_equal(ne,r.electron_density_cm3);np.testing.assert_array_equal(total,r.total_power)
    assert not ne.flags.writeable and not total.flags.writeable
    full=b.gf_full(t,s,chunk)
    for x,y in zip(full,(r.electron_density_cm3,r.total_power,r.ion_power,r.element_power,r.outside_temperature)):np.testing.assert_array_equal(x,y)


@pytest.mark.parametrize('chunk',[0,-1,True,1.5])
def test_invalid_chunk(chunk):
    s=make_state();t=rt.GnatFerlandCooling(b.ROOT/'atomic/cooling').prepare_table(s.layout)
    with pytest.raises(ValueError):b.gf2012_total(t,s,chunk)


def test_outside():
    s=make_state();t=rt.GnatFerlandCooling(b.ROOT/'atomic/cooling').prepare_table(s.layout,temperature_grid=[1e5,1e7])
    with pytest.raises(ValueError):b.gf2012_total(t,s)


def test_layout():
    s=make_state();t=rt.GnatFerlandCooling(b.ROOT/'atomic/cooling').prepare_table(rt.IonLayout((1,2)))
    with pytest.raises(ValueError):b.gf2012_total(t,s)


@pytest.mark.parametrize('text',['','0','1,1','2,1','x','1,-2'])
def test_invalid_matrix(text):
    with pytest.raises(Exception):b.parse_ints(text)


def test_matrix():assert b.parse_ints('1,128,2048')==(1,128,2048)


def test_stats():
    r=b.stats([1,2,3,4,5]);assert r['median_s']==3 and r['min_s']==1 and r['max_s']==5 and r['mad_s']==1 and r['repetitions']==5


@pytest.mark.parametrize('values',[[],[0],[float('nan')],[float('inf')],[-1]])
def test_bad_stats(values):
    with pytest.raises(ValueError):b.stats(values)


def test_rotated_timing():
    log=[];func={k:lambda k=k:log.append(k) for k in ('a','b','c')};r=b.timed_functions(func,2,5)
    assert log[:6]==list('abcabc') and log[6:15]==list('abcbcacab') and all(len(v)==5 for v in r.values())


def test_physical_zero():
    g=(None,np.array([0.,2.,0.]));m=(None,np.array([0.,3.,4.]));r=b.physical_summary('x',g,m)
    assert r['zero_gf_cells']==2 and r['both_zero_cells']==1 and r['modern_positive_gf_zero']==1 and r['ratio_median']==1.5


def test_physical_all_zero():
    r=b.physical_summary('x',(None,np.zeros(2)),(None,np.zeros(2)));assert r['ratio_median'] is None


def test_memory():
    r=b.memory_record(lambda:(np.ones(128),np.ones(128)));assert r['output_bytes']==2048 and r['peak_traced_bytes']>=2048


def test_reference_integrity():
    import json
    r = json.loads(b.REFERENCE_FILE.read_text())
    assert r['base_update_sha256'] == b.BASE_SHA and len(r['files']) == 88
    # M12.5k.9 adds ct_rt_thermal.cpp to the native shared/static build
    # and ct_rt_thermal.o to clean. Keep the historical reference immutable;
    # permit only this exact, reviewed build-file transition.
    makefile = 'src/chianti_tools/cpp/Makefile'
    original = '8e2e4b733aecf087ba8943830f7f297585e6c2f4134140285450263486df3574'
    thermal = '1f028b331498a842a39c4b568aa540b685a087ed9d7cba6a45f356e6b915f494'
    assert r['files'][makefile] == original
    mismatches = {}
    for path, expected in r['files'].items():
        actual = b.digest(b.ROOT / path)
        allowed = (expected, thermal) if path == makefile else (expected,)
        if actual not in allowed:
            mismatches[path] = {'expected': allowed, 'actual': actual}
    assert not mismatches, mismatches


def test_single_cell_nonzero():
    from test_m12_5k2 import table
    s=b.benchmark_state(table(np.geomspace(1e4,1e8,801)),1)
    assert s.hydrogen_density_cm3[0]>0 and s.temperature_K[0]==234567.


def test_integrated_physical_comparison():
    r=b.physical_summary('radial',(None,np.array([2.,4.])),(None,np.array([4.,2.])),np.array([1.,3.]))
    assert r['gf_integrated_erg_s']==14 and r['modern_integrated_erg_s']==10 and r['integrated_modern_over_gf']==10/14
    with pytest.raises(ValueError):b.physical_summary('bad',(None,np.ones(2)),(None,np.ones(2)),np.array([1.,-1.]))


def test_matched_ratios():
    rows=[dict(workload='x',cells=1,threads_requested=2,backend=k,median_s=float(i+1)) for i,k in enumerate(b.BACKENDS)]
    r=b.matched_comparison(rows)[0];assert r['modern_over_gf_time']==2.5 and r['modern_prepared_speedup_over_native_six']==.8
    with pytest.raises(ValueError):b.matched_comparison(rows[:-1])
    with pytest.raises(ValueError):b.matched_comparison(rows+[rows[0]])
