"""M12.1 contract and audit tests, no new radiation-physics claims."""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pytest
from chianti_tools import rt

ROOT=Path(__file__).resolve().parents[1]


def test_charge_index_conversions():
    for Z in range(1,119):
        for q in range(Z+1):
            assert rt.charge_from_bound_electrons(Z,Z-q)==q
            assert rt.bound_electrons_from_charge(Z,q)==Z-q
    layout=rt.IonLayout((1,2,8,26))
    assert layout.offsets==(0,2,5,14,41)
    assert layout.stage_index(8,2)==7
    assert layout.stage_index(26,26)==40
    with pytest.raises(ValueError): rt.charge_from_bound_electrons(8,9)
    with pytest.raises(ValueError): rt.charge_from_bound_electrons(0,0)
    with pytest.raises(ValueError): rt.charge_from_bound_electrons(True,0)
    with pytest.raises(ValueError): layout.stage_index(6,1)


@pytest.mark.parametrize('z',[(),(2,),(1,1),(1,8,2),(1,119),(1,2.5),(True,2)])
def test_bad_layout(z):
    with pytest.raises(ValueError): rt.IonLayout(z)


def _state(**kwargs):
    args=dict(layout=rt.IonLayout((1,2)),temperature_K=[1e4,2e4],
        hydrogen_density_cm3=[10.,20.],abundance_per_H=[1.,0.1],
        fractions=[[0.,1.,0.,0.,1.],[1.,0.,0.,1.,0.]])
    args.update(kwargs)
    return rt.PlasmaState(**args)


def test_plasma_owns_buffers():
    f=np.array([[0.,1.,0.,0.,1.],[1.,0.,0.,1.,0.]])
    state=_state(fractions=f)
    f[0,:]=0
    assert state.fractions[0,1]==1
    assert not state.fractions.flags.writeable
    assert state.temperature_origin=='hydro'
    assert _state(temperature_origin='external').temperature_origin=='external'


@pytest.mark.parametrize('kwargs',[
    {'temperature_K':[0.,2e4]}, {'hydrogen_density_cm3':[-1.,2.]},
    {'hydrogen_density_cm3':[np.nan,2.]}, {'abundance_per_H':[.99,.1]},
    {'abundance_per_H':[1.,-.1]}, {'abundance_per_H':[1.]},
    {'fractions':[[0.,1.,0.,0.,1.]]},
    {'fractions':[[0.,.9,0.,0.,1.],[1.,0.,0.,1.,0.]]},
    {'fractions':[[0.,1.,-.1,.1,1.],[1.,0.,0.,1.,0.]]},
    {'temperature_origin':'equilibrium'},
])
def test_invalid_state(kwargs):
    with pytest.raises(ValueError): _state(**kwargs)


def test_radiation_field_is_group_integrated_and_owned():
    v=np.array([[1e8,1e6],[0.,0.]])
    field=rt.RadiationField([13.6,54.4,100.],v)
    v[:]=0
    assert field.photon_intensity_cm2_s[0,0]==1e8
    assert not field.energy_edges_eV.flags.writeable
    assert field.photon_intensity_cm2_s.shape==(2,2)


@pytest.mark.parametrize('edges,values',[
    ([0,1],[[1.]]),([2,1],[[1.]]),([1,1],[[1.]]),([1],[[1.]]),
    ([1,2,3],[[1.]]),([1,2],[[-1.]]),([1,2],[[float('inf')]]),
])
def test_invalid_radiation(edges,values):
    with pytest.raises(ValueError): rt.RadiationField(edges,values)


def test_atomic_coverage_exact_missing_rates():
    r=rt.audit_atomic_coverage(ROOT/'atomic',elements=range(1,31))
    assert r['parsed_counts']=={'col':406,'rr':330,'hdr':167,'ldr':23,'v96':185,'v95':1696,'v95_by_zn':465,'charge_exchange':0}
    e={x['Z']:x for x in r['elements']}
    assert sum(len(x['transitions']) for x in e.values())==465
    assert sum(len(x['missing_collisional_q']) for x in e.values())==59
    assert sum(len(x['missing_rr_initial_q']) for x in e.values())==171
    assert e[14]['missing_rr_initial_q']==[1,2]
    assert e[16]['missing_rr_initial_q']==list(range(1,5))
    assert e[26]['missing_rr_initial_q']==list(range(1,15))
    assert e[26]['transitions'][0]['rr_cm3_s'] is None
    assert all(not x['missing_photo_q'] for x in e.values())
    assert e[1]['transitions'][0]['rr_exact_fit']
    assert not e[1]['transitions'][0]['dr_applicable']
    assert e[1]['transitions'][0]['N_lower']==1
    assert e[1]['transitions'][0]['q_upper']==1
    json.dumps(r,allow_nan=False)


def test_audit_no_recursive_basename_substitution(tmp_path):
    import shutil
    shutil.copytree(ROOT/'atomic',tmp_path/'atomic')
    (tmp_path/'atomic/photo/verner95/table1.dat').unlink()
    (tmp_path/'atomic/photo/verner95/table1.txt').unlink()
    with pytest.raises(FileNotFoundError,match='photo_subshell'):
        rt.audit_atomic_coverage(tmp_path/'atomic')


def test_audit_explicit_optional_chianti_fixture(tmp_path):
    # File inventory and exact-node diagnostic, not physical CHIANTI data.
    (tmp_path/'VERSION').write_text('fixture\n')
    (tmp_path/'ioneq').mkdir()
    (tmp_path/'ioneq/chianti.ioneq').write_text('2 1\n4.0 5.0\n1 1 1.0 0.0\n1 2 0.0 1.0\n-1\n')
    p=tmp_path/'h/h_2/h_2.rrparams'; p.parent.mkdir(parents=True); p.write_text('fixture only\n')
    r=rt.audit_atomic_coverage(ROOT/'atomic',elements=[1,26],chianti_root=tmp_path)
    assert r['chianti']['version']=='fixture'
    assert r['elements'][0]['transitions'][0]['chianti_files']['rrparams']['sha256']
    assert r['elements'][0]['legacy_fit_cie_vs_ioneq']['status']=='diagnostic_only'
    assert r['elements'][1]['legacy_fit_cie_vs_ioneq']['status']=='not_compared_missing_exact_rates'


def test_atomic_audit_rejects_bad_arguments():
    for elems in [[],[1,1],[31],[True]]:
        with pytest.raises(ValueError): rt.audit_atomic_coverage(ROOT/'atomic',elements=elems)
    with pytest.raises(ValueError): rt.audit_atomic_coverage(ROOT/'atomic',temperatures_K=[1e5,1e4])


def test_frozen_science_manifest():
    spec=importlib.util.spec_from_file_location('m12_audit', ROOT/'qualification/rt/audit_m12_1.py')
    mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    r=mod.verify_frozen_source(ROOT)
    assert r['checked']==78 and r['pass'] and not r['mismatches']


def test_missing_library_does_not_fallback(tmp_path):
    p=tmp_path/'missing.so'
    assert not rt.native_rt_status(p)['available']
    with pytest.raises(RuntimeError,match='unavailable'):
        rt.electron_density(_state(),library=p)


def _require_native():
    status=rt.native_rt_status()
    if not status['available']:
        pytest.skip('optional RT ABI not built; make rt OPENMP=1')
    return status


def test_native_density_and_parity():
    status=_require_native()
    assert status['abi']==1
    np.testing.assert_array_equal(rt.electron_density(_state()),[12.,2.])
    rng=np.random.default_rng(20261212)
    z=(1,2,6,7,8,10,12,14,16,26)
    layout=rt.IonLayout(z)
    n=2048
    f=rng.random((n,layout.nstages)); a=np.r_[1.,10**rng.uniform(-8,-1,len(z)-1)]
    ref=np.zeros(n)
    for i,Z in enumerate(z):
        s=slice(layout.offsets[i],layout.offsets[i+1]); f[:,s]/=f[:,s].sum(axis=1,keepdims=True)
        ref+=a[i]*(f[:,s]@np.arange(Z+1))
    nh=10**rng.uniform(-6,6,n); nh[0]=0
    state=rt.PlasmaState(layout,np.full(n,1e4),nh,a,f)
    serial=rt.electron_density(state)
    np.testing.assert_allclose(serial,ref*nh,rtol=5e-15,atol=0.)
    if status['openmp']:
        for threads in [2,4,8]:
            np.testing.assert_array_equal(rt.electron_density(state,threads=threads),serial)
    else:
        with pytest.raises(ValueError,match='code 2'): rt.electron_density(state,threads=2)


def test_native_direct_statuses_and_call_validation():
    _require_native()
    from chianti_tools.rt.native import _load
    lib,_=_load()
    z=np.array([1,2],dtype=np.int32); a=np.array([1.,.1])
    assert lib.ct_rt_validate_layout(2,5,z)==0
    assert lib.ct_rt_validate_layout(2,4,z)==1
    f=np.array([[0.,1.,0.,0.,1.],[0.,1.,0.,0.,1.],[0.,1.,0.,np.nan,1.],[0.,1.,0.,0.,.5]])
    nh=np.array([10.,-1.,10.,10.]); ne=np.full(4,-99.); status=np.full(4,-1,dtype=np.int32)
    assert lib.ct_rt_electron_density(4,2,5,z,a,nh,f,ne,status,1)==0
    np.testing.assert_array_equal(status,[0,1,2,3]); assert ne[0]==12 and np.isnan(ne[1:]).all()
    ne[:]=-99.; status[:]=-1
    assert lib.ct_rt_electron_density(4,2,4,z,a,nh,f,ne,status,1)==1
    assert np.all(ne==-99.) and np.all(status==-1)
    assert lib.ct_rt_electron_density(4,2,5,z,a,nh,f,ne,status,0)==2
    assert np.all(ne==-99.) and np.all(status==-1)
    with pytest.raises(ValueError,match='status 4'):
        rt.electron_density(_state(hydrogen_density_cm3=[1e308,1.],abundance_per_H=[1.,1e308]))
