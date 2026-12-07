"""M11.7: strict support, explicit approximations and selected-power replay."""
from dataclasses import replace
import numpy as np
import pytest
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from test_synth_emission import make_model, WAVE
from test_synth_model import cells

@pytest.fixture
def model(tmp_path):
    return make_model(tmp_path)

def evaluator(model, **kw):
    return synth.MultiphaseCIE(model.plasma.composition,'O III',WAVE,root=model.root,
        ioneq_path=model.plasma.ioneq_source,pop_solver='numpy',nlevels=2,method='direct',**kw)

def test_mask_and_parity(model):
    c=cells([1.,1e4,1e5,1e6,1e10]); t=c.temperature.copy()
    r=evaluator(model,bounds='mask')(c)
    np.testing.assert_array_equal(r.status,[2,1,1,1,3])
    assert np.isnan(r.emissivity[[0,4]]).all()
    np.testing.assert_array_equal(r.contribution[[0,4]],0)
    p=synth.plasma_state(cells(t[1:4]),model.plasma.composition,ioneq_path=model.plasma.ioneq_source)
    expected=synth.cie_model(p,root=model.root,pop_solver='numpy').line_emissivity('O III',WAVE,nlevels=2,method='direct')
    np.testing.assert_array_equal(r.emissivity[1:4],expected.emissivity)
    np.testing.assert_array_equal(c.temperature,t)
    assert r.summary()['calculated_zero_cells']==1

def test_raise_and_selected_only(model):
    c=cells([1.,1e5,1e10])
    with pytest.raises(ValueError,match='outside'): evaluator(model)(c)
    r=evaluator(model,predicate=synth.field_range('temperature',1e4,1e6))(c)
    np.testing.assert_array_equal(r.status,[0,1,0])

def test_clip_is_explicit(model):
    c=cells([1.,1e4,1e6,1e10]); r=evaluator(model,bounds='clip')(c)
    np.testing.assert_array_equal(r.status,[4,1,1,5])
    np.testing.assert_array_equal(r.model_temperature,[1e4,1e4,1e6,1e6])
    assert r.emissivity[0]==r.emissivity[1] and r.emissivity[2]==r.emissivity[3]
    np.testing.assert_array_equal(c.temperature,[1.,1e4,1e6,1e10])

def test_empty_selection_and_sink(model):
    c=cells([1e5,1e5]); r=evaluator(model,sink_radius_pc=1)(c)
    assert np.isnan(r.emissivity).all(); np.testing.assert_array_equal(r.status,0)
    assert r.summary()['excluded']['cells']==2
    r=evaluator(model,bounds='mask')(cells([1.,1e10]))
    np.testing.assert_array_equal(r.status,[2,3]); assert r.summary()['calculated_luminosity_erg_s']==0

def test_phase_boundary_and_chunk_invariance():
    c=cells([1.,1e4,1e5,1e6,1e8,1e10]); c=replace(c,velocity_cm_s=(np.array([0,0,0,0,0,1e9]),*c.velocity_cm_s[1:]))
    np.testing.assert_array_equal(synth.phase_indices(c.temperature),[0,1,2,3,4,4])
    a=synth.audit_phases(c,temperature_bounds=(1e4,1e6))
    b=synth.audit_phases(synth.iter_cell_chunks(c,chunk_size=2),temperature_bounds=(1e4,1e6))
    for k in a['groups']:
        for q in a['groups'][k]: assert a['groups'][k][q]==pytest.approx(b['groups'][k][q])
    assert a['groups']['supported']['cells']==3 and a['groups']['rapid']['cells']==1
    assert sum(a['groups'][f'phase_{i}']['cells'] for i in range(5))==6
    assert a['extrema']==b['extrema']

def test_invalid_and_bounds(model):
    with pytest.raises(ValueError): synth.audit_phases(cells([0.]))
    with pytest.raises(ValueError): synth.phase_indices([1.],[2,1])
    with pytest.raises(ValueError): evaluator(model,temperature_bounds=(1e8,1e9))
    r=evaluator(model,bounds='mask',temperature_bounds=(2e4,2e5))(cells([1e4,2e4,2e5,3e5]))
    np.testing.assert_array_equal(r.status,[2,1,1,3])

def test_selected_store(model,tmp_path):
    pytest.importorskip('h5py')
    c=cells([1.,1e4,1e5,1e10]); ev=evaluator(model,bounds='mask')
    path=tmp_path/'selected.h5'
    meta=synth.write_emission_store(path,c,ev,label='selected O III',chunk_size=2)
    assert meta['selection_summary']['below_support']['cells']==1
    assert meta['selection_summary']['above_support']['cells']==1
    with pytest.raises(ValueError,match='Selected store'): list(synth.iter_emission_store(path))
    results=list(synth.iter_selected_emission_store(path,chunk_size=3))
    np.testing.assert_array_equal(np.concatenate([r.status for r in results]),[2,1,1,3])
    np.testing.assert_allclose(np.concatenate([r.emissivity for r in results]),ev(c).emissivity,equal_nan=True)
    np.testing.assert_array_equal(np.concatenate([e for _,e in synth.iter_emission_store(path,allow_selected=True)]),ev(c).contribution)

def test_region_whole_cell(model):
    c=cells([1e5,1e5]); c=replace(c,position_cm=(np.array([0.,2*PC]),*c.position_cm[1:]))
    r=evaluator(model,region=synth.sphere(center=(0,0,0),radius=1))(c)
    np.testing.assert_array_equal(r.status,[1,0])


def test_phase_filter_half_open():
    c=cells([1.,1e4,1e5,1e6,1e8,1e10])
    masks=np.stack([synth.phase_filter(i).evaluate(c) for i in range(5)])
    np.testing.assert_array_equal(masks.sum(axis=0),1)
    np.testing.assert_array_equal(masks.argmax(axis=0),synth.phase_indices(c.temperature))
    with pytest.raises(ValueError): synth.phase_filter(5)


def test_combined_selection_uses_original_temperature(model):
    c=cells([1.,1e4,1e5,1e10]); c=replace(c,position_cm=(np.array([0.,0.,2*PC,0.]),*c.position_cm[1:]))
    pred=synth.field_range('temperature',upper=1e5)&synth.field_range('mass_density',lower=1e-24)
    r=evaluator(model,bounds='clip',predicate=pred,region=synth.sphere(radius=1))(c)
    np.testing.assert_array_equal(r.status,[4,1,0,0])
    np.testing.assert_array_equal(r.model_temperature[:2],[1e4,1e4])


def test_collision_grid_intersection(model):
    # Expand the equilibrium table beyond the collision solver's numerical grid.
    from pathlib import Path
    path=Path(model.plasma.ioneq_source)
    path.write_text(path.read_text().replace('4.0 5.0 6.0','1.0 5.0 10.0'))
    ev=evaluator(model,bounds='mask')
    assert ev.temperature_bounds==(100.,1e9)
    r=ev(cells([10.,100.,1e9,1e10]))
    np.testing.assert_array_equal(r.status,[2,1,1,3])


def test_selected_chunk_invariance_direct(model):
    c=cells([1.,1e4,1e5,1e6,1e10]); ev=evaluator(model,bounds='mask')
    parts=[ev(b) for b in synth.iter_cell_chunks(c,chunk_size=2)]
    np.testing.assert_array_equal(np.concatenate([b.status for b in parts]),ev(c).status)
    np.testing.assert_allclose(np.concatenate([b.emissivity for b in parts]),ev(c).emissivity,rtol=0,atol=0,equal_nan=True)


def test_store_schema_and_invalid_result(model,tmp_path):
    h=pytest.importorskip('h5py')
    c=cells([1.,1e5]); r=evaluator(model,bounds='mask')(c)
    with pytest.raises(ValueError): replace(r,emissivity=r.contribution)
    path=tmp_path/'selected.h5'; synth.write_emission_store(path,[(c,r)],label='selected')
    with h.File(path,'r+') as f:
        assert f.attrs['schema']=='chianti-tools-selected-emission-store-v2'
        f['selection_status'][0]=255
    with pytest.raises(ValueError): list(synth.iter_emission_store(path,allow_selected=True))


from test_synth_blackholeweather import snapshot


def test_bhw_composition_guard_and_projection(model,snapshot,tmp_path):
    path,rows=snapshot; c=synth.read_snapshot(path)
    with pytest.raises(ValueError,match='Export X_H'): evaluator(model,bounds='mask')(c)
    c.metadata['assumptions']['metallicity_solar']=1.
    ev=evaluator(model,bounds='mask',allow_composition_mismatch=True,composition_metallicity_solar=.5)
    r=ev(c)
    assert r.provenance['metallicity_consistency']=='explicit mismatch'
    assert not r.provenance['exported_nH_used']
    assert np.any(r.status==2) and np.any(r.status==3)
    # Use unmodified reader metadata for an independently sized disk replay.
    ev=evaluator(model,bounds='mask',allow_composition_mismatch=True)
    r=ev(synth.read_snapshot(path)); dest=tmp_path/'selected.h5'
    synth.write_emission_store(dest,synth.iter_snapshot(path,chunk_size=3),ev,label='selected',chunk_size=3)
    e=np.linspace(0,2,5)*PC; kw=dict(axis='y',horizontal_edges_cm=e,vertical_edges_cm=e)
    m=synth.project_amr(synth.iter_emission_store(dest,chunk_size=7,allow_selected=True),**kw)
    direct=synth.project_amr(r.cells,r.contribution,**kw)
    assert m.total_luminosity==pytest.approx(r.summary()['calculated_luminosity_erg_s'],rel=1e-12)
    np.testing.assert_allclose(m.luminosity_map,direct.luminosity_map,rtol=1e-12)
    q=synth.ppv_amr(synth.iter_emission_store(dest,allow_selected=True),[-1e3,0,1e3],ion='O III',wavelength=WAVE,**kw)
    assert q.total_luminosity==pytest.approx(m.total_luminosity,rel=1e-12)


def test_independent_qualification_fixture(model,snapshot):
    import importlib.util
    from pathlib import Path
    p=Path(__file__).resolve().parents[1]/'qualification/synth/qualify_multiphase.py'
    spec=importlib.util.spec_from_file_location('qualify_multiphase',p); mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    path,rows=snapshot
    ref=synth.validate_leaf_geometry(synth.iter_snapshot(path,chunk_size=3))
    ev=evaluator(model,bounds='mask',allow_composition_mismatch=True)
    result=mod.qualify(path,ref,ev,phase_edges=[1e4,1e5,1e6,1e8],temperature_cut=None,max_speed_kms=None,chunk_size=3)
    assert result['status']=='PASS',result['gates']
