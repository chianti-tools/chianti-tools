"""M11.8: cache, multi-ion physics, shared geometry and numerical products."""
from dataclasses import replace
import json
from pathlib import Path
import shutil
import numpy as np
import pytest
from chianti_tools import synth, emissivity, cie
from chianti_tools.synth.readers._common import PC
from test_synth_emission import make_model, WAVE
from test_synth_model import cells
from test_synth_blackholeweather import snapshot


@pytest.fixture
def setup_multi(tmp_path):
    m=make_model(tmp_path)
    root=m.root; eq=Path(m.plasma.ioneq_source)
    coll=root/'o/o_3/o_3.scups'
    # Populate the second upper level so both same-ion transitions are nonzero.
    coll.write_text(coll.read_text().replace('-1\n%Effective', '1 3 2.790e-03 0.000e+00 -1 5 2 3.670e+01\n0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00\n2.830e-01 3.083e-01 3.287e-01 3.613e-01 4.046e-01\n-1\n%Effective'))
    # A different element with independent table stages and atomic files.
    n=root/'n/n_2'; n.mkdir(parents=True)
    for ext in ['elvlc','wgfa','scups']: shutil.copyfile(root/f'o/o_3/o_3.{ext}',n/f'n_2.{ext}')
    eq.write_text(eq.read_text().replace(' -1\n', ''.join(f'{z:3d}{s:3d}'+''.join(f'{x:10.3e}' for x in a)+'\n' for z,s,a in [(7,1,[0.,.2,1.]),(7,2,[1.,.8,0.])])+' -1\n'))
    comp=synth.Composition({'H':1.,'O':4.9e-4,'N':6.76e-5})
    lines=[synth.LineSpec('O III',WAVE,3),synth.LineSpec('O III',326000.,3),synth.LineSpec('N II',WAVE,3)]
    kw=dict(root=root,ioneq_path=eq,pop_solver='numpy',bounds='mask')
    return comp,lines,kw


def factory(config,**kw):
    comp,lines,settings=config; return synth.MultiLineCIE(comp,lines,**(settings|kw))


def reference(config,c,**extra):
    comp,lines,kw=config
    return tuple(synth.MultiphaseCIE(comp,x.ion,x.wavelength,nlevels=x.nlevels,max_delta=x.max_delta,**(kw|extra))(c) for x in lines)


def test_shared_direct_matches_legacy(setup_multi):
    c=cells([1.,1e4,1.3e4,4e4,1e5,1e6,1e10]); ev=factory(setup_multi,method='direct')
    result=ev(c); ref=reference(setup_multi,c,method='direct')
    for a,b in zip(result,ref):
        np.testing.assert_array_equal(a.status,b.status); np.testing.assert_array_equal(a.model_temperature,b.model_temperature)
        np.testing.assert_allclose(a.emissivity,b.emissivity,rtol=2e-15,atol=0,equal_nan=True)
        assert np.any(a.contribution>0)
    info=ev.cache_info(); assert info['atomic_data_loads']==2 and info['equilibrium_loads']==1
    assert info['plasma_evaluations']==1 and info['population_solves']==8 and info['cached_nodes']==0
    assert len(result)==3 and all(r.cells is c for r in result)


def test_grid_accuracy_and_chunk_invariance(setup_multi):
    c=cells(np.r_[1.,np.geomspace(1e4,8e5,40),1e6,1e10]); fac=np.geomspace(.001,1000,len(c.temperature))
    c=replace(c,mass_density=c.mass_density*fac,pressure=c.pressure*fac)
    a=factory(setup_multi); whole=a(c); before=a.cache_info()
    parts=list(synth.iter_cell_chunks(c,chunk_size=7)); chunked=[a(x) for x in parts]; after=a.cache_info()
    assert after['population_solves']==before['population_solves'] and after['cache_hits']>before['cache_hits']
    fresh=factory(setup_multi); chunks=[fresh(x) for x in parts[::-1]]; chunks=chunks[::-1]
    for j,ref in enumerate(reference(setup_multi,c,method='direct')):
        for rs in (chunked,chunks):
            np.testing.assert_array_equal(np.concatenate([r[j].emissivity for r in rs]),whole[j].emissivity)
            np.testing.assert_array_equal(np.concatenate([r[j].status for r in rs]),whole[j].status)
        # Weight by volume, as in real-data qualification. No demand for
        # relative accuracy of numerically negligible near-zero coefficients.
        e=np.abs(whole[j].contribution-ref.contribution).sum()/ref.contribution.sum()
        assert e<.01
    assert fresh.cache_info()['cached_nodes']==before['cached_nodes']


def test_actual_atomic_reads_and_population_reuse(setup_multi,monkeypatch):
    calls={'eq':0,'ion':0,'solve':0}
    def track(obj,name,key):
        original=getattr(obj,name)
        def wrapped(*a,**kw): calls[key]+=1; return original(*a,**kw)
        monkeypatch.setattr(obj,name,wrapped)
    track(cie,'read_ioneq','eq'); track(emissivity,'_load_ion_data_for_emissivity','ion'); track(emissivity,'calc_populations','solve')
    ev=factory(setup_multi); c=cells([2e4,3e4,4e4]); ev(c); solved=calls['solve']; ev(c)
    assert calls=={'eq':1,'ion':2,'solve':solved} and solved==ev.cache_info()['cached_nodes']
    assert solved>0


def test_different_line_support_and_clip(setup_multi,monkeypatch):
    original=emissivity._load_ion_data_for_emissivity
    def load(name,**kw):
        a,b,c=original(name,**kw)
        if name=='n_2':
            keep=(b['temperature']>=1e5)&(b['temperature']<=1e6)
            b=dict(b,temperature=b['temperature'][keep],strength=b['strength'][:,keep])
        return a,b,c
    monkeypatch.setattr(emissivity,'_load_ion_data_for_emissivity',load)
    c=cells([1.,1e4,1e5,1e6,1e10]); ev=factory(setup_multi,method='direct',bounds='clip')
    r=ev(c); ref=reference(setup_multi,c,method='direct',bounds='clip')
    assert ev.cache_info()['plasma_evaluations']==2
    np.testing.assert_array_equal(r[0].status,[4,1,1,1,5]); np.testing.assert_array_equal(r[2].status,[4,4,1,1,5])
    for a,b in zip(r,ref): np.testing.assert_allclose(a.emissivity,b.emissivity,rtol=1e-15,atol=0)
    np.testing.assert_array_equal(c.temperature,[1.,1e4,1e5,1e6,1e10])


def test_limits_and_empty_selection(setup_multi):
    c=cells([1.,1e10]); ev=factory(setup_multi)
    assert all(np.isnan(r.emissivity).all() for r in ev(c)) and ev.cache_info()['cached_nodes']==0
    with pytest.raises(ValueError,match='outside'): factory(setup_multi,bounds='raise')(c)
    with pytest.raises(ValueError,match='lattice'): factory(setup_multi,max_grid_points=1)
    # Force a sparse node limit with several density corners.
    ev=factory(setup_multi,logt_step=2.,max_grid_points=2)
    with pytest.raises(ValueError,match='Occupied'): ev(cells([2e4]))
    # Direct does not allocate the unused lattice.
    assert factory(setup_multi,method='direct',max_grid_points=1)(cells([2e4]))[0].contribution[0]>0
    comp,lines,kw=setup_multi
    with pytest.raises(ValueError,match='Duplicate'): synth.MultiLineCIE(comp,[lines[0],lines[0]],**kw)


def test_multiline_store_map_npz_and_legacy_replay(setup_multi,snapshot,tmp_path):
    import h5py
    path,_=snapshot; c=synth.read_snapshot(path); ev=factory(setup_multi,allow_composition_mismatch=True)
    r=ev(c); dst=tmp_path/'shared.h5'; meta=synth.write_multiline_store(dst,synth.iter_snapshot(path,chunk_size=3),ev,chunk_size=3)
    assert meta['cells']==15 and len(meta['line_provenance'])==3
    with h5py.File(dst,'r') as f:
        assert f['cells'].shape==(15,) and f['emissivity'].shape==(15,3)
        assert f['selection_status'].dtype==np.uint8 and f['emissivity'].fletcher32
        assert np.isnan(f['emissivity'][:][f['selection_status'][:]==2]).all()
    with pytest.raises(ValueError,match='Invalid'): list(synth.iter_emission_store(dst,allow_selected=True))
    with pytest.raises(FileExistsError): synth.write_multiline_store(dst,c,ev)
    rs=list(synth.iter_multiline_store(dst,chunk_size=7)); assert all(x[0].cells is x[2].cells for x in rs)
    e=np.linspace(0,2,7)*PC; kw=dict(axis='y',horizontal_edges_cm=e,vertical_edges_cm=e,depth_cm=(.2*PC,1.6*PC),pair_budget=3)
    product=synth.project_multiline(rs,**kw); direct=synth.project_multiline([r],**kw)
    for j,m in enumerate(product.maps):
        np.testing.assert_array_equal(np.concatenate([x[j].emissivity for x in rs]),r[j].emissivity)
        np.testing.assert_allclose(m.luminosity_map,direct.maps[j].luminosity_map,rtol=1e-14,atol=0)
        legacy=synth.project_amr(synth.iter_multiline_contribution(dst,j,chunk_size=4),**kw)
        np.testing.assert_allclose(m.luminosity_map,legacy.luminosity_map,rtol=1e-14,atol=0)
        assert m.input_luminosity==pytest.approx(meta['line_summaries'][j]['calculated_luminosity_erg_s'],rel=1e-12)
        assert m.total_luminosity+m.lost_luminosity==pytest.approx(m.input_luminosity,rel=1e-12)
    np.testing.assert_array_equal(product.phase_status_cell_counts.sum(axis=2),np.tile(product.phase_cell_counts,(3,1)))
    np.testing.assert_allclose(product.phase_status_mass_g.sum(axis=2),np.tile(product.phase_mass_g,(3,1)),rtol=1e-14)
    f=tmp_path/'maps.npz'; synth.write_multiline_maps_npz(f,product)
    with np.load(f,allow_pickle=False) as z:
        assert z['luminosity_map'].shape==(3,6,6) and str(z['los_axis'])=='y'
        np.testing.assert_allclose(z['surface_brightness_arcsec2'],z['surface_brightness']/(180*3600/np.pi)**2)
        assert json.loads(str(z['metadata_json']))['power_semantics'].endswith('unknown')
        for k in z.files: assert not z[k].dtype.hasobject
    with pytest.raises(FileExistsError): synth.write_multiline_maps_npz(f,product)
    # PPV reuse with the exact line's provenance; no extra atomic calculation.
    q=synth.ppv_amr(synth.iter_multiline_contribution(dst,0),[-1e3,0,1e3],ion=r[0].provenance['ion'],wavelength=WAVE,**kw)
    assert q.total_luminosity==pytest.approx(product.maps[0].total_luminosity,rel=1e-12)
    with pytest.raises(ValueError): list(synth.iter_multiline_store(dst,line_index=-1))


def test_store_corruption_and_failed_publish(setup_multi,tmp_path):
    import h5py
    ev=factory(setup_multi); c=cells([1e4,2e4,1e10]); dst=tmp_path/'m.h5'
    def bad(b): raise RuntimeError('test interruption')
    with pytest.raises(RuntimeError): synth.write_multiline_store(dst,c,bad)
    assert not dst.exists() and not list(tmp_path.glob('.m.h5.*'))
    synth.write_multiline_store(dst,c,ev)
    with h5py.File(dst,'r+') as f: f['selection_status'][0,1]=255
    with pytest.raises(ValueError): list(synth.iter_multiline_store(dst))


def test_phase_audit_npz(setup_multi,tmp_path):
    c=cells([1.,1e4,1e5,1e6,1e8,1e10]); ev=factory(setup_multi)
    report=dict(audit=synth.audit_phases(c,temperature_bounds=ev.temperature_bounds[0]),provenance=ev.provenance_for(c)[0],note='audit only')
    dst=tmp_path/'phase.npz'; synth.write_phase_audit_npz(dst,report)
    with np.load(dst,allow_pickle=False) as f:
        np.testing.assert_array_equal(f['phase_cell_counts'],[1,1,1,1,2]); assert f['group_cell_counts'].sum()>len(c.temperature)
        assert json.loads(str(f['metadata_json']))['note']=='audit only'
        assert f['phase_mass_g'].sum()==pytest.approx((c.mass_density*c.cell_volume).sum())


def test_real_data_qualification_pipeline_fixture(setup_multi,snapshot,tmp_path,monkeypatch):
    import importlib.util
    folder=Path(__file__).resolve().parents[1]/'qualification/synth'
    monkeypatch.syspath_prepend(str(folder))
    spec=importlib.util.spec_from_file_location('qualify_multiline',folder/'qualify_multiline.py'); q=importlib.util.module_from_spec(spec); spec.loader.exec_module(q)
    path,_=snapshot; comp,lines,settings=setup_multi
    ref=synth.validate_leaf_geometry(synth.iter_snapshot(path,chunk_size=3))
    result=q.qualify(path,ref,comp,lines,settings|dict(allow_composition_mismatch=True),chunk_size=3,random_samples=8,
        fov_kpc=.004,bins=4,store=tmp_path/'q.h5',map_out=tmp_path/'q.npz')
    assert result['status']=='PASS',result['gates']
    assert result['full']['store_cache']['population_solves']==result['full']['warm_cache']['population_solves']


def test_legacy_splups_cached_parity(tmp_path):
    from test_readers import make_splups_tree
    root=make_splups_tree(tmp_path); eq=tmp_path/'fixture.ioneq'
    rows=[(1,2,[1.,1.,1.]),(8,3,[1.,1.,1.])]
    eq.write_text('3 8\n4.0 5.0 6.0\n'+''.join(f'{z:3d}{s:3d}'+''.join(f'{x:10.3e}' for x in a)+'\n' for z,s,a in rows)+' -1\n')
    comp=synth.Composition({'H':1.,'O':4.9e-4}); c=cells([1e4,2e4,1e5,1e6]); kw=dict(root=root,ioneq_path=eq,pop_solver='numpy',bounds='mask')
    ev=synth.MultiLineCIE(comp,[synth.LineSpec('O III',WAVE,2)],**kw)
    r=ev(c)[0]; ref=synth.MultiphaseCIE(comp,'O III',WAVE,nlevels=2,method='direct',**kw)(c)
    assert r.provenance['collision_format']=='splups'
    assert np.sum(np.abs(r.contribution-ref.contribution))/np.sum(ref.contribution)<.01
    np.testing.assert_array_equal(ev(c)[0].emissivity,r.emissivity)
