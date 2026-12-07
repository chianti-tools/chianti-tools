"""M11.9 native deposition and plot regressions; compiler optional for users."""
import numpy as np
import pytest
from chianti_tools import synth
from chianti_tools.synth.native import _Depositor
from test_synth_multiresolution import mixed

@pytest.fixture
def threads():
    status=synth.native_synth_status()
    if not status['available']: pytest.skip('Optional synthesis library not built')
    return [1,2,4] if status['openmp'] else [1]

@pytest.mark.parametrize('axis',list('xyz'))
def test_native_maps(threads,axis):
    c=mixed(); e=np.geomspace(1e-20,1e20,5)
    kw=dict(axis=axis,horizontal_edges_cm=[-.1,.2,.9,1.4,2.1],vertical_edges_cm=[.1,.8,1.2,1.9],depth_cm=(.2,1.8),chunk_size=2,pair_budget=1)
    ref=synth.project_amr(c,e,**kw)
    for n in threads:
        a=synth.project_amr(c,e,backend='cpp',threads=n,**kw)
        np.testing.assert_array_equal(a.luminosity_map,ref.luminosity_map)
        np.testing.assert_array_equal(a.volume_map_cm3,ref.volume_map_cm3)
        assert a.lost_luminosity==ref.lost_luminosity

@pytest.mark.parametrize('thermal,fwhm',[(False,0.),(False,1.5),(True,1.5)])
def test_native_ppv(threads,thermal,fwhm,tmp_path):
    pytest.importorskip('scipy')
    c=mixed(); c.temperature[:]=[1e4,5e4,2e5,1e6,2e6]; c.velocity_cm_s=tuple(np.linspace(-3,3,5)*1e5 for _ in range(3))
    e=np.arange(5)+1.; kw=dict(ion='O III',wavelength=5008.24,axis='y',horizontal_edges_cm=[-.1,.2,.9,1.4,2.1],vertical_edges_cm=[.1,.8,1.2,1.9],depth_cm=(.2,1.8),los_sign=-1,thermal=thermal,instrumental_fwhm_kms=fwhm,chunk_size=3,pair_budget=2)
    vel=[-10.,-1.5,-.4,.4,2.,4.]; ref=synth.ppv_amr(c,vel,e,**kw)
    native=None
    for n in threads:
        a=synth.ppv_amr(c,vel,e,backend='cpp',threads=n,output_dir=tmp_path/f'cube{n}',max_cube_bytes=1,**kw)
        np.testing.assert_allclose(a.luminosity_cube,ref.luminosity_cube,rtol=2e-12,atol=1e-15)
        assert a.spatial_lost_luminosity==ref.spatial_lost_luminosity
        assert a.spectral_lost_luminosity==ref.spectral_lost_luminosity
        assert a.total_luminosity+a.lost_luminosity==pytest.approx(a.input_luminosity,rel=1e-12)
        if native is not None: np.testing.assert_array_equal(a.luminosity_cube,native)
        native=a.luminosity_cube.copy()

def test_parallel_rows(threads):
    rng=np.random.default_rng(119); cells,pairs,npix,nl,nb=10000,20000,4096,5,64
    ids=rng.integers(cells,size=pairs); pix=rng.integers(npix,size=pairs); dv=rng.random(pairs); e=rng.random((nl,cells))
    vel=rng.normal(0,10,pairs); sig=rng.uniform(.2,10,pairs); edges=np.linspace(-40,40,nb+1); pp=dv*e[0,ids]
    refp=np.zeros((nl,npix)); refv=np.zeros(npix); refq=np.zeros((nb,npix)); p=_Depositor('python',1)
    p.maps(refp,refv,e,ids,pix,dv); p.gaussian(refq,edges,vel,sig,pix,pp)
    native=None
    for n in threads:
        a=_Depositor('cpp',n); pow=np.zeros_like(refp); vol=np.zeros_like(refv); q=np.zeros_like(refq)
        a.maps(pow,vol,e,ids,pix,dv); a.gaussian(q,edges,vel,sig,pix,pp)
        np.testing.assert_array_equal(pow,refp); np.testing.assert_array_equal(vol,refv)
        assert np.abs(q-refq).sum()/refq.sum()<1e-12
        if native is not None: np.testing.assert_array_equal(q,native)
        native=q

def test_invalid_backend():
    with pytest.raises(ValueError): _Depositor('invalid',1)
    with pytest.raises(ValueError): _Depositor('python',2)
    with pytest.raises(ValueError): _Depositor('python',0)
    with pytest.raises(ValueError): _Depositor('python',True)


def test_pretty_labels():
    from chianti_tools.synth.plotting import pretty_line_label
    assert pretty_line_label('o_3',5008.24)=='[O III] 5008.24 Å'
    assert pretty_line_label('n_2',6585.27)=='[N II] 6585.27 Å'
    assert pretty_line_label('o_6',1031.912)=='O VI 1031.91 Å'
    assert pretty_line_label('o_7',21.6015)=='O VII 21.6015 Å'
    assert pretty_line_label('o_3',1666.)=='O III 1666 Å'


def test_display_moments_no_mutation():
    from chianti_tools.synth.plotting import masked_moments
    a=np.array([0.,1e-4,1.,100.,np.nan]); b=np.array([1.,2.,3.,4.,5.]); c=b.copy(); a0=a.copy()
    m1,m2=masked_moments(a,b,c,min_fraction=.01)
    np.testing.assert_array_equal(m1.mask,[True,True,False,False,True]); np.testing.assert_array_equal(m1.mask,m2.mask)
    np.testing.assert_array_equal(a,a0); np.testing.assert_array_equal(b,[1,2,3,4,5]); np.testing.assert_array_equal(c,b)
    with pytest.raises(ValueError): masked_moments(a,b,c,min_fraction=-1)


def test_plot_colors_and_exports(tmp_path):
    matplotlib=pytest.importorskip('matplotlib'); matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    from chianti_tools.synth.plotting import log_layer,save_publication
    values=np.array([[0.,np.nan],[1.,1e-9]])
    fig,ax=plt.subplots(figsize=(3,2)); im=log_layer(ax,[0,1,2],[0,1,2],values,zero_color='black',invalid_color='white')
    fig.colorbar(im,ax=ax); fig.canvas.draw()
    # Check distinct underlay colors and that zero/NaN are masked only in overlay.
    np.testing.assert_array_equal(im.get_array().mask.reshape(2,2),[[True,True],[False,False]])
    colors=ax.collections[0].get_facecolors(); assert not np.array_equal(colors[0],colors[1])
    save_publication(fig,tmp_path/'figure',dpi=100)
    for e in ('png','pdf','eps'): assert (tmp_path/f'figure.{e}').stat().st_size>100
    assert (tmp_path/'figure.eps').stat().st_size<2000000
    with pytest.raises(FileExistsError): save_publication(fig,tmp_path/'figure',dpi=100)
    np.testing.assert_array_equal(values,[[0.,np.nan],[1.,1e-9]])
    plt.close(fig)


def test_native_shared_store_and_metadata(threads,tmp_path):
    pytest.importorskip('h5py')
    import json
    c=mixed(); c.temperature[:]=1e5
    def evaluate(c):
        i=np.arange(len(c.temperature)); status=np.where(i==0,2,1).astype(np.uint8)
        return tuple(synth.SelectedEmission(c,np.where(status==1,(j+1.)*(i+1),np.nan),status,np.where(status==1,c.temperature,np.nan),dict(ion=ion,matched_wavelength_A=wave,requested_wavelength_A=wave,nlevels_used=5,bounds='mask')) for j,(ion,wave) in enumerate([('o_3',5008.239),('n_2',6585.273)]))
    store=tmp_path/'lines.h5'; synth.write_multiline_store(store,c,evaluate,chunk_size=5)
    kw=dict(horizontal_edges_cm=np.linspace(0,2,9),vertical_edges_cm=np.linspace(0,2,13),pair_budget=3,axis='y')
    ref=synth.project_multiline(synth.iter_multiline_store(store,chunk_size=2),**kw)
    for t in threads:
        prod=synth.project_multiline(synth.iter_multiline_store(store,chunk_size=2),backend='cpp',threads=t,**kw)
        for a,b in zip(prod.maps,ref.maps):
            np.testing.assert_array_equal(a.luminosity_map,b.luminosity_map)
            assert a.deposition['threads']==t and a.deposition['backend']=='cpp'
        np.testing.assert_array_equal(prod.phase_status_cell_counts,ref.phase_status_cell_counts)
        f=tmp_path/f'maps{t}.npz'; synth.write_multiline_maps_npz(f,prod)
        with np.load(f,allow_pickle=False) as data: assert json.loads(str(data['metadata_json']))['deposition']['native']['abi']==1
        q=synth.ppv_amr(synth.iter_multiline_contribution(store,0),[-10.,0.,10.],ion='O III',wavelength=5008.239,backend='cpp',threads=t,output_dir=tmp_path/f'cube{t}',**kw)
        assert q.deposition['threads']==t
        np.testing.assert_allclose(q.luminosity_map,prod.maps[0].luminosity_map,rtol=1e-14)


def test_missing_library_does_not_break_python(monkeypatch):
    from chianti_tools.synth import native
    def missing(): raise RuntimeError('unavailable')
    monkeypatch.setattr(native,'_load',missing)
    assert not synth.native_synth_status()['available']
    kw=dict(horizontal_edges_cm=[0,2],vertical_edges_cm=[0,2])
    assert synth.project_amr(mixed(),np.ones(5),**kw).total_luminosity==8.
    with pytest.raises(RuntimeError,match='unavailable'): synth.project_amr(mixed(),np.ones(5),backend='cpp',**kw)
