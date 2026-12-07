"""M11.11 independent numerical closure and selected-power FITS provenance."""
from pathlib import Path
from types import SimpleNamespace
import json
import numpy as np
import pytest
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from test_synth_blackholeweather import snapshot
from test_synth_multiline import setup_multi

@pytest.fixture
def qualifier(monkeypatch):
    pytest.importorskip('h5py');pytest.importorskip('scipy')
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/'qualification/synth'))
    import qualify_blackholeweather_science as q
    return q

@pytest.mark.parametrize('v,s,limit',[(0.,1.,2.),(4.,2.,3.),(-8.,1.,2.),(15.,2.,3.)])
def test_truncated_gaussian_moments(qualifier,v,s,limit):
    from scipy.integrate import quad
    norm=1/(s*np.sqrt(2*np.pi))
    expected=[quad(lambda x:x**k*norm*np.exp(-.5*((x-v)/s)**2),-limit,limit,epsabs=1e-14 if v==0 else 1e-30)[0] for k in range(3)]
    np.testing.assert_allclose(qualifier.gaussian_moments(np.array(v),np.array(s),limit),expected,rtol=1e-8,atol=1e-20)

def test_nested_rebin(qualifier):
    a=np.arange(64).reshape(4,4,4)
    b=qualifier.rebin_map(a,2);c=qualifier.rebin_spectral(a,2)
    np.testing.assert_array_equal(b[:,0,0],a[:,:2,:2].sum(axis=(1,2)))
    np.testing.assert_array_equal(c[0],a[:2].sum(axis=0))
    assert b.sum()==a.sum()==c.sum()
    with pytest.raises(ValueError):qualifier.rebin_map(a,3)
    with pytest.raises(ValueError):qualifier.rebin_spectral(a,3)

def test_raw_partial_cell_and_merged_moments(qualifier):
    f=qualifier.overlap(np.array([[0.,0.,0.],[1.5,0.,0.],[4.,0.,0.]]),np.ones((3,3))*2,'y',[-1.,1.],[-.5,.5])
    np.testing.assert_allclose(f,[.5,.125,0.])
    a=qualifier.merged_moments(np.array([2.,6.,0.]),np.array([10.,30.,np.nan]),np.array([3.,4.,np.nan]))
    np.testing.assert_allclose(a,[8.,25.,np.sqrt((2*(9+225)+6*(16+25))/8)])
    assert qualifier.moment_parity(a,a,0)
    assert not qualifier.moment_parity([8,27,a[2]],a,1)

def test_closure_on_small_multiresolution_store(qualifier,snapshot,tmp_path):
    # This uses the actual reader's mixed-refinement HDF5 fixture but invented
    # powers, never an asserted atomic-physics result.
    path,_=snapshot; c=synth.read_snapshot(path)
    def ev(ch):
        t=ch.temperature; status=np.where(t<1e4,2,np.where(t>1e9,3,1)).astype(np.uint8); valid=status==1
        base=1e-24*(ch.mass_density/1e-24)**2
        return tuple(synth.SelectedEmission(ch,np.where(valid,base*amp,np.nan),status,np.where(valid,t,np.nan),dict(ion=ion,matched_wavelength_A=wave,requested_wavelength_A=wave,nlevels_used=5,bounds='mask',kind='artificial fixture')) for ion,wave,amp in [('o_3',5008.239,1),('o_3',4960.293,.346),('n_2',6585.273,2),('o_6',1031.912,3),('o_7',21.6015,4)])
    store=tmp_path/'store.h5';synth.write_multiline_store(store,c,ev,chunk_size=4)
    # Coordinates are [0,2] pc; field [-2,2] pc covers source completely.
    e=np.linspace(-.002,.002,9)*1000*PC
    maps=synth.project_multiline(synth.iter_multiline_store(store),axis='y',horizontal_edges_cm=e,vertical_edges_cm=e)
    mp=tmp_path/'maps.npz';synth.write_multiline_maps_npz(mp,maps)
    kp=tmp_path/'kin.npz';synth.write_kinematics_npz(kp,synth.phase_kinematics(synth.iter_multiline_store(store),axis='y',horizontal_edges_cm=e,vertical_edges_cm=e))
    args=SimpleNamespace(store=store,reference_npz=mp,reference_kinematics=kp,products=tmp_path/'products',fixture=True,skip_fits=True,replay_only=False,snapshot=None,bins=[2,4,8],channels=[4,8,16],line_indices=[0,3,4],fov_kpc=.004,full_fov_kpc=.004,meso_kpc=.002,micro_kpc=.001,vmax=100.,backend='python',threads=1,chunk_size=4,scratch=tmp_path)
    r=qualifier.run(args);assert r['status']=='PASS_FIXTURE', {k:v for k,v in r['gates'].items() if not v}
    assert r['gate_count']>=99
    with np.load(args.products/'science_diagnostics.npz',allow_pickle=False) as f:
        assert json.loads(str(f['metadata_json']))['status']=='PASS_FIXTURE'
        assert f['line_0_standard_profile_erg_s'].sum()==pytest.approx(r['spectral_runs']['line_0']['line_0_standard']['ppv_moments'][0])

def test_fresh_cie_replay_fixture(qualifier,snapshot,setup_multi,tmp_path,monkeypatch):
    import h5py
    path,_=snapshot;_,lines,kw=setup_multi
    # Scale native leaf geometry to keep nonzero cells beyond the 3.052 pc sink.
    with h5py.File(path,'r+') as f:
        r=f['members'][:]
        for k in ('source_center_cm','source_width_cm','voxel_center_cm'):r[k]*=10
        r['source_volume_cm3']*=1000; f['members'][:]=r
        f.attrs['pixel_size_cm']*=10;f.attrs['source_mass_g']=f.attrs['assigned_mass_g']=float(np.dot(r['source_volume_cm3'],r['density_g_cm3']))
    abundance=tmp_path/'fixture.abund';abundance.write_text('1 12.0\n7 7.83\n8 8.69\n-1\n')
    comp=synth.Composition.from_chianti(abundance)
    ev=synth.MultiLineCIE(comp,lines,**kw,sink_radius_pc=3.052,composition_metallicity_solar=1,allow_composition_mismatch=True)
    store=tmp_path/'fresh.h5';synth.write_multiline_store(store,synth.iter_snapshot(path,chunk_size=4),ev,chunk_size=4)
    e=np.linspace(-.025,.025,9)*1000*PC
    old=synth.project_multiline(synth.iter_multiline_store(store),axis='y',horizontal_edges_cm=e,vertical_edges_cm=e)
    assert old.maps[0].total_luminosity>0
    monkeypatch.setattr(qualifier,'DEFAULT_LINES',[f'{x.ion},{x.wavelength},{x.nlevels},{x.max_delta}' for x in lines])
    a=SimpleNamespace(store=store,snapshot=path,root=kw['root'],ioneq=kw['ioneq_path'],abund_file=abundance,allow_composition_mismatch=True,chunk_size=3,backend='python',threads=1)
    gates={};report={};qualifier.fresh_replay(a,synth.multiline_store_metadata(store),e,old,lambda k,v:gates.update({k:bool(v)}),report)
    assert all(gates.values()),(gates,report)
    assert report['fresh']['cells']==15

def test_fits_provenance_integrity(tmp_path,qualifier):
    fits=pytest.importorskip('astropy.io.fits')
    from test_synth_instrument import fixture
    q=fixture();path=tmp_path/'prov.fits';payload={'kind':'selected contribution only; unknown ≠ zero','atomic':{'sha256':'a'*64},'support':[10000.,1e9]}
    synth.write_fits(q,path,provenance=payload)
    check=qualifier.check_fits(q,None,{**payload,'line':{'chianti_version':'fixture'}},tmp_path,'test_axes')
    assert all(v['checksums'] and v['provenance'] and v['axis_centers'] and v['sky_center'] and v['moments'] and v['flux_L1']<1e-12 for v in check.values())
    assert synth.read_fits_provenance(path)==payload
    with fits.open(path,mode='update') as f:
        f['PROVENANCE'].data[0]=ord('[');f['PROVENANCE'].add_checksum();f.flush()
    with pytest.raises(ValueError,match='checksum'):synth.read_fits_provenance(path)
    with pytest.raises(ValueError):synth.write_fits(q,tmp_path/'bad.fits',provenance={'bad':float('nan')})
    with pytest.raises(ValueError):synth.write_fits(q.profile(),tmp_path/'bad.fits',provenance=payload)
