"""M11.10 phase/kinematic science, independent overlap and stable moments."""
from dataclasses import replace
import json
from pathlib import Path
import shutil
import subprocess
import numpy as np
import pytest
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC, KB
from chianti_tools.synth.model import _WEIGHTS
from chianti_tools.synth.spectra import _AMU


def cells(positions,velocities,temperatures,density,widths=None):
    n=len(positions); p=np.asarray(positions,float)*PC; v=np.asarray(velocities,float)*1e5
    w=np.ones((n,3))*PC if widths is None else np.asarray(widths,float)*PC
    rho=np.asarray(density,float); t=np.asarray(temperatures,float)
    return synth.HydroCells(tuple(p.T),tuple(w.T),tuple(v.T),rho,rho*t*1.35e8,t,w.prod(axis=1),1.,'analytical fixture',.61)


def selected(c,power,status=None,ion='o_3',wavelength=5008.239):
    status=np.ones(len(c.temperature),np.uint8) if status is None else np.asarray(status,np.uint8)
    known=np.isin(status,[1,4,5]); e=np.where(known,np.asarray(power,float)/c.cell_volume,np.nan)
    mt=np.where(known,c.temperature,np.nan); mt[status==4]*=2; mt[status==5]*=.5
    return synth.SelectedEmission(c,e,status,mt,dict(ion=ion,matched_wavelength_A=wavelength,requested_wavelength_A=wavelength,bounds='mask',kind='analytical powers; not CIE'))


def simple_kw(**extra):
    return dict(horizontal_edges_cm=np.array([0.,1.])*PC,vertical_edges_cm=np.array([0.,1.])*PC,axis='y',phase_edges=[],radial_edges_pc=[],kplot_edges_kms=[.01,1,10,100,1000,1e5])|extra


def test_analytic_weighted_moments_and_thermal():
    c=cells([[.5,.5,.5],[.5,1.5,.5]],[[0,10,0],[0,30,0]],[1e4,1e4],[1e-26,3e-26]); r=selected(c,[2,6])
    a=synth.phase_kinematics([(r,)],**simple_kw(systemic_velocity_kms=5.,instrumental_fwhm_kms=20.)).arrays
    np.testing.assert_allclose(a['pixel_weight'][:,0,0,0,0],[2*PC**3,4e-26*PC**3,8.])
    np.testing.assert_allclose(a['aperture_centroid_kms'][:,0,0],[20,25,25])
    np.testing.assert_allclose(a['aperture_velocity_offset_kms'][:,0,0],[15,20,20])
    np.testing.assert_allclose(a['aperture_bulk_sigma_kms'][:,0,0],[10,np.sqrt(75),np.sqrt(75)])
    tv=KB*1e4/(_WEIGHTS[8]*_AMU)/1e10
    assert a['aperture_line_sigma_kms'][2,0,0]==pytest.approx(np.sqrt(75+tv+400/(8*np.log(2))))
    assert np.isnan(a['aperture_line_sigma_kms'][:2]).all()
    np.testing.assert_allclose(a['source_bulk_sigma_kms'],a['aperture_bulk_sigma_kms'])
    for k in ('temperature_density','temperature_pressure','radius_radial_velocity'):
        np.testing.assert_allclose(a['hist_'+k].sum(axis=(-2,-1))+a['hist_'+k+'_outside_weight'],a['phase_shell_weight'].sum(axis=(-2,-1)))


@pytest.mark.parametrize('axis',list('xyz'))
def test_exact_rectangular_aperture_and_independent_pixel_oracle(axis):
    c=cells([[0,0,0],[1,0,0],[.5,1.5,1.]],[[100,-50,30],[-20,50,10],[10,40,-50]],[1e4,1e5,1e6],[1e-26,2e-26,3e-26],[[1,1,1],[1,1,1],[.5,1,1]])
    rs=(selected(c,[5,7,9]),selected(c,[0,3,0],[2,1,1],ion='n_2',wavelength=6585.27))
    he=np.array([-.3,.2,.8,1.7])*PC; ve=np.array([-.4,.3,1.4])*PC; depth=(-.25*PC,1.3*PC)
    pe=[1e5,1e6]; re=[.75,1.5]; ns,np_=3,3; shape=(4,ns,np_,2,3)
    a=synth.phase_kinematics([rs],horizontal_edges_cm=he,vertical_edges_cm=ve,axis=axis,depth_cm=depth,phase_edges=pe,radial_edges_pc=re,los_sign=-1,systemic_velocity_kms=3,chunk_size=2,pair_budget=1,thermal=False,kplot_edges_kms=[.01,10,1000]).arrays
    h,v=[j for j in range(3) if 'xyz'[j]!=axis]; d='xyz'.index(axis)
    W=np.zeros(shape); M=np.full(shape,np.nan); S=np.full(shape,np.nan)
    pos=np.array(c.position_cm).T; wid=np.array(c.width_cm).T; vv=-np.array(c.velocity_cm_s)[d]/1e5-3
    # Independent brute-force rectangular overlaps, then two-pass weighted moments.
    ws=np.stack([c.cell_volume,c.mass_density*c.cell_volume,rs[0].contribution*c.cell_volume,rs[1].contribution*c.cell_volume])
    shell=np.searchsorted(re,np.linalg.norm(pos/PC,axis=1),side='right'); phase=np.searchsorted(pe,c.temperature,side='right')
    for j,ir,ip,iy,ix in np.ndindex(shape):
        bounds={h:(he[ix],he[ix+1]),v:(ve[iy],ve[iy+1]),d:depth}
        frac=np.ones(len(pos))
        for k,(lo,hi) in bounds.items(): frac*=np.maximum(0,np.minimum(hi,pos[:,k]+wid[:,k]/2)-np.maximum(lo,pos[:,k]-wid[:,k]/2))/wid[:,k]
        weight=ws[j]*frac*((shell==ir)&(phase==ip)); w=weight.sum(); W[j,ir,ip,iy,ix]=w
        if w>0:
            M[j,ir,ip,iy,ix]=(weight*vv).sum()/w
            S[j,ir,ip,iy,ix]=np.sqrt((weight*(vv-M[j,ir,ip,iy,ix])**2).sum()/w)
    np.testing.assert_allclose(a['pixel_weight'],W,rtol=2e-14,atol=0)
    np.testing.assert_allclose(a['pixel_velocity_offset_kms'],M,rtol=1e-13,atol=1e-12,equal_nan=True)
    np.testing.assert_allclose(a['pixel_bulk_sigma_kms'],S,rtol=1e-12,atol=1e-12,equal_nan=True)
    np.testing.assert_allclose(a['phase_shell_weight'][0],a['phase_shell_weight'][1]+a['phase_shell_spatial_lost_weight'],rtol=2e-14)
    np.testing.assert_allclose(a['phase_shell_weight'][1],W.sum(axis=(-2,-1)),rtol=2e-14)
    np.testing.assert_allclose(a['phase_shell_status_volume_cm3'].sum(axis=-1),np.broadcast_to(a['phase_shell_hydro_volume_cm3'][:,None],(2,2,3,3)),rtol=1e-14)


def test_status_selection_and_unknown_power():
    c=cells([[.5,y,.5] for y in [.5,1.5,2.5,3.5,4.5]],[[0,0,0]]*5,[100.,1e4,1e5,1e6,1e9],[1e-26]*5)
    r=selected(c,[0,0,2,0,0],[0,1,1,2,3]); s=selected(c,[0,1,0,3,0],[2,1,0,1,3],ion='o_6',wavelength=1031.912)
    a=synth.phase_kinematics([(r,s)],**simple_kw(reference_scope='common-selected',phase_edges=[1e4,1e5,1e6],thermal=False)).arrays
    # Common reference excludes cells 0 and 2, not unsupported temperatures.
    assert a['source_weight'][0].sum()==pytest.approx(3*PC**3)
    assert a['source_weight'][2].sum()==pytest.approx(2.)
    assert a['source_weight'][3].sum()==pytest.approx(4.)
    assert a['phase_shell_cells'].sum()==5
    np.testing.assert_array_equal(a['phase_shell_status_cells'][0].sum(axis=(0,1)),[1,2,1,1,0,0])
    assert a['phase_shell_positive_cells'][0].sum()==1 and a['phase_shell_zero_calculated_cells'][0].sum()==1
    assert a['phase_shell_positive_cells'][1].sum()==2
    assert np.isnan(a['pixel_centroid_kms'][a['pixel_weight']==0]).all()
    assert np.all(a['kplot_bulk_pixel_counts']==0) # exactly zero shift/dispersion
    np.testing.assert_array_equal(a['kplot_bulk_zero_pixels'],a['kplot_bulk_outside_pixels'])
    np.testing.assert_allclose(a['kplot_bulk_outside_weight'],a['aperture_weight'])


def test_phase_radial_boundaries_and_histogram_outside():
    c=cells([[0,0,0],[1,0,0],[2,0,0],[3,0,0]],[[10,0,0],[-20,0,0],[40,0,0],[50,0,0]],[100.,1e4,1e5,1e6],[1e-26,2e-26,3e-26,4e-26]); r=selected(c,[1,2,3,4])
    a=synth.phase_kinematics([(r,)],**simple_kw(horizontal_edges_cm=np.array([-1,4])*PC,vertical_edges_cm=np.array([-1,1])*PC,
        phase_edges=[1e4,1e5],radial_edges_pc=[1,2],temperature_edges_K=[100.,1e4,1e5],density_edges_g_cm3=[1e-26,2e-26,3e-26],radius_hist_edges_pc=[0.,1.,2.,3.],radial_velocity_edges_kms=[-100.,0.,50.])).arrays
    np.testing.assert_array_equal(a['phase_shell_cells'],[[1,0,0],[0,1,0],[0,0,2]])
    expected=np.histogram2d(c.temperature,c.mass_density,bins=([100.,1e4,1e5],[1e-26,2e-26,3e-26]),weights=[1,2,3,4])[0]
    np.testing.assert_allclose(a['hist_temperature_density'][0,2],expected)
    assert a['hist_temperature_density_outside_weight'][0,2]==pytest.approx(4.)
    assert a['hist_radius_radial_velocity'][0,2].sum()==pytest.approx(10.) # r=0 and inclusive final edge


def test_streamed_stable_narrow_velocity_and_chunk_invariance():
    velocities=np.array([1e5,1e5+.001,1e5-.001,1e5+.002,1e5-.002]); powers=np.array([1.,2.,3.,4.,5.])
    c=cells([[.5,y+.5,.5] for y in range(5)],[[0,v,0] for v in velocities],[2e4]*5,[1e-26]*5)
    def stream(size):
        start=0
        for ch in synth.iter_cell_chunks(c,chunk_size=size):
            n=len(ch.temperature); yield (selected(ch,powers[start:start+n]),); start+=n
    kw=simple_kw(thermal=False)
    whole=synth.phase_kinematics(stream(5),**kw).arrays
    split=synth.phase_kinematics(stream(1),**kw).arrays
    mean=np.sum(powers.astype(np.longdouble)*velocities.astype(np.longdouble))/powers.sum()
    sigma=np.sqrt(np.sum(powers*(velocities.astype(np.longdouble)-mean)**2)/powers.sum())
    assert whole['aperture_bulk_sigma_kms'][2,0,0]==pytest.approx(float(sigma),rel=1e-8)
    assert split['aperture_bulk_sigma_kms'][2,0,0]==pytest.approx(float(sigma),rel=1e-8)
    np.testing.assert_allclose(whole['phase_shell_weight'],split['phase_shell_weight'],rtol=1e-14)
    np.testing.assert_allclose(whole['pixel_centroid_kms'],split['pixel_centroid_kms'],atol=1e-9,rtol=0)
    c.velocity_cm_s=tuple(np.full(5,1e5*1e5) for _ in range(3))
    coherent=synth.phase_kinematics(stream(2),**kw).arrays
    assert np.all(coherent['pixel_bulk_sigma_kms']==0)


def test_delta_ppv_moment_parity():
    c=cells([[.5,.5,.5],[.5,1.5,.5]],[[0,-10,0],[0,30,0]],[2e4,3e4],[1e-26,2e-26]); r=selected(c,[1,3])
    kw=simple_kw(thermal=False); a=synth.phase_kinematics([(r,)],**kw).arrays
    q=synth.ppv_amr(c,[-20,0,20,40],r.contribution,axis='y',horizontal_edges_cm=kw['horizontal_edges_cm'],vertical_edges_cm=kw['vertical_edges_cm'],ion='O III',wavelength=5008.239)
    m=synth.moment_maps(q)
    np.testing.assert_allclose(a['pixel_weight'][2,0,0],m.moment0)
    np.testing.assert_allclose(a['pixel_centroid_kms'][2,0,0],m.moment1)
    np.testing.assert_allclose(a['pixel_bulk_sigma_kms'][2,0,0],m.moment2)


def test_clipping_and_invalid_options():
    c=cells([[.5,.5,.5]],[[0,10,0]],[10.],[1e-26]); r=selected(c,[1],[4])
    with pytest.raises(ValueError,match='clipped'): synth.phase_kinematics([(r,)],**simple_kw())
    for extra in (dict(max_output_bytes=1),dict(reference_scope='bad'),dict(kplot_edges_kms=[0,1]),dict(radial_edges_pc=[2,1]),dict(los_sign=0),dict(systemic_velocity_kms=np.nan)):
        with pytest.raises(ValueError): synth.phase_kinematics([(r,)],**simple_kw(thermal=False,**extra))
    with pytest.raises(ValueError,match='No input'): synth.phase_kinematics([],**simple_kw())
    a=synth.phase_kinematics([(r,)],**simple_kw(thermal=False)).arrays
    assert a['aperture_weight'][2,0,0]==pytest.approx(1.)
    assert a['aperture_line_sigma_kms'][2,0,0]==0


def test_store_npz_and_replot(tmp_path):
    pytest.importorskip('h5py'); pytest.importorskip('matplotlib').use('Agg')
    from chianti_tools.synth.kinematics_plot import plot_kinematics
    c=cells([[.5,.5,.5],[.5,1.5,.5]],[[0,-10,0],[0,30,0]],[1e4,2e4],[1e-26,2e-26]); r=selected(c,[1,3]); s=selected(c,[0,2],ion='n_2',wavelength=6585.27)
    store=tmp_path/'lines.h5'; synth.write_multiline_store(store,[c],lambda chunk:(r,s))
    progress=[]; p=synth.phase_kinematics(synth.iter_multiline_store(store,chunk_size=1),**simple_kw(progress=progress.append))
    assert progress==[1,2]
    path=tmp_path/'result.npz'; synth.write_kinematics_npz(path,p)
    with pytest.raises(FileExistsError): synth.write_kinematics_npz(path,p)
    with np.load(path,allow_pickle=False) as d:
        assert json.loads(str(d['metadata_json']))['schema']=='chianti-tools-phase-kinematics-v1'
        np.testing.assert_array_equal(d['phase_shell_weight'],p.arrays['phase_shell_weight'])
        plot_kinematics(d,tmp_path/'plot',weight_indices=[2],ratio=(0,1),products=('phase','kplot'),min_pixel_fraction=.001,dispersion='line',dpi=60,formats=('png',))
    for suffix in ('temperature_density','temperature_pressure','radius_radial_velocity','ratio_0_1','kplot_2'):
        assert (tmp_path/f'plot_{suffix}.png').stat().st_size>100


def test_native_footprint_parity():
    status=synth.native_synth_status()
    if not status['available']: pytest.skip('Optional synthesis library not built')
    c=cells([[.5,.5,.5],[1.5,.5,.5]],[[0,20,0],[0,-30,0]],[1e4,2e4],[1e-26,2e-26]); r=selected(c,[1,3])
    kw=simple_kw(horizontal_edges_cm=np.linspace(-.1,2.1,13)*PC,vertical_edges_cm=np.linspace(-.1,1.1,7)*PC,pair_budget=3)
    a=synth.phase_kinematics([(r,)],**kw).arrays
    b=synth.phase_kinematics([(r,)],**kw,backend='cpp',threads=2 if status['openmp'] else 1).arrays
    for key in ('pixel_weight','pixel_centroid_kms','pixel_bulk_sigma_kms','pixel_line_sigma_kms','phase_shell_weight'):
        np.testing.assert_allclose(a[key],b[key],rtol=1e-12,atol=1e-10,equal_nan=True)


def test_make_synth_mode_switch_dry_run():
    if not shutil.which('make'): pytest.skip('GNU Make not available')
    cpp=Path(synth.__file__).resolve().parents[1]/'cpp'
    def run(mode): return subprocess.check_output(['make','-n','-C',str(cpp),'synth',f'OPENMP={mode}'],text=True)
    assert 'ct_synth_backend.cpp' in run(0) and '-fopenmp' not in run(0)
    assert 'ct_synth_backend.cpp' in run(1) and '-fopenmp' in run(1)
    assert 'ct_synth_backend.cpp' in run(0) # already phony, mode switches always rebuild
