import numpy as np
import pytest
from chianti_tools import synth
from test_synth_multiresolution import mixed,cells
from test_synth_projection import fixture

@pytest.mark.parametrize("axis",list("xyz"))
@pytest.mark.parametrize("fwhm",[0.,1.5])
def test_independent_oracle(axis,fwhm):
    from math import erf,sqrt
    if fwhm: pytest.importorskip("scipy")
    c=mixed()
    n=len(c.cell_volume)
    c.velocity_cm_s=tuple(np.linspace(-2,2,n)*1e5 for _ in range(3))
    eps=np.arange(n)+1.
    he=np.array([-.1,.2,.9,1.4,2.1]); ve=np.array([.1,.8,1.2,1.9])
    edges=np.array([-1.5,-.4,.4,2.]); depth=(.2,1.8)
    q=synth.ppv_amr(c,edges,eps,ion="O III",wavelength=5008.24,axis=axis,
        horizontal_edges_cm=he,vertical_edges_cm=ve,depth_cm=depth,los_sign=-1,
        instrumental_fwhm_kms=fwhm,chunk_size=2,pair_budget=1)
    d="xyz".index(axis); h,v=[i for i in range(3) if i!=d]
    ref=np.zeros_like(q.luminosity_cube)
    for k,j,i in np.ndindex(ref.shape):
        for a in range(n):
            bounds={h:(he[i],he[i+1]),v:(ve[j],ve[j+1]),d:depth}
            dv=np.prod([max(0,min(bounds[b][1],c.position_cm[b][a]+c.width_cm[b][a]/2)-
                max(bounds[b][0],c.position_cm[b][a]-c.width_cm[b][a]/2)) for b in range(3)])
            speed=-c.velocity_cm_s[d][a]/1e5
            if fwhm:
                sig=fwhm/np.sqrt(8*np.log(2))
                f=(erf((edges[k+1]-speed)/(sqrt(2)*sig))-erf((edges[k]-speed)/(sqrt(2)*sig)))/2
            else: f=float(edges[k]<=speed and (speed<edges[k+1] or k==len(edges)-2 and speed==edges[-1]))
            ref[k,j,i]+=eps[a]*dv*f
    np.testing.assert_allclose(q.luminosity_cube,ref,rtol=1e-10,atol=1e-14)
    assert q.total_luminosity+q.lost_luminosity==pytest.approx(q.input_luminosity,rel=1e-13)
    m=synth.project_amr(c,eps,axis=axis,horizontal_edges_cm=he,vertical_edges_cm=ve,depth_cm=depth)
    assert q.sky_luminosity==pytest.approx(m.total_luminosity)
    assert q.spatial_lost_luminosity==pytest.approx(m.lost_luminosity)
    np.testing.assert_allclose(q.surface_brightness*q.pixel_area_cm2*4*np.pi,ref,rtol=1e-10,atol=1e-14)

@pytest.mark.parametrize("thermal",[False,True])
def test_uniform_parity(thermal):
    if thermal: pytest.importorskip("scipy")
    line=fixture()
    c=line.plasma.cells
    c.velocity_cm_s=tuple(np.linspace(-40,40,len(c.cell_volume))*1e5 for _ in range(3))
    edges=np.linspace(-50,50,17)
    old=synth.ppv(line,edges,axis="y",thermal=thermal)
    new=synth.ppv_amr(line,edges,axis="y",thermal=thermal,
        horizontal_edges_cm=old.horizontal_edges_cm,vertical_edges_cm=old.vertical_edges_cm)
    np.testing.assert_allclose(new.luminosity_cube,old.luminosity_cube,rtol=1e-13,atol=0)
    np.testing.assert_allclose(new.profile().luminosity,old.profile().luminosity,rtol=1e-13)
    np.testing.assert_allclose(new.pv().luminosity,old.pv().luminosity,rtol=1e-13)

def test_disk_replay_and_fits(tmp_path):
    fits=pytest.importorskip("astropy.io.fits")
    c=mixed(); e=np.arange(5)+1.
    edges=np.linspace(0,2,5); vel=[-1.,0.,1.]
    kw=dict(ion="O III",wavelength=5008.24,horizontal_edges_cm=edges,vertical_edges_cm=edges)
    path=tmp_path/"cube"
    q=synth.ppv_amr(synth.iter_emissivity(c,lambda b:np.ones(len(b.cell_volume)),chunk_size=2),
        vel,output_dir=path,max_cube_bytes=1,**kw)
    assert isinstance(q.luminosity_cube,np.memmap) and not q.luminosity_cube.flags.writeable
    r=synth.load_amr_ppv(path)
    np.testing.assert_array_equal(r.luminosity_cube,q.luminosity_cube)
    m=synth.project_amr(c,np.ones(5),horizontal_edges_cm=edges,vertical_edges_cm=edges)
    np.testing.assert_allclose(q.luminosity_map,m.luminosity_map)
    np.testing.assert_allclose(synth.moment_maps(q).moment0,m.luminosity_map)
    np.testing.assert_allclose(q.pv().luminosity.sum(axis=1),q.profile().luminosity)
    for kind in ("velocity","wavelength","energy"):
        p=tmp_path/(kind+".fits")
        synth.write_fits(q,p,spectral_axis=kind)
        with fits.open(p) as f:
            a=f["LUMINOSITY"].data
            np.testing.assert_array_equal(a,q.luminosity_cube[::-1] if kind=="energy" else q.luminosity_cube)
            assert f["SCI"].header["SPATLOSS"]==q.spatial_lost_luminosity
    with pytest.raises(FileExistsError): synth.ppv_amr(c,vel,e,output_dir=path,**kw)
    with pytest.raises(ValueError): synth.ppv_amr(c,vel,e,max_cube_bytes=1,**kw)

def test_atomic_failure_and_tiny_spectral_loss(tmp_path):
    c=cells([[0,0,0],[1,0,0]],[[1,1,1],[2,1,1]])
    c.velocity_cm_s=(np.zeros(2),np.zeros(2),np.array([0.,1e7]))
    kw=dict(ion="O III",wavelength=5008.24,horizontal_edges_cm=[0,2],vertical_edges_cm=[0,1])
    q=synth.ppv_amr(c,[-1,1],[1e30,1.],**kw)
    assert q.total_luminosity==1e30 and q.spectral_lost_luminosity==1.
    def fail():
        yield c,np.ones(2)
        raise RuntimeError("failure")
    p=tmp_path/"bad"
    with pytest.raises(RuntimeError): synth.ppv_amr(fail(),[-1,1],output_dir=p,**kw)
    assert not list(tmp_path.iterdir())
