"""Native M12.3 kernels: supplied-state tests, no equilibrium/transport."""
from pathlib import Path
import numpy as np
import pytest
from chianti_tools import rt,pie
from chianti_tools.rt.sed import EV_ERG

ROOT=Path(__file__).resolve().parents[1]

@pytest.fixture(scope='module')
def data():
    return rt.PhotoCrossSections(ROOT/'atomic')

@pytest.fixture(scope='module')
def native():
    s=rt.native_rt_status()
    if 'verner_cross_sections' not in s.get('capabilities',[]): pytest.skip('make rt OPENMP=1 first')
    return s

@pytest.fixture(scope='module')
def kernels(data,native):
    layout=rt.IonLayout((1,2,8,14,26))
    grid=rt.EnergyGrid.logarithmic(1,1e5,64,thresholds_eV=data.thresholds(layout))
    return data.kernels(layout,grid)

def test_full_bound_stage_coverage(data):
    assert len(data._partial)==465
    assert sum(map(len,data._partial.values()))==1696
    assert len(data._total)==185
    edges=data.thresholds(rt.IonLayout(tuple(range(1,31))))
    assert np.all(np.diff(edges)>0)
    assert 13.6 in edges and 50000 in edges

@pytest.mark.parametrize('model',['hybrid','subshell'])
def test_all_stages_against_legacy_point_fits(data,native,model):
    # Independent existing scalar implementations; not an experiment or CIE test.
    total=pie.parse_v96(ROOT/'atomic/photo/verner96/photo.dat')
    partial={}
    for row in pie.parse_v95(ROOT/'atomic/photo/verner95/table1.dat'):
        partial.setdefault((row.Z,row.N),[]).append(row)
    e=np.geomspace(1,1e5,81)
    for z in range(1,31):
        for q in range(z):
            key=z,z-q; row=total.get(key) if model=='hybrid' else None
            expected=[]; heat=[]
            for energy in e:
                if row is not None and energy<row.Emax:
                    s=pie.sigma_1996(energy,row); h=s*max(energy-row.Eth,0)*EV_ERG
                else:
                    vals=[(pie.sigma_1995(energy,p),p.Eth) for p in partial[key]]
                    s=sum(v for v,_ in vals); h=sum(v*max(energy-t,0)*EV_ERG for v,t in vals)
                expected.append(s); heat.append(h)
            s,h=data.evaluate(z,q,e,model=model)
            np.testing.assert_allclose(s,expected,rtol=2e-13,atol=0)
            np.testing.assert_allclose(h,heat,rtol=2e-13,atol=0)
            assert np.all(h<=s*e*EV_ERG*(1+1e-14))
        s,h=data.evaluate(z,z,e,model=model)
        assert not s.any() and not h.any()

def test_hydrogen_threshold(data,native):
    e=[13.59,13.6,20.,100.,1000.]
    s,h=data.evaluate(1,0,e)
    assert s[0]==h[0]==h[1]==0
    assert s[1]==pytest.approx(6.34629636e-18,rel=1e-8)
    assert np.all(np.diff(s[1:])<0)
    np.testing.assert_allclose(h,s*np.maximum(np.asarray(e)-13.6,0)*EV_ERG)

def test_hybrid_switch_not_smoothed(data,native):
    row=data._total[14,3]; edge=row[1]
    e=np.array([np.nextafter(edge,0),edge,np.nextafter(edge,np.inf)])
    s,h=data.evaluate(14,3,e)
    p,_=data.evaluate(14,3,e,model='subshell')
    assert s[0]==pytest.approx(p[0],rel=1e-12)
    assert s[1]>80*s[0]  # true inner-shell edge, not a fit mismatch
    np.testing.assert_array_equal(s[1:],p[1:])

@pytest.mark.parametrize('args',[(1,0,[0.]),(1,0,[100001.]),(1,0,[np.nan]),(31,0,[20.]),(8,9,[20.]),(1,True,[20.])])
def test_bad_inputs(data,args):
    with pytest.raises(ValueError): data.evaluate(*args)

def test_missing_stage(data,tmp_path,native):
    for version,name in [('95','table1.dat'),('96','photo.dat')]:
        p=tmp_path/'photo'/f'verner{version}'/name;p.parent.mkdir(parents=True)
        rows=(ROOT/'atomic/photo'/f'verner{version}'/name).read_text().splitlines()
        p.write_text('\n'.join(r for r in rows if r.split()[:2]!=['1','1'])+'\n')
    missing=rt.PhotoCrossSections(tmp_path)
    with pytest.raises(ValueError,match='missing subshell'): missing.evaluate(1,0,[20.])

def test_grid_alignment(data,native):
    l=rt.IonLayout((1,))
    with pytest.raises(ValueError,match='thresholds'): data.kernels(l,rt.EnergyGrid([1,100]))
    with pytest.raises(ValueError,match='100 keV'): data.kernels(l,rt.EnergyGrid([1,1e6]))
    k=data.kernels(l,rt.EnergyGrid([1,13.6,20,100])); assert k.sigma_cm2.shape==(2,3)
    assert not k.sigma_cm2[1].any()
    with pytest.raises(ValueError): k.rates(rt.RadiationField([1,13.6,20,101],[[1,2,3]]))

def test_opacity_rates_volume_and_threads(kernels,native):
    k=kernels; l=k.layout; rng=np.random.default_rng(1234); nc=256; ng=len(k.grid.edges_eV)-1
    a=np.r_[1.,10**rng.uniform(-5,-1,len(l.atomic_numbers)-1)]; nh=10**rng.uniform(-8,8,nc); nh[0]=0
    f=rng.random((nc,l.nstages)); av=np.empty(l.nstages)
    for i,z in enumerate(l.atomic_numbers):
        sl=slice(l.offsets[i],l.offsets[i+1]); f[:,sl]/=f[:,sl].sum(1,keepdims=True); av[sl]=a[i]
    state=rt.PlasmaState(l,np.full(nc,1e4),nh,a,f)
    phi=10**rng.uniform(0,15,(nc,ng)); phi[1]=0
    field=rt.RadiationField(k.grid.edges_eV,phi)
    den=nh[:,None]*a.repeat(np.diff(l.offsets))*f
    op=k.opacity(state); r,h=k.rates(field); ar,ah=k.volume_rates(state,field)
    np.testing.assert_allclose(op,den@k.sigma_cm2,rtol=5e-14,atol=0)
    np.testing.assert_allclose(r,phi@k.sigma_cm2.T,rtol=5e-14,atol=0)
    np.testing.assert_allclose(h,phi@k.primary_excess_erg_cm2.T,rtol=5e-14,atol=0)
    np.testing.assert_allclose(ar,np.sum(r*den,axis=1),rtol=5e-14,atol=0)
    np.testing.assert_allclose(ah,np.sum(h*den,axis=1),rtol=5e-14,atol=0)
    np.testing.assert_allclose(ar,np.sum(op*phi,axis=1),rtol=5e-14,atol=0)
    assert not op[0].any() and not r[1].any() and ar[0]==ah[0]==ar[1]==ah[1]==0
    if native['openmp']:
        for t in [2,4,8]:
            np.testing.assert_array_equal(k.opacity(state,threads=t),op)
            np.testing.assert_array_equal(k.rates(field,threads=t),(r,h))
            np.testing.assert_array_equal(k.volume_rates(state,field,threads=t),(ar,ah))
    else:
        with pytest.raises(ValueError,match='code 2'): k.rates(field,threads=2)
    with pytest.raises(ValueError): k.volume_rates(state,rt.RadiationField(k.grid.edges_eV,phi[:1]))
    with pytest.raises(ValueError): k.opacity(rt.PlasmaState(rt.IonLayout((1,)),[1e4],[1],[1],[[1,0]]))
    for threads in [0,True,1025]:
        with pytest.raises(ValueError): k.rates(field,threads=threads)

def test_linear_scaling(data,native):
    l=rt.IonLayout((1,)); g=rt.EnergyGrid.logarithmic(13.6,100,128)
    k=data.kernels(l,g); sed=rt.SED.powerlaw(13.6,100,-1,luminosity_erg_s=1e40)
    phi=rt.PointSource(sed).thin_field([[1,0,0],[10,0,0]],g)
    r,h=k.rates(phi); np.testing.assert_allclose(r[0],100*r[1]); np.testing.assert_allclose(h[0],100*h[1]); assert r[0,0]>0
    state=rt.PlasmaState(l,[1e4,1e4],[10,20],[1],[[1,0],[1,0]])
    np.testing.assert_allclose(k.opacity(state),np.array([[10],[20]])*k.sigma_cm2[0])

def test_chianti_cleanup_restore(tmp_path):
    from chianti_tools.io import clean_chianti_folder
    src=tmp_path/'full';dst=tmp_path/'clean';src.mkdir();dst.mkdir()
    for p in [src,dst]: (p/'VERSION').write_text('11.0.2\n')
    for rel in ['o/o_3/o_3.diparams','o/o_3/o_3.rrparams','o/o_3/o_3.trparams','o/o_3/o_3.drparams','ip/chianti.ip']:
        p=src/rel;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(rel)
    p=src/'o/o_3/o_3.unused';p.write_text('remove')
    inv=rt.inventory_chianti_rates(src);assert len(inv['files'])==5
    clean_chianti_folder(src,yes=True);assert not p.exists();assert rt.inventory_chianti_rates(src)==inv
    r=rt.restore_chianti_rates(src,dst);assert len(r['missing'])==5 and not r['copied']
    assert not (dst/'ip').exists()
    r=rt.restore_chianti_rates(src,dst,dry_run=False);assert len(r['copied'])==5
    assert rt.inventory_chianti_rates(dst)==inv
    assert not rt.restore_chianti_rates(src,dst,dry_run=False)['copied']
    (dst/'ip/chianti.ip').write_text('conflict')
    with pytest.raises(ValueError,match='conflicting'): rt.restore_chianti_rates(src,dst,dry_run=False)
    (dst/'VERSION').write_text('other')
    with pytest.raises(ValueError,match='version'): rt.restore_chianti_rates(src,dst)


def test_energy_moment_constant_cross_section(native):
    # Artificial one-group cross section constant across the bin: the moment
    # formulation exactly integrates the linear excess energy (not a Verner fit).
    l=rt.IonLayout((1,)); g=rt.EnergyGrid([13.6,20.]);mid=np.sqrt(13.6*20)
    s=np.array([[1e-18],[0.]])
    k=rt.SpectralKernels(l,g,s,s*(mid-13.6)*EV_ERG,'subshell')
    sed=rt.SED.powerlaw(13.6,20,-20,luminosity_erg_s=1e40)
    src=rt.PointSource(sed); fm=src.thin_field([[1,0,0]],g,include_energy=True)
    r,h=k.rates(fm)
    expected=s[0,0]*(fm.energy_intensity_erg_cm2_s[0,0]-13.6*EV_ERG*fm.photon_intensity_cm2_s[0,0])
    assert h[0,0]==pytest.approx(expected,rel=1e-13,abs=0.)
    assert not np.isclose(k.rates(src.thin_field([[1,0,0]],g))[1][0,0],expected,rtol=1e-2,atol=0.)
    state=rt.PlasmaState(l,[1e4],[100.],[1.],[[1.,0.]])
    vr,vh=k.volume_rates(state,fm); np.testing.assert_allclose(vh,100*h[:,0],rtol=1e-13,atol=0.)
    np.testing.assert_allclose(vr,100*r[:,0],rtol=1e-13,atol=0.)


def test_moment_batch(kernels,native):
    k=kernels;g=k.grid;layout=k.layout;nc=17;rng=np.random.default_rng(15)
    phi=rng.uniform(0,1e12,(nc,len(g.edges_eV)-1));phi[0]=0
    e=g.edges_eV; mean=e[:-1]+rng.random(phi.shape)*np.diff(e)
    en=phi*mean*EV_ERG;field=rt.RadiationField(e,phi,en)
    f=np.zeros((nc,layout.nstages));f[:,np.asarray(layout.offsets[:-1])]=1
    a=np.r_[1.,np.full(len(layout.atomic_numbers)-1,.01)];nh=np.arange(nc,dtype=float)
    state=rt.PlasmaState(layout,np.full(nc,1e4),nh,a,f);den=nh[:,None]*a.repeat(np.diff(layout.offsets))*f
    r,h=k.rates(field);ar,ah=k.volume_rates(state,field)
    np.testing.assert_allclose(r,phi@k.sigma_cm2.T,rtol=5e-14,atol=0)
    ref=phi@k.primary_excess_lower_erg_cm2.T+np.maximum(en-phi*e[:-1]*EV_ERG,0)@k.sigma_cm2.T
    np.testing.assert_allclose(h,ref,rtol=5e-14,atol=0)
    np.testing.assert_allclose(ar,np.sum(den*r,axis=1),rtol=5e-14,atol=0)
    np.testing.assert_allclose(ah,np.sum(den*h,axis=1),rtol=5e-14,atol=0)
    if native['openmp']:
        for t in [2,4,8]:
            np.testing.assert_array_equal(k.rates(field,threads=t),(r,h))
            np.testing.assert_array_equal(k.volume_rates(state,field,threads=t),(ar,ah))


@pytest.mark.parametrize('phi,en', [([[1.]],[[0.]]),([[0.]],[[1.]]),([[1.]],[[1e-8]]),([[1.]],[[1e-14]]),([[1.]],[[np.nan]]),([[1.]],[[1.,2.]])])
def test_invalid_energy_moments(phi,en):
    with pytest.raises(ValueError): rt.RadiationField([13.6,20],phi,en)
