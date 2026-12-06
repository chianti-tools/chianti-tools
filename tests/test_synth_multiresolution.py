import numpy as np
import pytest
from chianti_tools import synth

def cells(lo,hi):
    lo,hi=np.array(lo,dtype=float),np.array(hi,dtype=float)
    w=hi-lo
    n=len(w)
    return synth.HydroCells(tuple(((lo+hi)/2).T),tuple(w.T),
        (np.zeros(n),)*3,np.ones(n),np.ones(n),np.ones(n),w.prod(axis=1),0.,"test",.61)

def mixed():
    lo=[[0,0,0]]; hi=[[1,2,2]]
    for y in (0,1):
        for z in (0,1):
            lo.append([1,y,z]); hi.append([2,y+1,z+1])
    return cells(lo,hi)

@pytest.mark.parametrize("axis",list("xyz"))
@pytest.mark.parametrize("budget",[1,7,1000])
def test_oracle(axis,budget):
    c=mixed()
    e=np.array([1e-30,1.,3.,5.,1e30])
    he=np.array([-.1,.15,.9,1.25,2.1])
    ve=np.array([.12,.8,1.15,1.47])
    depth=(.2,1.8)
    m=synth.project_amr(c,e,axis=axis,horizontal_edges_cm=he,
                        vertical_edges_cm=ve,depth_cm=depth,pair_budget=budget,chunk_size=2)
    d="xyz".index(axis); h,v=[i for i in range(3) if i!=d]
    expected=np.zeros((len(ve)-1,len(he)-1))
    V=np.zeros_like(expected)
    for k,j in np.ndindex(expected.shape):
        for i in range(e.size):
            bounds={h:(he[j],he[j+1]),v:(ve[k],ve[k+1]),d:depth}
            lengths=[max(0,min(bounds[a][1],c.position_cm[a][i]+c.width_cm[a][i]/2)-
                max(bounds[a][0],c.position_cm[a][i]-c.width_cm[a][i]/2)) for a in range(3)]
            dv=np.prod(lengths)
            V[k,j]+=dv; expected[k,j]+=dv*e[i]
    np.testing.assert_allclose(m.luminosity_map,expected,rtol=1e-14,atol=0)
    np.testing.assert_allclose(m.volume_map_cm3,V,rtol=1e-14,atol=0)
    assert m.total_luminosity==pytest.approx(m.expected_window_luminosity)
    np.testing.assert_allclose(m.surface_brightness*4*np.pi*m.pixel_area_cm2,expected)

def test_streaming_and_full_coverage():
    c=mixed()
    edges=np.linspace(0,2,14)
    kw=dict(horizontal_edges_cm=edges,vertical_edges_cm=edges,pair_budget=11)
    m=synth.project_amr(c,np.ones(5),**kw)
    np.testing.assert_allclose(m.path_length_cm,2.,rtol=1e-14)
    assert m.total_luminosity==pytest.approx(8)
    a=cells([[0,0,0]],[[1,2,2]])
    b=cells([[1,0,0],[1,0,1],[1,1,0],[1,1,1]],[[2,1,1],[2,1,2],[2,2,1],[2,2,2]])
    q=synth.project_amr(iter([b,a]),lambda c: np.ones(c.cell_volume.shape),**kw)
    np.testing.assert_allclose(q.luminosity_map,m.luminosity_map,rtol=1e-14)
    assert q.cells==5

def test_coarse_single_cell_many_pixels():
    c=cells([[0,0,0]],[[10,10,10]])
    a=np.linspace(0,10,100)
    m=synth.project_amr(c,[2],horizontal_edges_cm=a,vertical_edges_cm=a,pair_budget=7)
    np.testing.assert_allclose(m.column_emissivity,20,rtol=1e-14)
    assert m.total_luminosity==pytest.approx(2000)

def test_no_overlap():
    m=synth.project_amr(mixed(),np.ones(5),horizontal_edges_cm=[3,4],vertical_edges_cm=[0,2])
    assert m.total_luminosity==0 and m.lost_luminosity==8

@pytest.mark.parametrize("kw",[dict(axis="bad"),dict(horizontal_edges_cm=[1,0]),dict(depth_cm=[1,2,3]),dict(pair_budget=0)])
def test_invalid(kw):
    args=dict(horizontal_edges_cm=[0,2],vertical_edges_cm=[0,2]); args.update(kw)
    with pytest.raises(ValueError): synth.project_amr(mixed(),np.ones(5),**args)

def test_invalid_emissivity_and_volume():
    c=mixed()
    kw=dict(horizontal_edges_cm=[0,2],vertical_edges_cm=[0,2])
    with pytest.raises(ValueError): synth.project_amr(c,[-1]*5,**kw)
    c.cell_volume[0]*=2
    with pytest.raises(ValueError): synth.project_amr(c,np.ones(5),**kw)

def test_tiny_loss_with_bright_retained_cell():
    c=cells([[0,0,0],[1,0,0]],[[1,1,1],[2,1,1]])
    m=synth.project_amr(c,[1e30,1],horizontal_edges_cm=[0,1],vertical_edges_cm=[0,1])
    assert m.total_luminosity==1e30
    assert m.lost_luminosity==1

def test_line_emission_uniform_parity():
    from test_synth_projection import fixture
    line=fixture(order=np.random.default_rng(42).permutation(24))
    for axis in "xyz":
        old=synth.project(line,axis=axis)
        new=synth.project_amr(line.plasma.cells,line,axis=axis,
            horizontal_edges_cm=old.horizontal_edges_cm,vertical_edges_cm=old.vertical_edges_cm)
        np.testing.assert_array_equal(new.luminosity_map,old.luminosity_map)
        np.testing.assert_array_equal(new.surface_brightness,old.surface_brightness)
        assert new.lost_luminosity==0
