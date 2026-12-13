"""Manufactured node assembly and explicit masks; live CHIANTI is separate."""
from dataclasses import replace
from types import SimpleNamespace
from pathlib import Path
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.cooling_table import WARM_LAYOUT, _merge_sources

L=WARM_LAYOUT
T=np.geomspace(1e4,1e8,801)
N=L.nstages

@pytest.fixture
def components():
    neutral=np.array(L.offsets[:-1]); bare=np.array(L.offsets[1:])-1
    c=np.broadcast_to(np.arange(1,4)*1e-24,(len(T),N,3)).copy(); c[:,bare]=0
    missing=np.zeros(N,bool); missing[0]=True; c[:,0,0]=0
    partial=np.zeros(N,bool); partial[2]=True
    rr=np.ones((len(T),N))*1e-25; rr[:,neutral]=0
    dr=rr*2; dr[:,bare]=0
    tr=np.zeros(N,bool); tr[4]=True; rr[:,4]=dr[:,4]=0
    moment=np.zeros((N,2),bool);moment[4]=True
    b=SimpleNamespace(layout=L,temperature_K=T,coefficients=c,missing_cel=missing,partial_cel=partial,density_cm3=None,source_sha256={'a':'a'*64})
    r=rt.RecombinationThermalCoefficients(L,T,rr.copy(),dr.copy(),rr,dr,tr,moment,{'b':'b'*64},{})
    class Continuum:
        source_sha256={'c':'c'*64}
        def apply_mao(self,r,*,unavailable):
            assert unavailable=='derivative';used=r.rr_loss>0
            return replace(r,rr_loss=r.rr_loss*3),used
        def gaunt_factor(self,layout,t,*,outside,method):
            assert layout==L and outside=='clip' and method=='sutherland'
            return np.full((len(t),N),1.2),np.zeros((len(t),N),bool)
    return b,r,Continuum()


def test_six_process_exact_nodes(components):
    b,r,c=components; table=rt.assemble_modern_cooling_nodes(b,r,c)
    assert table.coefficients.shape==(801,112,6) and table.coefficients.nbytes==4306176
    assert table.processes==('cel','di','ea','rr','dr','ff')
    np.testing.assert_array_equal(table.coefficients[:,:,:3],b.coefficients)
    np.testing.assert_array_equal(table.coefficients[:,:,3],r.rr_loss*3)
    np.testing.assert_array_equal(table.coefficients[:,:,4],r.dr_loss)
    np.testing.assert_array_equal(table.coefficients[:,:,5],rt.free_free_coefficients(L,T,gaunt_factor=1.2))
    assert set(table.source_sha256)=={'a','b','c'}


def test_input_ownership(components):
    b,r,c=components; table=rt.assemble_modern_cooling_nodes(b,r,c)
    b.coefficients[:]=0; b.missing_cel[:]=False
    assert table.coefficients[:,:,1].any() and table.missing_cel[0]
    with pytest.raises(ValueError):table.coefficients[0,0,0]=1
    with pytest.raises(TypeError):table.source_sha256['d']='x'


@pytest.mark.parametrize('invalid',['temperature','density','layout'])
def test_input_contract(components,invalid):
    b,r,c=components
    if invalid=='temperature': r=replace(r,temperature_K=T*1.01)
    elif invalid=='density': b.density_cm3=100.
    else:b.layout=rt.IonLayout((1,))
    with pytest.raises(ValueError,match='matching'):rt.assemble_modern_cooling_nodes(b,r,c)


@pytest.mark.parametrize('invalid',['negative','nonfinite','bare_cel','neutral_rr','missing_cel','override_rr','bad_mask','near_duplicate'])
def test_node_guards(components,invalid):
    table=rt.assemble_modern_cooling_nodes(*components); a=table.coefficients.copy()
    if invalid=='negative':a[0,0,1]=-1
    elif invalid=='nonfinite':a[0,0,1]=np.nan
    elif invalid=='bare_cel':a[0,1,0]=1
    elif invalid=='neutral_rr':a[0,0,3]=1
    elif invalid=='missing_cel':a[0,0,0]=1
    elif invalid=='override_rr':a[0,4,3]=1
    elif invalid=='bad_mask':
        with pytest.raises(ValueError):replace(table,missing_cel=table.missing_cel.astype(int))
        return
    else:
        t=T.copy();t[1]=np.nextafter(t[0],np.inf)
        with pytest.raises(ValueError):replace(table,temperature_K=t)
        return
    with pytest.raises(ValueError):replace(table,coefficients=a)


def test_conflicting_provenance():
    with pytest.raises(ValueError,match='conflicting'):_merge_sources({'a':'a'*64},{'a':'b'*64})
    with pytest.raises(ValueError):_merge_sources({'../a':'a'*64})


def test_live_preparation_fails_closed(tmp_path):
    (tmp_path/'VERSION').write_text('10.0')
    with pytest.raises(ValueError,match='11.0.2'):rt.prepare_modern_cooling_nodes(tmp_path)
