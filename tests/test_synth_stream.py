import numpy as np
import pytest
from chianti_tools import synth
from test_synth_blackholeweather import snapshot
from test_synth_mesh import make_bin,make_hdf
from test_synth_projection import fixture

def test_bhw_store(snapshot,tmp_path):
    path,rows=snapshot
    store=tmp_path/"emission.h5"
    calls=[]
    def eval_(c):
        calls.append(len(c.cell_volume))
        return c.mass_density
    summary=synth.write_emission_store(store,synth.iter_snapshot(path,chunk_size=3),
        eval_,chunk_size=3,label="density proxy",compression=None)
    assert calls==[3]*5
    assert summary["cells"]==15
    assert summary["mass_g"]==pytest.approx(summary["luminosity_erg_s"])
    actual=list(synth.iter_emission_store(store,chunk_size=7))
    assert [len(e) for c,e in actual]==[7,7,1]
    for k in rows.dtype.names:
        np.testing.assert_array_equal(np.concatenate([c.members[k] for c,e in actual]),rows[k])
    edges=np.linspace(0,2,11)*3.0856775814913673e18
    kw=dict(horizontal_edges_cm=edges,vertical_edges_cm=edges,axis="y")
    m=synth.project_amr(synth.iter_emission_store(store,chunk_size=2),**kw)
    ref=synth.project_amr(synth.iter_snapshot(path,chunk_size=4),lambda c:c.mass_density,**kw)
    np.testing.assert_allclose(m.luminosity_map,ref.luminosity_map,rtol=1e-14)
    with pytest.raises(FileExistsError):
        synth.write_emission_store(store,[],label="overwrite")

@pytest.mark.parametrize("kind,suffix",[("athenapp",".athdf"),("athenapk",".phdf"),("athenak",".bin")])
def test_stream_native(kind,suffix,tmp_path):
    path=tmp_path/("file"+suffix)
    if kind=="athenak": make_bin(path)
    else:
        pytest.importorskip("yt")
        make_hdf(path,kind)
    units=synth.CodeUnits(1,1,1)
    kw=dict(units=units,scalars={"tag":"tracer"})
    eager=synth.read_snapshot(path,**kw)
    chunks=list(synth.iter_snapshot(path,chunk_size=3,**kw))
    assert max(len(c.cell_volume) for c in chunks)==3
    assert synth.validate_leaf_geometry(iter(chunks))["status"]=="PASS"
    key=lambda c:c.grid_id*8+c.local_cell_id
    order=np.argsort(np.concatenate([key(c) for c in chunks]))
    target=np.argsort(key(eager))
    for k in ("mass_density","pressure","temperature","cell_volume","refinement_level"):
        np.testing.assert_array_equal(np.concatenate([getattr(c,k) for c in chunks])[order],getattr(eager,k)[target])
    for k in ("position_cm","width_cm","velocity_cm_s"):
        for i in range(3):
            np.testing.assert_array_equal(np.concatenate([getattr(c,k)[i] for c in chunks])[order],getattr(eager,k)[i][target])
    store=tmp_path/"native.h5"
    synth.write_emission_store(store,iter(chunks),lambda c:c.mass_density,label="proxy",chunk_size=3)
    replay=list(synth.iter_emission_store(store,chunk_size=11))
    np.testing.assert_array_equal(np.concatenate([c.passive_scalars["tag"] for c,e in replay]),
                                  np.concatenate([c.passive_scalars["tag"] for c in chunks]))

def test_failure_atomic(tmp_path):
    c=fixture().plasma.cells
    store=tmp_path/"bad.h5"
    def broken():
        yield c,np.ones(len(c.cell_volume))
        raise RuntimeError("injected failure")
    with pytest.raises(RuntimeError): synth.write_emission_store(store,broken(),label="bad")
    assert not store.exists() and not list(tmp_path.iterdir())
    with pytest.raises(ValueError): synth.write_emission_store(store,c,lambda c:-np.ones(len(c.cell_volume)),label="bad")
    assert not list(tmp_path.iterdir())

def test_native_line_emission_pairs(tmp_path):
    h=pytest.importorskip("h5py")
    c=fixture().plasma.cells
    path=tmp_path/"test.h5"
    synth.write_emission_store(path,c,lambda b: np.ones(len(b.cell_volume)),label="test",chunk_size=5)
    assert sum(len(e) for c,e in synth.iter_emission_store(path,chunk_size=7))==24
    with h.File(path,"r+") as f: f.attrs["complete"]=False
    with pytest.raises(ValueError): list(synth.iter_emission_store(path))

def test_bound_and_eager_opt_in():
    c=fixture().plasma.cells
    shapes=[len(e) for b,e in synth.iter_emissivity(c,lambda b:np.ones(len(b.cell_volume)),chunk_size=7)]
    assert shapes==[7,7,7,3]
    with pytest.raises(ValueError): next(synth.iter_snapshot("unused.vtk"))
