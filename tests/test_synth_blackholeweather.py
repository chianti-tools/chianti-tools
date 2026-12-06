"""Schema-v2 reader regression using a real compressed mixed-level HDF5 fixture."""
import json
from pathlib import Path
import importlib.util
import numpy as np
import pytest

h5py=pytest.importorskip("h5py")
from chianti_tools import synth
from chianti_tools.synth.readers.blackholeweather import MEMBER_DTYPE
from chianti_tools.synth.readers._common import PC, MH, MYR


@pytest.fixture
def snapshot(tmp_path):
    """2^3 root cells, with one replaced by eight children (15 leaves)."""
    records=[]
    for idx in np.ndindex(2,2,2):
        if idx==(0,0,0):
            records.extend((np.array(c)*.5+.25,.5,1) for c in np.ndindex(2,2,2))
        else:
            records.append((np.array(idx)+.5,1.,0))
    rows=np.zeros(len(records),dtype=MEMBER_DTYPE)
    for i,(pos,width,level) in enumerate(records):
        idx=np.floor(pos).astype(int)
        rows[i]["voxel_id"]=np.ravel_multi_index(tuple(idx),(2,2,2))
        rows[i]["voxel_center_cm"]=(idx+.5)*PC
        rows[i]["source_center_cm"]=pos*PC
        rows[i]["source_width_cm"]=width*PC
        rows[i]["source_volume_cm3"]=(width*PC)**3
        rows[i]["level"]=level
        rows[i]["local_cell_id"]=i
    rows["density_g_cm3"]=(1+np.arange(len(rows)))*1e-24
    rows["temperature_K"]=np.geomspace(1,2.5e10,len(rows))
    rows["pressure_erg_cm3"]=3e-10
    rows["velocity_km_s"]=np.arange(len(rows)*3).reshape(-1,3)-13
    rows["radial_velocity_km_s"]=-7.
    rows["nH_cm3"]=.62*rows["density_g_cm3"]/MH
    rows["metallicity_solar"]=1.
    rows["sigma_subgrid_1d_km_s"]=np.nan
    rows["sigma_subgrid_1d_km_s"][0]=20.
    mass=np.sum(rows["source_volume_cm3"]*rows["density_g_cm3"])
    path=tmp_path/"fixture.rhdf"
    with h5py.File(path,"w") as f:
        f.create_dataset("members",data=rows,chunks=(4,),compression="gzip")
        f.attrs.update(dict(schema_version=2,complete=True,
            assignment="source cell center; one row per active cell",
            volume_semantics="full source-cell volume, not voxel overlap",
            voxel_order="C: id = (ix * Ny + iy) * Nz + iz",
            source_cell_count=len(rows),shape_xyz=[2,2,2],
            left_edge_cm=[0.,0.,0.],pixel_size_cm=PC,
            radial_origin_cm=[0.,0.,0.],bulk_velocity_km_s=[0.,0.,0.],
            assumptions=json.dumps(dict(mu=.59259259259,hydrogen_mass_fraction=.62)),
            time_s=MYR,source_mass_g=mass,assigned_mass_g=mass))
    return path,rows


def test_reader_preserves_source_fields(snapshot):
    path,rows=snapshot
    s=synth.read_snapshot(path)
    assert isinstance(s,synth.BlackHoleWeatherCells)
    assert s.time_myr==1.
    np.testing.assert_array_equal(s.refinement_level,rows["level"])
    np.testing.assert_array_equal(s.grid_id,rows["grid_id"])
    np.testing.assert_array_equal(s.local_cell_id,rows["local_cell_id"])
    assert np.shares_memory(s.refinement_level,s.members)
    assert s.mesh.root_dimensions is None  # reference voxels are not the root mesh
    assert s.mesh.domain_right_cm==(2*PC,)*3
    assert s.mu==.59259259259
    assert s.metadata["source_cell_count"]==15
    assert s.metadata["assumptions"]["hydrogen_mass_fraction"]==.62
    for i in range(3):
        np.testing.assert_array_equal(s.position_cm[i],rows["source_center_cm"][:,i])
        np.testing.assert_array_equal(s.width_cm[i],rows["source_width_cm"][:,i])
        np.testing.assert_array_equal(s.velocity_cm_s[i],rows["velocity_km_s"][:,i]*1e5)
    for key in rows.dtype.names:
        np.testing.assert_array_equal(s.members[key],rows[key])
    np.testing.assert_array_equal(s.temperature,rows["temperature_K"])
    np.testing.assert_array_equal(s.mass_density,rows["density_g_cm3"])
    np.testing.assert_array_equal(s.pressure,rows["pressure_erg_cm3"])
    np.testing.assert_array_equal(s.cell_volume,rows["source_volume_cm3"])
    np.testing.assert_array_equal(s.hydrogen_density_exported,rows["nH_cm3"])
    assert np.sum(s.cell_volume)==pytest.approx(8*PC**3)
    assert np.count_nonzero(s.members["voxel_id"]==0)==8
    assert np.isnan(s.members["sigma_subgrid_1d_km_s"][1])


@pytest.mark.parametrize("size",[None,1,3,100])
def test_chunk_equivalence(snapshot,size):
    path,rows=snapshot
    chunks=list(synth.iter_blackholeweather(path,chunk_size=size))
    assert sum(len(c.members) for c in chunks)==len(rows)
    allrows=np.concatenate([c.members for c in chunks])
    for key in rows.dtype.names:
        np.testing.assert_array_equal(allrows[key],rows[key])
    assert all(c.metadata["source_cell_count"]==15 for c in chunks)
    s=synth.read_blackholeweather(path,chunk_size=size)
    np.testing.assert_array_equal(s.velocity_cm_s[2],np.concatenate([c.velocity_cm_s[2] for c in chunks]))


def test_compatible_plasma_state(snapshot):
    s=synth.read_blackholeweather(snapshot[0])
    mix=synth.Composition.hydrogen_helium(.1)
    p=synth.plasma_state(s,mix,ionization="fully_ionized")
    np.testing.assert_array_equal(p.temperature,s.temperature)
    np.testing.assert_allclose(p.hydrogen_density,s.mass_density/mix.mass_per_hydrogen)
    assert not np.allclose(p.hydrogen_density,s.hydrogen_density_exported)


@pytest.mark.parametrize("key,value,error",[
    ("complete",False,"Incomplete"),
    ("schema_version",3,"schema_version"),
    ("source_cell_count",16,"cell count"),
    ("volume_semantics","overlap","volume semantics"),
    ("assignment","averaged","assignment"),
    ("voxel_order","F","ordering"),
])
def test_reject_bad_metadata(snapshot,key,value,error):
    path,_=snapshot
    with h5py.File(path,"r+") as f:
        f.attrs[key]=value
    with pytest.raises(ValueError,match=error):
        synth.read_blackholeweather(path)


@pytest.mark.parametrize("key,value,error",[
    ("source_volume_cm3",1.,"width/volume"),
    ("temperature_K",np.nan,"Nonfinite"),
    ("density_g_cm3",-1.,"Nonpositive"),
    ("source_center_cm",[1e32,0,0],"outside simulation"),
    ("voxel_id",8,"Voxel ID"),
    ("voxel_center_cm",[0,0,0],"Voxel ID/center"),
    ("sigma_subgrid_1d_km_s",np.inf,"dispersion"),
])
def test_reject_bad_rows(snapshot,key,value,error):
    path,_=snapshot
    with h5py.File(path,"r+") as f:
        t=f["members"]
        row=t[0]
        row[key]=value
        t[0]=row
    with pytest.raises(ValueError,match=error):
        list(synth.iter_blackholeweather(path))


def test_native_restart_rejected(tmp_path):
    f=tmp_path/"native.rhdf"
    with h5py.File(f,"w") as h:
        h.create_group("Info")
    with pytest.raises(ValueError,match="native Parthenon"):
        synth.read_snapshot(f)


def test_qualification(snapshot):
    path,_=snapshot
    qpath=Path(__file__).resolve().parents[1]/"qualification/synth/qualify_blackholeweather.py"
    spec=importlib.util.spec_from_file_location("qualify_bhw",qpath)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    result=mod.qualify(path,3)
    assert result["status"]=="PASS"
    assert result["level_counts"]=={0:7,1:8}
    assert result["field_alignment_max_error_over_peak"]==0.
    assert result["missing_sigma_subgrid_cells"]==14
    assert mod.qualify(path,3,True)["status"]=="FAIL"
    with h5py.File(path,"r+") as f:
        f.attrs["source_mass_g"]*=2
    assert mod.qualify(path,3)["status"]=="FAIL"


def test_explicit_format_and_contiguous(snapshot,tmp_path):
    source,rows=snapshot
    target=tmp_path/"snapshot.h5"
    with h5py.File(source) as f, h5py.File(target,"w") as g:
        g.attrs.update(f.attrs)
        g.create_dataset("members",data=rows)
    ss=synth.read_snapshot(target,format="blackholeweather")
    np.testing.assert_array_equal(ss.refinement_level,rows["level"])
    assert len(list(synth.iter_blackholeweather(target)))==1


def test_missing_field(snapshot,tmp_path):
    source,rows=snapshot
    target=tmp_path/"bad.rhdf"
    with h5py.File(source) as f,h5py.File(target,"w") as g:
        g.attrs.update(f.attrs)
        g.create_dataset("members",data=rows[["voxel_id","level"]])
    with pytest.raises(ValueError,match="Missing members field"):
        synth.blackholeweather_metadata(target)


def test_examples_cli(snapshot,tmp_path):
    pytest.importorskip("matplotlib")
    import subprocess, os, sys
    root=Path(__file__).resolve().parents[1]
    env=dict(os.environ,PYTHONPATH=str(root/"src"),MPLBACKEND="Agg")
    path,_=snapshot
    qjson=tmp_path/"report.json"
    out=tmp_path/"plot.png"
    for script,args in [
        ("examples/inspect_bhw.py",[str(path)]),
        ("examples/plot_bhw.py",[str(path),"--axis","y","--plane",".0005","--fov",".004",".002","--out",str(out)]),
        ("qualification/synth/qualify_blackholeweather.py",[str(path),"--out",str(qjson)]),
    ]:
        result=subprocess.run([sys.executable,str(root/script),*args],env=env,
                              capture_output=True,text=True,timeout=60)
        assert result.returncode==0,result.stdout+result.stderr
    assert json.loads(qjson.read_text())["status"]=="PASS"
    assert out.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


@pytest.mark.parametrize("level",[0,5,10])
def test_shared_face_slice_roundoff(level):
    from chianti_tools.synth.readers.blackholeweather import _slice_mask
    # Introduce a small coordinate construction error compared with the
    # overall domain, large relative to the ulp of a refined cell.
    half_domain=50000*PC
    width=2*half_domain/(128*2**level)
    err=8*np.finfo(float).eps*half_domain
    centers=np.array([-width/2+err,width/2-err])
    widths=np.full(2,width)
    meta={"left_edge_cm":[-half_domain]*3,"shape_xyz":[1000]*3,
          "pixel_size_cm":2*half_domain/1000}
    naive=(centers-widths/2<=0)&(0<centers+widths/2)
    assert naive.tolist()==[True,True]
    assert _slice_mask(centers,widths,0.,meta).tolist()==[False,True]
    # A genuinely interior point is not shifted to the adjoining cell.
    assert _slice_mask(centers,widths,-width/4,meta).tolist()==[True,False]
    assert _slice_mask(centers,widths,width/4,meta).tolist()==[False,True]


def test_mixed_level_shared_face_area(snapshot):
    from chianti_tools.synth.readers.blackholeweather import _slice_mask
    path,rows=snapshot
    meta=synth.blackholeweather_metadata(path)
    # At x=1 pc, the smaller cells on the negative side and the
    # coarse cells on the positive side share the plane.
    widths=rows["source_width_cm"]
    center=rows["source_center_cm"][:,0].copy()
    error=4*np.finfo(float).eps*PC
    center+=np.where(center<PC,error,-error)
    mask=_slice_mask(center,widths[:,0],PC,meta)
    assert np.count_nonzero(mask)==4
    assert np.all(rows["source_center_cm"][mask,0]>PC)
    assert np.sum(widths[mask,1]*widths[mask,2])==pytest.approx(4*PC**2)


def test_streamed_global_leaf_audit(snapshot):
    path,rows=snapshot
    meta=synth.blackholeweather_metadata(path)
    r=synth.validate_leaf_geometry(synth.iter_blackholeweather(path,chunk_size=3),
        expected_mass_g=meta["source_mass_g"],expected_cell_count=len(rows))
    assert r["status"]=="PASS"
    assert r["root_dimensions"]==[2,2,2]
    assert r["covered_finest_cells"]==64
    assert r["duplicate_id_rows"]==r["uncovered_finest_cells"]==0
