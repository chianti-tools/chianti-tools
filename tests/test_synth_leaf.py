"""Global geometry must catch defects even when summed volume is correct."""
from dataclasses import replace
import numpy as np
import pytest
from chianti_tools import synth
from chianti_tools.synth.leaf import _morton


def make_cells(rows, *, root=(2,1,1), infer=False, ids=None, source="fixture"):
    # rows are (level, x,y,z) at their own refinement level.
    a=np.asarray(rows,dtype=np.int64)
    lv=a[:,0]; n=len(lv)
    width=2.**(-lv)
    p=tuple((a[:,i+1]+.5)*width for i in range(3))
    w=(width,width,width)
    volume=width**3
    if ids is None: ids=(np.zeros(n,dtype=np.int64),np.arange(n))
    mesh=synth.MeshInfo(lv,*ids,"test","leaf",(0.,0.,0.),root,
                        None if infer else root)
    return synth.HydroCells(p,w,(np.zeros(n),)*3,np.full(n,2.),np.ones(n),
                            np.ones(n),volume,0.,source,.61,mesh=mesh)


def mixed():
    return [(0,1,0,0)]+[(1,x,y,z) for x in range(2) for y in range(2) for z in range(2)]


def test_mixed_geometry_and_conservation():
    r=synth.validate_leaf_geometry(make_cells(mixed()),expected_mass_g=4,expected_cell_count=9)
    assert r["status"]=="PASS"
    assert r["finest_domain_cells"]==16
    assert r["covered_finest_cells"]==16
    assert r["level_counts"]=={0:1,1:8}
    assert r["mass_ratio"]==1


def test_streams_out_of_order_infer_root():
    rows=mixed()
    chunks=[make_cells(rows[1:5],infer=True,ids=(np.zeros(4,dtype=int),np.arange(1,5))),
            make_cells(rows[:1],infer=True),
            make_cells(rows[5:],infer=True,ids=(np.zeros(4,dtype=int),np.arange(5,9)))]
    r=synth.validate_leaf_geometry(iter(chunks))
    assert r["status"]=="PASS" and r["root_dimensions_inferred"]
    assert r["root_dimensions"]==[2,1,1]


def test_duplicate_and_gap_equal_volume():
    r=synth.validate_leaf_geometry(make_cells([(0,0,0,0),(0,0,0,0)]))
    assert r["volume_ratio"]==1
    assert r["status"]=="FAIL" and r["duplicate_geometry_rows"]==1
    assert r["uncovered_finest_cells"]==r["excess_finest_cells"]==1


def test_coarse_fine_overlap_equal_volume():
    # Root cell 0 is covered; all its children counted again while root 1 missing.
    rows=[(0,0,0,0)]+mixed()[1:]
    r=synth.validate_leaf_geometry(make_cells(rows))
    assert r["volume_ratio"]==1 and r["status"]=="FAIL"
    assert r["descendant_overlap_cells"]==8
    assert r["uncovered_finest_cells"]==r["excess_finest_cells"]==8


def test_nested_multiple_ancestors_count_once():
    r=synth.validate_leaf_geometry(make_cells([(0,0,0,0),(0,1,0,0),(1,0,0,0),(2,0,0,0)]))
    assert r["descendant_overlap_cells"]==2
    assert r["uncovered_finest_cells"]==0
    assert r["excess_finest_cells"]==9


def test_gap_only():
    r=synth.validate_leaf_geometry(make_cells(mixed()[:-1]))
    assert r["status"]=="FAIL" and r["uncovered_finest_cells"]==1
    assert r["excess_finest_cells"]==0


def test_duplicate_ids_across_chunks():
    rows=mixed()
    a=make_cells(rows[:1])
    b=make_cells(rows[1:])
    r=synth.validate_leaf_geometry([a,b])
    assert r["status"]=="FAIL" and r["duplicate_id_rows"]==1
    assert r["gates"]["full_coverage"]


def test_uint64_id_fallback_mixed_chunks():
    a=make_cells([(0,0,0,0)],ids=(np.array([2**40],dtype=np.uint64),np.array([0])))
    b=make_cells([(0,1,0,0)],ids=(np.array([1]),np.array([0])))
    assert synth.validate_leaf_geometry([a,b])["status"]=="PASS"
    b.mesh=replace(b.mesh,grid_id=np.array([2**40],dtype=np.uint64))
    assert synth.validate_leaf_geometry([a,b])["duplicate_id_rows"]==1


@pytest.mark.parametrize("defect",["center","width","volume","density","metadata"])
def test_invalid_geometry_rejected(defect):
    c=make_cells(mixed())
    if defect=="center": c.position_cm[0][0]+=.01
    elif defect=="width":
        c.width_cm=tuple(a*1.1 for a in c.width_cm)
        c.cell_volume*=1.1**3
    elif defect=="volume": c.cell_volume[0]*=1.1
    elif defect=="density": c.mass_density[0]=np.nan
    else: c.mesh=None
    with pytest.raises(ValueError): synth.validate_leaf_geometry(c)


def test_wrong_mass_and_count():
    r=synth.validate_leaf_geometry(make_cells(mixed()),expected_mass_g=5,expected_cell_count=10)
    assert not r["gates"]["reference_mass"] and not r["gates"]["reference_cell_count"]


def test_morton_high_bit_and_parent():
    x=np.array([2**21-1,2**20,2**17+2],dtype=np.uint64)
    y=x[::-1];z=x.copy()
    assert np.unique(_morton(x,y,z)).size==3
    np.testing.assert_array_equal(_morton(x,y,z)>>3,_morton(x>>1,y>>1,z>>1))
    assert int(_morton(x[:1],x[:1],x[:1])[0])==2**63-1


def test_snapshot_identity_mismatch():
    with pytest.raises(ValueError,match="one snapshot"):
        synth.validate_leaf_geometry([make_cells([(0,0,0,0)]),make_cells([(0,1,0,0)],source="different")])


@pytest.mark.parametrize("kind",["athenapp","athenapk","athenak"])
def test_native_mixed(tmp_path,kind):
    from test_synth_mesh import make_hdf,make_bin
    if kind=="athenak":
        p=tmp_path/"mixed.bin"; make_bin(p)
    else:
        pytest.importorskip("yt")
        p=tmp_path/("mixed.athdf" if kind=="athenapp" else "mixed.phdf")
        make_hdf(p,kind)
    r=synth.validate_leaf_geometry(synth.read_snapshot(p,units=synth.CodeUnits(1,1,1)))
    assert r["status"]=="PASS" and r["finest_domain_cells"]==512
    assert r["cells"]==120


def test_sparse_union_against_independent_dense_oracle():
    rng=np.random.default_rng(42)
    for _ in range(20):
        rows=[]
        occupancy=np.zeros((8,8,8),dtype=int)
        for _ in range(50):
            level=int(rng.integers(0,3))
            xyz=rng.integers(0,2*2**level,size=3)
            rows.append((level,*xyz))
            step=2**(2-level)
            occupancy[tuple(slice(int(q)*step,(int(q)+1)*step) for q in xyz)]+=1
        # Ensure report uses the same finest level as the dense oracle.
        rows.append((2,0,0,0)); occupancy[0,0,0]+=1
        r=synth.validate_leaf_geometry(make_cells(rows,root=(2,2,2)))
        assert r["uncovered_finest_cells"]==np.count_nonzero(occupancy==0)
        assert r["excess_finest_cells"]==np.maximum(occupancy-1,0).sum()
        assert r["covered_finest_cells"]==np.count_nonzero(occupancy)
