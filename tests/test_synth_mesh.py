"""M11.2 actual-format mixed-refinement fixtures, not mocked frontend fields."""
import itertools
import numpy as np
import pytest
from chianti_tools import synth
from chianti_tools.synth.readers._common import MeshInfo


def blocks():
    # 4^3 root cells, 2^3 per block; replace one of eight blocks with 8 children.
    coarse=[(0,p) for p in itertools.product(range(2),repeat=3) if p!=(0,0,0)]
    fine=[(1,p) for p in itertools.product(range(2),repeat=3)]
    # Deliberately reverse block order; native grid ID need not be spatially sorted.
    return list(reversed(coarse+fine))


def fixture_data():
    b=blocks(); lev=np.array([x[0] for x in b]); loc=np.array([x[1] for x in b])
    faces=np.array([[np.linspace(p[a]*2**(-l),(p[a]+1)*2**(-l),3) for a in range(3)]
                    for l,p in b])
    # Strongly asymmetric field sentinels distinguish all within-block indices.
    raw=np.empty((len(b),6,2,2,2))
    for i in range(len(b)):
        for v in range(6):
            raw[i,v]=1000*v+100*i+np.arange(8).reshape(2,2,2)+1
    return lev,loc,faces,raw


def make_hdf(path,kind):
    h5py=pytest.importorskip("h5py")
    lev,loc,faces,raw=fixture_data()
    with h5py.File(path,"w") as f:
        f["Levels"]=lev; f["LogicalLocations"]=loc
        if kind=="athenapp":
            f.attrs.update(dict(Coordinates=np.bytes_("cartesian"),
                DatasetNames=[np.bytes_("prim")], NumVariables=[6], NumMeshBlocks=len(lev),
                VariableNames=np.array(["rho","vel1","vel2","vel3","press","tracer"],dtype="S"),
                RootGridSize=[4]*3, MeshBlockSize=[2]*3, MaxLevel=1, Time=.1,
                RootGridX1=[0.,2.,1.],RootGridX2=[0.,2.,1.],RootGridX3=[0.,2.,1.]))
            for a in range(3):
                f[f"x{a+1}f"]=faces[:,a,:]
                f[f"x{a+1}v"]=(faces[:,a,1:]+faces[:,a,:-1])/2
            f["prim"]=raw.transpose(1,0,2,3,4)
        else:
            info=f.create_group("Info")
            info.attrs.update(dict(Coordinates="UniformCartesian",OutputDatasetNames=["prim","tracer"],
                NumComponents=np.array([5,1],dtype=np.uint64),
                ComponentNames=["prim_density","prim_velocity_1","prim_velocity_2",
                                "prim_velocity_3","prim_pressure","tracer"],
                RootGridSize=[4]*3,MeshBlockSize=[2]*3,NumMeshBlocks=len(lev),MaxLevel=1,
                Time=.1,RootGridDomain=[0.,2.,1.]*3,OutputFormatVersion=4,
                BoundaryConditions=["outflow"]*6,IncludesGhost=0))
            f.create_group("Params").attrs["Hydro/AdiabaticIndex"]=5/3
            locations=f.create_group("Locations")
            for a,k in enumerate("xyz"): locations[k]=faces[:,a]
            f["prim"]=raw[:,:5]
            f["tracer"]=raw[:,5]


def make_bin(path,locsize=8,varsize=4,*,ghost_output=False):
    lev,loc,faces,raw=fixture_data()
    header=("<mesh>\nnx1=4\nnx2=4\nnx3=4\nnghost=2\n"
            +"".join(f"x{i}min=0\nx{i}max=2\n" for i in (1,2,3))
            +"<meshblock>\nnx1=2\nnx2=2\nnx3=2\n").encode()
    with path.open("wb") as f:
        f.write((f"Athena binary output version=1.1\n  size of preheader=5\n  time=0.1\n"
                 f"  cycle=1\n  size of location={locsize}\n  size of variable={varsize}\n"
                 f"  number of variables=6\n  variables: dens velx vely velz press tracer\n"
                 f"  header offset={len(header)}\n").encode()+header)
        for l,p,face,values in zip(lev,loc,faces,raw):
            f.write(np.array([1 if ghost_output else 2,3,2,3,2,3],dtype="=i4").tobytes())
            f.write(np.array([*p,l],dtype="=i4").tobytes())
            f.write(face[:,[0,2]].astype(f"=f{locsize}").tobytes())
            f.write(values.astype(f"=f{varsize}").tobytes())


def assert_native(cells):
    levels,loc,faces,raw=fixture_data()
    assert len(cells.cell_volume)==120
    assert dict(zip(*np.unique(cells.refinement_level,return_counts=True)))=={0:56,1:64}
    assert cells.mesh.root_dimensions==(4,4,4)
    assert cells.mesh.domain_left_cm==(0,0,0)
    assert cells.mesh.domain_right_cm==(2,2,2)
    assert np.sum(cells.cell_volume)==pytest.approx(8.)
    assert len(set(zip(cells.grid_id,cells.local_cell_id)))==120
    for gid,lid,level,rho,p,vx,vy,vz,tracer,x,y,z in zip(
            cells.grid_id,cells.local_cell_id,cells.refinement_level,
            cells.mass_density,cells.pressure,*cells.velocity_cm_s,cells.passive_scalars["tag"],
            *cells.position_cm):
        assert level==levels[gid]
        ii,jj,kk=lid%2,(lid//2)%2,lid//4
        np.testing.assert_array_equal([rho,vx,vy,vz,p,tracer],raw[gid,:,kk,jj,ii])
        np.testing.assert_allclose([x,y,z],[(faces[gid,a,i]+faces[gid,a,i+1])/2
                                           for a,i in enumerate((ii,jj,kk))])
    assert not cells.refinement_level.flags.writeable


@pytest.mark.parametrize("kind,suffix",[("athenapp",".athdf"),("athenapk",".phdf"),("athenapk",".rhdf")])
def test_mixed_native_hdf(tmp_path,kind,suffix):
    pytest.importorskip("yt")
    path=tmp_path/("mixed"+suffix); make_hdf(path,kind)
    cells=synth.read_snapshot(path,units=synth.CodeUnits(1,1,1),scalars={"tag":"tracer"})
    assert_native(cells)


@pytest.mark.parametrize("locsize,varsize",[(4,4),(8,4),(8,8)])
def test_mixed_native_binary(tmp_path,locsize,varsize):
    path=tmp_path/"mixed.bin"; make_bin(path,locsize,varsize)
    assert_native(synth.read_snapshot(path,units=synth.CodeUnits(1,1,1),scalars={"tag":"tracer"}))


@pytest.mark.parametrize("bad",["truncated","ghost","rank"])
def test_binary_rejection(tmp_path,bad):
    path=tmp_path/"bad.bin"; make_bin(path,ghost_output=bad=="ghost")
    if bad=="truncated": path.write_bytes(path.read_bytes()[:-1])
    elif bad=="rank": path.write_bytes(path.read_bytes()[:-(40+48+6*8*4)])
    with pytest.raises(ValueError,match="Truncated|full active|full domain"):
        synth.read_snapshot(path)


def test_metadata_validation():
    with pytest.raises(ValueError,match="nonnegative integer"): MeshInfo(np.array([-1]),None,None,"fixture","leaf")
    with pytest.raises(ValueError,match="align"): MeshInfo(np.array([0]),np.array([0,1]),None,"fixture","leaf")
    with pytest.raises(ValueError,match="domain"): MeshInfo(None,None,None,"fixture","leaf",(0,0,0),(0,1,1))


def test_ghost_parthenon_rejected(tmp_path):
    pytest.importorskip("yt")
    path=tmp_path/"ghost.phdf"; make_hdf(path,"athenapk")
    import h5py
    with h5py.File(path,"r+") as f:
        f["Info"].attrs["IncludesGhost"]=1
    with pytest.raises(ValueError,match="Ghost-inclusive"):
        synth.read_snapshot(path)
