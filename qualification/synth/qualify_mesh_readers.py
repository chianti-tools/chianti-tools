#!/usr/bin/env python3
"""Qualify unified mesh identity, physical geometry and volume without a dense cube."""
import argparse
import json
import time
from pathlib import Path
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers import CodeUnits


def verify_native_hdf(path, c, kind, units):
    """Compare reader IDs and fields to original block and local array indices."""
    import h5py
    with h5py.File(path,"r") as f:
        pp=kind=="athenapp"
        levels=f["Levels"][...]
        dims=np.array(f.attrs["MeshBlockSize"] if pp else f["Info"].attrs["MeshBlockSize"])
        faces=[f[k][...] for k in (("x1f","x2f","x3f") if pp else ("Locations/x","Locations/y","Locations/z"))]
        gids=c.grid_id; lids=c.local_cell_id
        assert np.all(gids<len(levels)) and np.all(lids<np.prod(dims))
        np.testing.assert_array_equal(c.refinement_level,levels[gids])
        ii=lids%dims[0]; jj=(lids//dims[0])%dims[1]; kk=lids//(dims[0]*dims[1])
        for a,i in enumerate((ii,jj,kk)):
            low=faces[a][gids,i].astype(float); high=faces[a][gids,i+1].astype(float)
            scale=max(np.max(np.abs(faces[a])),np.max(high-low))
            np.testing.assert_allclose(c.position_cm[a]/units.length_cm,(low+high)/2,rtol=0,atol=scale*2e-7)
            np.testing.assert_allclose(c.width_cm[a]/units.length_cm,high-low,rtol=1e-5,atol=scale*2e-7)
        if pp:
            keys=[s.decode() for s in f.attrs["VariableNames"]]
            ds_names=[s.decode() for s in f.attrs["DatasetNames"]]
            counts=f.attrs["NumVariables"]
            names=["rho","press","vel1","vel2","vel3"]
        else:
            info=f["Info"].attrs
            keys=list(info["ComponentNames"]); ds_names=list(info["OutputDatasetNames"])
            counts=np.atleast_1d(info["NumComponents"])
            names=["prim_density","prim_pressure","prim_velocity_1","prim_velocity_2","prim_velocity_3"]
        mapping={}
        offset=0
        for dataset,n in zip(ds_names,counts):
            for index in range(int(n)): mapping[keys[offset+index]]=(dataset,index)
            offset+=int(n)
        err={}
        for name,actual,unit in zip(names,(c.mass_density,c.pressure,*c.velocity_cm_s),
                (units.mass_g/units.length_cm**3,units.mass_g/(units.length_cm*units.time_s**2),
                 *([units.length_cm/units.time_s]*3))):
            dataset,index=mapping[name]
            ref=f[dataset][index] if pp else f[dataset][:,index]
            expected=ref[gids,kk,jj,ii]
            actual=actual/unit
            scale=max(float(np.max(np.abs(expected))),1e-300)
            e=float(np.max(np.abs(actual-expected))/scale)
            assert e<1e-7, (name,e)
            err[name]=e
        return err


def summarize(chunks, *, check_bhw=False):
    n=0; mass=0.; volume=0.; levels={}; width_min=None; width_max=None
    for c in chunks:
        if c.mesh is None: raise ValueError("Missing mesh metadata")
        m=c.mesh
        if n==0:
            metadata=m
            lo=np.array(m.domain_left_cm); hi=np.array(m.domain_right_cm)
            domain_volume=float(np.prod(hi-lo))
        assert m.provenance==metadata.provenance and m.domain_left_cm==metadata.domain_left_cm and m.domain_right_cm==metadata.domain_right_cm
        for a in (c.refinement_level,c.grid_id,c.local_cell_id):
            assert a is not None and a.shape==c.cell_volume.shape and np.all(a>=0)
        if check_bhw:
            for a,key in ((c.refinement_level,"level"),(c.grid_id,"grid_id"),(c.local_cell_id,"local_cell_id")):
                np.testing.assert_array_equal(a,c.members[key])
        geom_volume=c.width_cm[0]*c.width_cm[1]*c.width_cm[2]
        np.testing.assert_allclose(c.cell_volume,geom_volume,rtol=1e-10,atol=0)
        for a in range(3):
            d=c.width_cm[a]; p=c.position_cm[a]
            tol=(hi[a]-lo[a])*2e-7
            assert np.all(d>0) and np.all(p-d/2>=lo[a]-tol) and np.all(p+d/2<=hi[a]+tol)
        n+=len(c.cell_volume); volume+=float(np.sum(c.cell_volume))
        mass+=float(np.sum(c.mass_density*c.cell_volume))
        for level,count in zip(*np.unique(c.refinement_level,return_counts=True)):
            levels[int(level)]=levels.get(int(level),0)+int(count)
        mn=min(float(x.min()) for x in c.width_cm); mx=max(float(x.max()) for x in c.width_cm)
        width_min=mn if width_min is None else min(mn,width_min)
        width_max=mx if width_max is None else max(mx,width_max)
    assert n>0 and np.isclose(volume,domain_volume,rtol=1e-6,atol=0)
    return dict(status="PASS",cells=n,levels=levels,volume_cm3=volume,domain_volume_cm3=domain_volume,
                volume_ratio=volume/domain_volume,mass_g=mass,min_width_cm=width_min,max_width_cm=width_max,
                provenance=metadata.provenance,leaf_policy=metadata.leaf_policy,
                root_dimensions=metadata.root_dimensions,local_id_order=metadata.local_id_order)


def qualify(path,kind,units,chunk_size):
    if kind=="blackholeweather":
        result=summarize(synth.iter_blackholeweather(path,chunk_size=chunk_size),check_bhw=True)
        meta=synth.blackholeweather_metadata(path)
        assert result["cells"]==meta["source_cell_count"]
        assert np.isclose(result["mass_g"],meta["source_mass_g"],rtol=1e-10)
        result["mass_ratio"]=result["mass_g"]/meta["source_mass_g"]
        return result
    format="athenak" if kind=="athenak_bin" else kind
    c=synth.read_snapshot(path,format=format,units=units)
    result=summarize([c])
    # Snapshot-local IDs are checked here, full geometric overlap/gap proof is M11.3.
    key=np.rec.fromarrays((c.grid_id,c.local_cell_id))
    assert len(np.unique(key))==len(key)
    result["grids"]=int(len(np.unique(c.grid_id)))
    result["unique_cell_ids"]=len(key)
    if kind in ("athenapp","athenapk"):
        result["raw_field_normalized_error"]=verify_native_hdf(path,c,kind,units)
    elif kind=="athenak" and c.mesh.root_dimensions==(128,128,128):
        # Independently verify the original superwind fixture when applicable.
        from qualify_field_alignment import raw_vtk
        if np.allclose(c.mesh.domain_left_cm,np.array([-25]*3)*units.length_cm) and np.allclose(c.mesh.domain_right_cm,np.array([25]*3)*units.length_cm):
            expected=raw_vtk(path)[:,c.local_cell_id]
            actual=np.array([c.mass_density/(units.mass_g/units.length_cm**3),
                             c.pressure/(units.mass_g/(units.length_cm*units.time_s**2)),
                             *(v/(units.length_cm/units.time_s) for v in c.velocity_cm_s)])
            errors=np.max(np.abs(actual-expected),axis=1)/np.maximum(np.max(np.abs(expected),axis=1),1e-300)
            assert np.max(errors)<1e-7
            result["raw_field_normalized_error"]=dict(zip(("rho","pressure","vx","vy","vz"),map(float,errors)))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("athenapp","athenak","athenapk","athenak-bin","blackholeweather"):
        p.add_argument("--"+k,type=Path)
    p.add_argument("--chunk-size",type=int,default=None)
    p.add_argument("--length-cm",type=float,default=CodeUnits().length_cm)
    p.add_argument("--time-s",type=float,default=CodeUnits().time_s)
    p.add_argument("--mass-g",type=float,default=CodeUnits().mass_g)
    p.add_argument("--out",type=Path,default=Path("mesh_qualification.json"))
    a=p.parse_args(); units=CodeUnits(a.length_cm,a.time_s,a.mass_g)
    results={}
    for k in ("athenapp","athenak","athenapk","athenak_bin","blackholeweather"):
        path=getattr(a,k)
        if path is None: continue
        start=time.perf_counter()
        try: result=qualify(path,k,units,a.chunk_size)
        except Exception as e: result=dict(status="FAIL",error=f"{type(e).__name__}: {e}")
        result["seconds"]=time.perf_counter()-start
        result["file"]=str(path)
        results[k]=result
        print(k,result["status"],flush=True)
    if not results: p.error("Supply at least one snapshot")
    a.out.write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))
    return int(any(x["status"]!="PASS" for x in results.values()))

if __name__=="__main__": raise SystemExit(main())
