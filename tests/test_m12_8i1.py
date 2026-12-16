"""New I.1 tests, independently constructed mixed-level HDF5 fixture."""
import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from chianti_tools.rt import bhw_production_reader as r
from chianti_tools.rt import bhw_prepare as f
from chianti_tools.rt import bhw_illumination as g
from chianti_tools.rt.sed import SED, RYD_EV
from chianti_tools.synth.readers.blackholeweather import MEMBER_DTYPE
from chianti_tools.synth.readers._common import PC, MH
from chianti_tools.synth.model import Composition


def fixture(path):
    import h5py
    entries=[]
    for ix in np.ndindex(2,2,2):
        if ix==(0,0,0):
            entries.extend((np.array(c)*.5+.25,.5,1) for c in np.ndindex(2,2,2))
        else: entries.append((np.array(ix)+.5,1.,0))
    rows=np.zeros(len(entries),dtype=MEMBER_DTYPE)
    for i,(p,w,l) in enumerate(entries):
        j=np.floor(p).astype(int); a=rows[i]
        a["voxel_id"]=np.ravel_multi_index(tuple(j),(2,2,2))
        a["voxel_center_cm"]=(j+.5)*10*PC
        a["source_center_cm"]=p*10*PC
        a["source_width_cm"]=w*10*PC
        a["source_volume_cm3"]=(w*10*PC)**3
        a["level"]=l; a["grid_id"]=i//4; a["local_cell_id"]=i%4
    rows["density_g_cm3"]=np.arange(1,16)*1e-24
    rows["temperature_K"]=np.geomspace(1e3,1e9,15)
    rows["temperature_K"][4:6]=[1e4,1e8]
    rows["pressure_erg_cm3"]=1e-10
    rows["nH_cm3"]=.62*rows["density_g_cm3"]/MH
    rows["metallicity_solar"]=1
    rows["sigma_subgrid_1d_km_s"]=np.nan
    mass=float(np.sum(rows["source_volume_cm3"]*rows["density_g_cm3"]))
    meta=dict(schema_version=2,source_cell_count=15,shape_xyz=[2,2,2],
        left_edge_cm=[0.,0.,0.],pixel_size_cm=10*PC,time_s=1e12,
        assumptions=json.dumps(dict(mu=.6,hydrogen_mass_fraction=.62)),
        source_mass_g=mass,assigned_mass_g=mass,complete=True,
        assignment="source cell center; one row per active cell",
        volume_semantics="full source-cell volume, not voxel overlap",
        voxel_order="C: id = (ix * Ny + iy) * Nz + iz",
        radial_origin_cm=[0.,0.,0.],bulk_velocity_km_s=[0.,0.,0.])
    with h5py.File(path,"w") as h:
        h.create_dataset("members",data=rows,chunks=(4,),compression="gzip")
        h.attrs.update(meta)
    meta=f.blackholeweather_metadata(path)
    p=f.build_catalog(f.iter_blackholeweather(path,chunk_size=4),meta,
        Composition.hydrogen_helium(.1),snapshot_sha256=f.digest(path),chunk_size=4,allow_composition_mismatch=True)
    src=g.CentralAGN(SED.powerlaw(RYD_EV,1000*RYD_EV,-1,luminosity_erg_s=1e45),(0.,0.,0.),3.052,"fixture")
    q=g.build_illumination(f.iter_prepared_cells(path,p),p,src,prepared_catalog_sha256=g.catalog_digest(p))
    return p,q,rows


class ReaderTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path=Path(self.tmp.name)/"fixture.rhdf"
        self.p,self.g,self.rows=fixture(self.path)

    def collect(self, ranks):
        reports=[]; ids=[]; inputs=[]
        for rank in range(ranks):
            for c in r.iter_owned_native(self.path,self.p,self.g,rank=rank,ranks=ranks):
                reports.append(c.audit); ids.extend(c.global_ids.tolist())
                for b in c.iter_candidates(2):
                    self.assertLessEqual(len(b["global_ids"]),2)
                    ix=b["global_ids"]
                    np.testing.assert_array_equal(b["grid_id"],self.rows["grid_id"][ix])
                    np.testing.assert_array_equal(b["local_cell_id"],self.rows["local_cell_id"][ix])
                    np.testing.assert_array_equal(b["states"][:,0],self.rows["temperature_K"][ix])
                    inputs += list(zip(ix.tolist(),b["states"].tolist()))
        a=r.audit_coverage(r.validate_catalogs(self.p,self.g,ranks),reports,self.p,self.g)
        self.assertEqual(sorted(ids),list(range(15)))
        self.assertEqual(len(inputs),a["eligible_cells"])
        return reports, sorted(inputs)

    def test_rank_invariance_and_empty_ranks(self):
        baseline=self.collect(1)[1]
        for n in (2,3,4,8):
            self.assertEqual(self.collect(n)[1],baseline)

    def test_only_owned_hyperslabs(self):
        import h5py
        orig=h5py.Dataset.__getitem__; seen=[]
        def spy(table,key):
            if table.name=="/members": seen.append((key.start,key.stop))
            return orig(table,key)
        with patch.object(h5py.Dataset,"__getitem__",spy):
            chunks=list(r.iter_owned_native(self.path,self.p,self.g,rank=1,ranks=2))
        self.assertEqual(seen,[(4,8),(12,15)])
        self.assertEqual([c.chunk_id for c in chunks],[1,3])

    def test_missing_duplicate_wrong_owner(self):
        reports,_=self.collect(2); plan=r.validate_catalogs(self.p,self.g,2)
        for bad in (reports[:-1],reports[:-1]+[reports[0]]):
            with self.assertRaises(ValueError):r.audit_coverage(plan,bad,self.p,self.g)
        bad=copy.deepcopy(reports);bad[0]["rank"]=1
        with self.assertRaises(ValueError):r.audit_coverage(plan,bad,self.p,self.g)

    def test_corrupt_owned_row(self):
        import h5py
        with h5py.File(self.path,"r+") as h:
            row=h["members"][4];row["temperature_K"]*=1.01;h["members"][4]=row
        with self.assertRaisesRegex(ValueError,"F exact"):
            list(r.iter_owned_native(self.path,self.p,self.g,rank=1,ranks=2))

    def test_portable_explicit_and_global_bounds(self):
        bad=copy.deepcopy(self.g);bad["records"][0]["field_sha256"]="0"*64
        with self.assertRaisesRegex(ValueError,"explicit portable"):
            list(r.iter_owned_native(self.path,self.p,bad,rank=0,ranks=1))
        records=[c.audit for c in r.iter_owned_native(self.path,self.p,bad,rank=0,ranks=1,allow_portable=True)]
        result=r.audit_coverage(r.validate_catalogs(self.p,bad,1),records,self.p,bad)
        self.assertEqual(result["record_mismatch_count"],1)
        bad["ranges"]["source_defined"]["radius_cm"][1]*=2
        with self.assertRaisesRegex(ValueError,"global"):
            r.audit_coverage(r.validate_catalogs(self.p,bad,1),records,self.p,bad)

    def test_plan_validation(self):
        for args in ((0,4,1),(15,0,1),(15,4,0),(True,4,1)):
            with self.assertRaises(ValueError):r.Ownership(*args)
        bad=copy.deepcopy(self.g);bad["records"][1]["start"]+=1
        with self.assertRaisesRegex(ValueError,"gap"):
            r.validate_catalogs(self.p,bad,2)

def mpi_fixture(comm):
    """Actual MPI rank-owned HDF5 reads on a temporary shared local file."""
    if comm.rank==0:
        tmp=tempfile.TemporaryDirectory()
        path=Path(tmp.name)/"fixture.rhdf";p,q,_=fixture(path)
        inputs=(str(path),p,q)
    else: inputs=None
    path,p,q=comm.bcast(inputs,root=0)
    reports=[]; inputs=[]
    for c in r.iter_owned_native(path,p,q,rank=comm.rank,ranks=comm.size):
        reports.append(c.audit)
        for b in c.iter_candidates(2):inputs.extend(zip(b["global_ids"].tolist(),b["states"].tolist()))
    gathered=comm.gather((reports,inputs),root=0)
    if comm.rank==0:
        records=[a for rr,_ in gathered for a in rr]
        actual=sorted(x for _,ii in gathered for x in ii)
        audit=r.audit_coverage(r.validate_catalogs(p,q,comm.size),records,p,q)
        expected=sorted(x for c in r.iter_owned_native(path,p,q,rank=0,ranks=1)
                        for b in c.iter_candidates(2)
                        for x in zip(b["global_ids"].tolist(),b["states"].tolist()))
        assert actual==expected and len(actual)==audit["eligible_cells"]
        print(f"PASS MPI HDF5 fixture: {comm.size} ranks; {audit['cells']} rows; {len(actual)} candidates; exact serial inputs",flush=True)
    comm.Barrier()
    if comm.rank==0:tmp.cleanup()

if __name__=="__main__":
    import sys
    if "--mpi-fixture" in sys.argv:
        from mpi4py import MPI
        try:mpi_fixture(MPI.COMM_WORLD)
        except Exception:
            import traceback
            traceback.print_exc()
            MPI.COMM_WORLD.Abort(1)
    else:unittest.main()
