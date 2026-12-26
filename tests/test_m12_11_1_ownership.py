"""Focused M12.11.1 geometry/ownership tests, independent of atomic databases."""
import hashlib
import json
import math
from pathlib import Path
import sqlite3
import tempfile
import unittest
import importlib.util

import numpy as np

from chianti_tools.rt.amr_ownership import (
    build_catalog, open_catalog, owned_chunks, iter_owned_chunks, process_owned,
    memory_model, stage_bhw, DTYPE)
from chianti_tools.rt.amr_rays import Ray

# Standalone pilot's deterministic fixture and old serial geometry reference.
_spec=importlib.util.spec_from_file_location("m12111_pilot",
    Path(__file__).resolve().parents[1]/"qualification/amr/qualify_m12_11_1.py")
_pilot=importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_pilot)


class TestOwnership(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path=Path(self.tmp.name)/"leaves.db"
        self.rows=_pilot.fixture(4)

    def build(self, rows=None, **kwargs):
        rows=self.rows if rows is None else rows
        opt=dict(source_sha256=hashlib.sha256(rows.tobytes()).hexdigest(),
            left_cm=[0]*3,right_cm=[1]*3,root_shape=[4]*3,max_level=1,
            expected_rows=len(rows),batch_rows=17)
        opt.update(kwargs)
        return build_catalog(self.path,((i,rows[i:i+17]) for i in range(0,len(rows),17)),**opt)

    def test_global_cover_and_identity(self):
        m=self.build()
        self.assertEqual(m,open_catalog(self.path))
        self.assertEqual(m["covered_finest_cells"],512)
        for ranks in (1,2,3,32):
            seen=[]
            chunks=[]
            for rank in range(ranks):
                for c, ids, rows in iter_owned_chunks(self.path,m,rank,ranks):
                    chunks.append(c)
                    seen.extend(ids.tolist())
                    self.assertEqual(rows.tobytes(),self.rows[ids].tobytes())
                    self.assertLessEqual(len(ids),17)
            self.assertEqual(sorted(seen),list(range(len(self.rows))))
            self.assertEqual(chunks,list(range(m["chunks"])))

    def test_conservative_rank_change_and_restart(self):
        m=self.build()
        rays=_pilot.pilot_rays()
        restart=self.path.parent/"receipts"
        old=[process_owned(self.path,m,r,2,restart,rays=rays,stop_after=2) for r in range(2)]
        self.assertEqual(sum(x["computed"] for x in old),4)
        reports=[process_owned(self.path,m,r,3,restart,rays=rays) for r in range(3)]
        self.assertEqual(sum(x["reused"] for x in reports),4)
        self.assertEqual(sum(x["completed"] for x in reports),m["chunks"])
        self.assertEqual(sum(x["rows_read"] for x in reports),len(self.rows)-4*17)
        np.testing.assert_allclose(np.sum([x["extensive"] for x in reports],axis=0),
                                  [1,3,3e5,-6e5,9e5],rtol=1e-14)
        np.testing.assert_allclose(np.sum([x["chords"] for x in reports],axis=0),
            _pilot.reference(self.rows,4,rays),rtol=2e-12,atol=1e-14)
        final=process_owned(self.path,m,0,1,restart,rays=rays)
        self.assertEqual(final["rows_read"],0)
        self.assertEqual(final["reused"],m["chunks"])

    def test_corrupt_restart_rejected(self):
        m=self.build()
        base=self.path.parent/"receipts"
        process_owned(self.path,m,0,1,base,stop_after=1)
        p=next(base.glob("*.json"))
        obj=json.loads(p.read_text())
        obj["data"]["result"]["rows"]+=1
        p.write_text(json.dumps(obj))
        with self.assertRaisesRegex(ValueError,"restart receipt identity"):
            process_owned(self.path,m,0,1,base)

    def test_changed_ray_rejected(self):
        m=self.build()
        base=self.path.parent/"receipts"
        process_owned(self.path,m,0,1,base,stop_after=1)
        with self.assertRaisesRegex(ValueError,"restart receipt identity"):
            process_owned(self.path,m,0,1,base,rays=(Ray([-1,.5,.5],[1,0,0],3),))

    def test_corrupt_catalog_rejected(self):
        self.build()
        with self.path.open("ab") as f:
            f.write(b"corrupt")
        with self.assertRaisesRegex(ValueError,"catalog database identity"):
            open_catalog(self.path)

    def test_duplicate_geometry_rejected(self):
        rows=self.rows.copy()
        for name in ("source_center_cm","source_width_cm","source_volume_cm3","level"):
            rows[name][-1]=rows[name][0]
        with self.assertRaises(sqlite3.IntegrityError):
            self.build(rows)
        self.assertFalse(self.path.exists())

    def test_native_id_duplicate_rejected(self):
        rows=self.rows.copy()
        rows["grid_id"][-1]=rows["grid_id"][0]
        rows["local_cell_id"][-1]=rows["local_cell_id"][0]
        with self.assertRaises(sqlite3.IntegrityError):
            self.build(rows)

    def test_cross_batch_parent_descendant_rejected(self):
        rows=self.rows.copy()
        child=rows[rows["level"]==1][0].copy()
        parent=child.copy()
        parent["level"]=0
        parent["source_center_cm"]=(np.floor(child["source_center_cm"]*4)+.5)/4
        parent["source_width_cm"]=.25
        parent["source_volume_cm3"]=.25**3
        parent["grid_id"]=9999
        parent["local_cell_id"]=0
        # Remove one child so total count alone cannot establish cover.
        rows=np.r_[rows[1:],np.array([parent],dtype=DTYPE)]
        with self.assertRaisesRegex((ValueError,sqlite3.IntegrityError),"overlap|UNIQUE"):
            self.build(rows,allow_holes=True)

    def test_missing_cell_rejected(self):
        with self.assertRaisesRegex(ValueError,"incomplete global"):
            self.build(self.rows[:-1])

    def test_explicit_partial_selection(self):
        m=self.build(self.rows[:18],allow_holes=True,selection="pilot")
        self.assertLess(m["covered_finest_cells"],m["domain_finest_cells"])
        self.assertEqual(m["rows"],18)

    def test_input_and_process_memory_guards(self):
        with self.assertRaises(MemoryError):
            self.build(max_work_bytes=1)
        m=self.build()
        self.assertGreater(memory_model(100)["estimated_working_bytes"],memory_model(50)["estimated_working_bytes"])
        with self.assertRaises(MemoryError):
            next(iter_owned_chunks(self.path,m,0,1,max_work_bytes=1))
        with self.assertRaises(MemoryError):
            process_owned(self.path,m,0,1,self.path.parent/"receipts",max_work_bytes=1)

    def test_native_lattice_violation(self):
        rows=self.rows.copy()
        rows["source_center_cm"][0,0]+=.01
        with self.assertRaisesRegex(ValueError,"dyadic lattice"):
            self.build(rows)

    def test_refuse_overwrite(self):
        self.build()
        with self.assertRaises(FileExistsError):
            self.build()

    @unittest.skipUnless(importlib.util.find_spec("h5py"),"optional h5py unavailable")
    def test_schema_v2_rhdf_hyperslabs(self):
        import h5py
        rows=self.rows.copy()
        # Reference voxel grid is intentionally not the AMR root grid.
        pos=rows["source_center_cm"]
        vox=np.floor(pos*2).astype(int)
        rows["voxel_id"]=(vox[:,0]*2+vox[:,1])*2+vox[:,2]
        rows["voxel_center_cm"]=(vox+.5)/2
        fpath=self.path.parent/"fixture.rhdf"
        with h5py.File(fpath,"w") as f:
            f.create_dataset("members",data=rows,chunks=(11,))
            f.attrs.update(dict(schema_version=2,complete=True,
                assignment="source cell center; one row per active cell",
                volume_semantics="full source-cell volume, not voxel overlap",
                voxel_order="C: id = (ix * Ny + iy) * Nz + iz",
                source_cell_count=len(rows),shape_xyz=[2,2,2],left_edge_cm=[0,0,0],
                radial_origin_cm=[0,0,0],bulk_velocity_km_s=[0,0,0],pixel_size_cm=.5,
                assumptions=json.dumps(dict(mu=.6,hydrogen_mass_fraction=.7)),
                time_s=0.,source_mass_g=3.,assigned_mass_g=3.))
        m=stage_bhw(fpath,self.path,root_shape=[4]*3,max_level=1,start=3,stop=41,batch_rows=7)
        self.assertEqual(m["selection"],[3,41])
        self.assertTrue(m["allow_holes"])
        for _,ids,staged in iter_owned_chunks(self.path,m,0,1):
            self.assertEqual(staged.tobytes(),rows[ids].tobytes())


if __name__=="__main__":
    unittest.main()
