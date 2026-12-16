"""New M12.8f controls; no historic physics replay."""
import copy
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from chianti_tools.rt import bhw_prepare as b
from chianti_tools.synth.readers.blackholeweather import MEMBER_DTYPE, _as_cells, _validate
from chianti_tools.synth.readers._common import PC, MH, MYR
from chianti_tools.synth.model import Composition


class Preparation(unittest.TestCase):
    def setUp(self):
        # Mixed 2^3 root mesh; one root split into 8 children, total 15.
        entries=[]
        for ix in np.ndindex(2,2,2):
            if ix==(0,0,0):
                entries.extend((np.array(c)*.5+.25,.5,1) for c in np.ndindex(2,2,2))
            else:entries.append((np.array(ix)+.5,1.,0))
        self.rows=np.zeros(len(entries),dtype=MEMBER_DTYPE)
        for i,(p,w,l) in enumerate(entries):
            j=np.floor(p).astype(int)
            r=self.rows[i]
            r["voxel_id"]=np.ravel_multi_index(tuple(j),(2,2,2))
            r["voxel_center_cm"]=(j+.5)*10*PC
            r["source_center_cm"]=p*10*PC
            r["source_width_cm"]=w*10*PC
            r["source_volume_cm3"]=(w*10*PC)**3
            r["level"]=l;r["local_cell_id"]=i
        self.rows["density_g_cm3"]=np.arange(1,16)*1e-24
        self.rows["temperature_K"]=np.geomspace(1,2.5e10,15)
        self.rows["temperature_K"][4:6]=[1e4,1e8]
        self.rows["pressure_erg_cm3"]=1e-10
        self.rows["velocity_km_s"]=np.arange(45).reshape(-1,3)
        self.rows["nH_cm3"]=.62*self.rows["density_g_cm3"]/MH
        self.rows["metallicity_solar"]=1
        self.rows["sigma_subgrid_1d_km_s"]=np.nan
        mass=float(np.sum(self.rows["source_volume_cm3"]*self.rows["density_g_cm3"]))
        self.meta=dict(schema_version=2,source_cell_count=15,shape_xyz=[2,2,2],
                       left_edge_cm=[0.,0.,0.],pixel_size_cm=10*PC,time_s=MYR,
                       assumptions=dict(mu=.6,hydrogen_mass_fraction=.62),
                       source_mass_g=mass,assigned_mass_g=mass)
        self.comp=Composition.hydrogen_helium(.1)

    def chunks(self,size=4):
        for i in range(0,len(self.rows),size):
            r=self.rows[i:i+size]
            _validate(r,self.meta)
            yield _as_cells(r,self.meta,"fixture")

    def catalog(self,size=4,sha="a"*64):
        return b.build_catalog(self.chunks(size),self.meta,self.comp,snapshot_sha256=sha,
                               chunk_size=size,allow_composition_mismatch=True)

    def test_native_partition_and_conservation(self):
        c=self.catalog()
        self.assertEqual(c["geometry"]["level_counts"],{0:7,1:8})
        self.assertEqual(c["geometry"]["root_dimensions"],[2]*3)
        self.assertEqual(c["geometry"]["uncovered_finest_cells"],0)
        self.assertEqual(sum(x["cells"] for x in c["flag_bins"].values()),15)
        self.assertEqual(c["records"][-1]["stop"],15)
        self.assertIsNone(c["radiation_source"])

    def test_provisional_scope_and_preserved_fields(self):
        p=b.prepare_chunk(_as_cells(self.rows,self.meta,"fixture"),self.comp,
                          allow_composition_mismatch=True)
        for name in MEMBER_DTYPE.names:np.testing.assert_array_equal(p.cells.members[name],self.rows[name])
        np.testing.assert_allclose(p.hydrogen_density_adopted,self.rows["density_g_cm3"]/self.comp.mass_per_hydrogen)
        self.assertNotEqual(p.flags[0],0)
        self.assertEqual(p.flags[4],0);self.assertEqual(p.flags[5],0)
        self.assertEqual(p.flags[-1]&b.ABOVE_WARM,b.ABOVE_WARM)
        self.assertEqual(int(np.sum(p.eligible_geometry_temperature)),int(np.sum(p.flags==0)))

    def test_composition_and_export_consistency(self):
        c=next(self.chunks())
        with self.assertRaisesRegex(ValueError,"allow_composition"):
            b.prepare_chunk(c,self.comp)
        self.rows["nH_cm3"][0]*=2
        with self.assertRaisesRegex(ValueError,"exported n_H"):
            self.catalog()

    def test_chunk_size_invariant_leaf_and_masks(self):
        a=self.catalog(4);c=self.catalog(7)
        self.assertEqual(a["geometry"]["level_counts"],c["geometry"]["level_counts"])
        for k in a["flag_bins"]:
            self.assertEqual(a["flag_bins"][k]["cells"],c["flag_bins"][k]["cells"])
            self.assertAlmostEqual(a["flag_bins"][k]["mass_g"]/c["flag_bins"][k]["mass_g"],1.)
        self.assertEqual(a["ranges"],c["ranges"])

    def test_duplicate_leaf_rejected_even_if_mass_adjusted(self):
        self.rows[1]=self.rows[0]
        mass=float(np.sum(self.rows["source_volume_cm3"]*self.rows["density_g_cm3"]))
        self.meta.update(source_mass_g=mass,assigned_mass_g=mass)
        with self.assertRaisesRegex(ValueError,"global leaf geometry failed"):
            self.catalog()

    def test_catalog_replay_and_tampering(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"fixture";path.write_bytes(b"test")
            c=self.catalog(sha=b.digest(path))
            with patch.object(b,"blackholeweather_metadata",return_value=self.meta), patch.object(
                b,"iter_blackholeweather",side_effect=lambda *_a,**_k:self.chunks()):
                rows=list(b.iter_prepared_cells(path,c))
                self.assertEqual(sum(len(x.flags) for x in rows),15)
                bad=copy.deepcopy(c);bad["records"][1]["rows_sha256"]="0"*64
                with self.assertRaisesRegex(ValueError,"chunk identity"):
                    list(b.iter_prepared_cells(path,bad))
                path.write_bytes(b"changed")
                with self.assertRaisesRegex(ValueError,"snapshot identity"):
                    list(b.iter_prepared_cells(path,c))

    def test_real_hdf5_fixture_catalog_replay(self):
        try:
            import h5py
        except ImportError:
            self.skipTest("optional h5py not installed")
        import json
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"fixture.rhdf"
            with h5py.File(path,"w") as f:
                f.create_dataset("members",data=self.rows,chunks=(4,),compression="gzip")
                meta=dict(self.meta,complete=True,
                          assignment="source cell center; one row per active cell",
                          volume_semantics="full source-cell volume, not voxel overlap",
                          voxel_order="C: id = (ix * Ny + iy) * Nz + iz",
                          radial_origin_cm=[0.,0.,0.],bulk_velocity_km_s=[0.,0.,0.])
                meta["assumptions"]=json.dumps(meta["assumptions"])
                f.attrs.update(meta)
            metadata=b.blackholeweather_metadata(path)
            c=b.build_catalog(b.iter_blackholeweather(path,chunk_size=4),metadata,self.comp,
                              snapshot_sha256=b.digest(path),chunk_size=4,
                              allow_composition_mismatch=True)
            self.assertEqual(sum(len(p.flags) for p in b.iter_prepared_cells(path,c)),15)

    def test_field_hash_preserves_byte_order_and_changes(self):
        ref=b.row_digest(self.rows)
        self.assertEqual(ref,b.row_digest(self.rows.astype(MEMBER_DTYPE.newbyteorder(">"))))
        self.rows["velocity_km_s"][0,0]+=1
        self.assertNotEqual(ref,b.row_digest(self.rows))


if __name__=="__main__":unittest.main()
