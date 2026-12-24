"""Public input-kit validation tests; no licensed data or MPI needed."""
from pathlib import Path
import importlib.util
import tempfile
import tarfile
import io
import hashlib
import json
import unittest
import sys
from unittest.mock import patch

P=Path(__file__).resolve().parents[1]/"examples/bhw_uniform64/prepare_inputs.py"
spec=importlib.util.spec_from_file_location("bhw_example_inputs",P)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)

class ExampleInputTests(unittest.TestCase):
    def test_reference_manifest(self):
        d=m.manifest()
        self.assertEqual(len(d["archives"]),9)
        self.assertEqual(len(d["legacy_line_provenance"]),9)
        self.assertEqual(len(d["snapshot_sha256"]),64)
        self.assertEqual(d["xray_inventory_validation"]["counts"]["identified_components"],18)
        for spec in d["archives"].values():
            self.assertEqual(len(spec["sha256"]),64)
            for member in spec["members"].values():
                self.assertEqual(len(member["sha256"]),64)
                self.assertFalse(Path(member["file"]).is_absolute())
                self.assertNotIn("..",Path(member["file"]).parts)
    def test_shared_pg1211_sed(self):
        import numpy as np
        from chianti_tools.rt.sed import SED, RYD_EV
        path = P.parent.parent / "sed" / "pg1211_spectrum.dat"
        meta = m.manifest()["physical_input_metadata"]
        self.assertEqual(m.sha(path), meta["sed_sha256"])
        sed = SED.from_shape(path, format="nu_nuFnu",
                             ionizing_luminosity_erg_s=1.567e45)
        self.assertEqual(len(sed.energy_eV), 40)
        np.testing.assert_allclose(sed.ionizing_luminosity(RYD_EV, 1000*RYD_EV), 1.567e45,
                                   rtol=2e-12, atol=0)

    def test_legacy_line_wavelength_matching(self):
        # Exercise the real matcher using the frozen transition metadata.
        # The live CHIANTI files and full level solve are separate checks.
        from chianti_tools import emissivity
        from chianti_tools.rt.bhw_pie_emission import DEFAULT_LINES
        expected = m.manifest()["legacy_line_provenance"]
        self.assertEqual(len(DEFAULT_LINES), len(expected))
        for spec, ref in zip(DEFAULT_LINES, expected):
            label, ion, wave, levels, tol = spec
            with self.subTest(line=label):
                self.assertEqual((label, ion, wave, levels),
                                 (ref["label"], ref["ion"],
                                  ref["requested_wavelength_A"], ref["nlevels"]))
                # Include the other selected transitions of the same ion,
                # notably both members of the [S II] doublet.
                group = [p for p in expected if p["ion"] == ion]
                aij = dict(wavelength=[p["matched_wavelength_A"] for p in group],
                           level1=[p["lower_level"] for p in group],
                           level2=[p["upper_level"] for p in group],
                           a_value=[1.] * len(group))
                match = emissivity.match_wavelengths_in_aij(
                    wave, aij, nlevels=levels, max_delta=tol)[0]
                self.assertEqual(match["matched_wavelength"], ref["matched_wavelength_A"])
                self.assertEqual((match["lower_level"], match["upper_level"]),
                                 (ref["lower_level"], ref["upper_level"]))

    def test_authentication_no_overwrite(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);archive=root/"a.tar.gz";data=b"test"
            with tarfile.open(archive,"w:gz") as t:
                info=tarfile.TarInfo("private/one");info.size=len(data)
                t.addfile(info,io.BytesIO(data))
            ref={"archives":{"a.tar.gz":{"sha256":m.sha(archive),"members":{
                 "private/one":{"file":"one","sha256":hashlib.sha256(data).hexdigest()}}}}}
            with patch.object(m,"manifest",return_value=ref):
                m.extract(root,root/"inputs")
                self.assertEqual((root/"inputs/one").read_bytes(),data)
                with self.assertRaises(FileExistsError):m.extract(root,root/"inputs")
                (root/"inputs/one").write_bytes(b"bad")
                with self.assertRaises(ValueError):m.verify_inputs(root/"inputs")
                archive.write_bytes(b"wrong")
                with self.assertRaises(ValueError):m.extract(root,root/"broken")
                self.assertFalse((root/"broken").exists())

    def test_direct_input_receipt_no_archive(self):
        ref=m.manifest();meta=ref["physical_input_metadata"]
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            for name in m.BASE_FILES|m.ADVANCED_FILES:
                path=root/name;path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(name.encode())
            files={name:m.sha(root/name) for name in m.BASE_FILES|m.ADVANCED_FILES}
            rec=dict(schema="bhw-direct-inputs-v2",snapshot_sha256=ref["snapshot_sha256"],
                sed_sha256=meta["sed_sha256"],rate_inventory_sha256=meta["rate_inventory_sha256"],
                atomic_manifest_sha256=ref["restored_manifest_sha256"],line_set="advanced33",files=files,
                ionizing_luminosity_erg_s=2e45,line_coefficients={"generated":True,"recipe_sha256":meta["line_support_recipe_sha256"]})
            (root/"input_receipt.json").write_text(json.dumps(rec))
            self.assertEqual(set(m.verify_inputs(root)),m.BASE_FILES|m.ADVANCED_FILES|{"input_receipt.json"})
            (root/"profile_reference.npz").write_bytes(b"not authenticated")
            with self.assertRaises(ValueError):m.verify_inputs(root)
            (root/"profile_reference.npz").unlink()
            (root/"prepared.json").write_bytes(b"changed")
            with self.assertRaises(ValueError):m.verify_inputs(root)

    def test_source_metadata_no_historical_outputs(self):
        d=m.manifest()["physical_input_metadata"]
        self.assertEqual(len(d["line_names"]),33)
        self.assertEqual(len(d["atomic_numbers"]),33)
        self.assertEqual(len(d["wavelength_A"]),33)
        self.assertEqual(len(d["sed_sha256"]),64)
        self.assertNotIn("baseline_power_erg_s",d)

    def test_recipe_only_support_metadata(self):
        q=json.loads(P.with_name("line_support_recipe.json").read_text())
        self.assertEqual(len(q["hydrogenic"]),10)
        self.assertEqual(len(q["extension"]),6)
        self.assertEqual(len(q["high_rr"]),6)
        self.assertEqual(sum(len(i["components"]) for i in q["xray_ions"]),18)
        self.assertEqual(next(i for i in q["xray_ions"] if i["label"]=="SXVI")["points"],[])
        def walk(x):
            if isinstance(x,dict):
                for key,value in x.items():
                    self.assertNotIn(key,{"coefficient","coefficient_erg_cm3_s","power_erg_s"})
                    walk(value)
            elif isinstance(x,list):
                for item in x:walk(item)
        walk(q)
        self.assertEqual(m.sha(P.with_name("line_support_recipe.json")),m.manifest()["physical_input_metadata"]["line_support_recipe_sha256"])

    def test_xray_sample_policy(self):
        # Synthetic existing kernels; verify a masked node or changed support
        # cannot become scientific coverage merely because it is positive.
        from unittest.mock import patch
        with patch.object(sys,"path",[str(P.parent)]+sys.path):
            import line_coefficients as g
        pt={x:dict(T_K=x,status="computed_finite_bound_model",coefficient_erg_cm3_s=[x*1e-30],density_enabled=[True]) for x in (1.,2.,4.)}
        g.check_interval(pt,1,1.,4.,[2.],[True],.005)
        pt[2.]["density_enabled"]=[False]
        g.check_interval(pt,1,1.,4.,[2.],[False],.005)
        with self.assertRaises(ValueError):g.check_interval(pt,1,1.,4.,[2.],[True],.005)
        pt[2.]["density_enabled"]=[True];pt[2.]["coefficient_erg_cm3_s"]=[9e-30]
        with self.assertRaises(ValueError):g.check_interval(pt,1,1.,4.,[2.],[True],.005)

    def test_live_like_xray_regeneration_point(self):
        import numpy as np
        from chianti_tools import io
        with patch.object(sys,"path",[str(P.parent)]+sys.path):
            import line_coefficients as g
        def lv(i,conf,term,j,energy):
            return io.Level(i,conf,term,int(term[0]),term[1],j,2*j+1,energy,energy,energy)
        levels=[lv(1,"1s","2S",.5,0),lv(2,"2p","2P",.5,1e7),lv(3,"2p","2P",1.5,1.01e7)]
        rad=[io.RadiativeTransition(1,2,2.1,1.,4.e8),io.RadiativeTransition(1,3,2.,1.,8.e8)]
        rows=[io.CollisionTransition(1,i,1.,1.,1.,2,2.,np.array([0.,.5,1.]),np.ones(3),"scups") for i in (2,3)]
        comps=g.x.identify("FeXXVI",levels,rad)
        model=g.x.BoundCascade(levels,rad,rows,comps,3e7)
        T=1e7;point=g.xpoint(model,T,{"status":"computed_finite_bound_model","density_enabled":[True,True]})
        np.testing.assert_allclose(point["coefficient_erg_cm3_s"],model.cascade(model.collision_matrix(T)),rtol=1e-12)
        with self.assertRaises(ValueError):
            g.xpoint(model,T,{"status":"computed_finite_bound_model","density_enabled":[False,True]})

if __name__=="__main__":unittest.main()
