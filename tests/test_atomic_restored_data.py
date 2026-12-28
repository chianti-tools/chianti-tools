"""Packaging/data-reader regression for original restored atomic files."""
import hashlib
import os
import json
from pathlib import Path
import unittest

from chianti_tools import rt
from chianti_tools.rt import high_temperature_data

SOURCE_ROOT = Path(__file__).resolve().parents[1] / "atomic"
ROOT = Path(os.environ.get("CHIANTI_TOOLS_ATOMIC_ROOT", str(SOURCE_ROOT)))
MANIFEST = SOURCE_ROOT / "RESTORED-DATA-SHA256.json"
MANIFEST_SHA256 = "6cdcaf762477b8ef707e82d004d4223e7ac991be12643c1d120f77ffa575dd0c"


@unittest.skipUnless((ROOT/"col/cfit.dat").is_file(), "authorized external atomic payload required")
class TestRestoredAtomicData(unittest.TestCase):
    def test_original_bytes(self):
        raw = MANIFEST.read_bytes()
        self.assertEqual(hashlib.sha256(raw).hexdigest(), MANIFEST_SHA256)
        inventory = json.loads(raw)
        self.assertEqual(inventory["restored_count"], 56)
        self.assertEqual(len(inventory["files"]), 56)
        for name, identity in inventory["files"].items():
            with self.subTest(name=name):
                data = (ROOT / name).read_bytes()
                self.assertEqual(len(data), identity["bytes"])
                self.assertEqual(hashlib.sha256(data).hexdigest(), identity["sha256"])

    def test_gf2012_and_compton_readers(self):
        cooling = rt.GnatFerlandCooling(ROOT / "cooling")
        for z in range(1, 31):
            t, ions, cie = cooling.element_table(z)
            self.assertEqual(ions.shape, (len(t), z + 1))
            self.assertEqual(cie.shape, t.shape)
        self.assertEqual(len(cooling.source_sha256), 30)
        kernel = rt.XstarComptonKernel(ROOT / "compton/coheat.dat")
        self.assertEqual(kernel.kernel.shape, (101, 101))

    def test_fs10_all_tables(self):
        model = rt.FS10Deposition(ROOT / "sec")
        self.assertEqual(len(model.source_sha256), 14)
        self.assertEqual(len(model.energy_eV), 258)
        self.assertEqual(model.high_energy, "unresolved")

    def test_fluorescence_and_charge_exchange(self):
        self.assertTrue(rt.FluorescenceYields(ROOT / "auger/table3").records)
        self.assertTrue(rt.ChargeExchangeFits(ROOT / "cx/CHXDAT.txt").rows)

    def test_high_temperature_opt_in_and_identity(self):
        with self.assertRaises(ValueError):
            high_temperature_data.load(ROOT)
        data = high_temperature_data.load(ROOT, confirm_private_approximate=True)
        self.assertEqual(data.scaling.shape, (30, 30))
        self.assertTrue(data.rr)
        self.assertTrue(data.dr_inventory)
        supplied = json.loads((ROOT / high_temperature_data.MANIFEST_PATH).read_text())
        self.assertIs(supplied["public_distribution"], False)


if __name__ == "__main__":
    unittest.main()
