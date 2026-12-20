import tempfile
import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt import high_temperature_data as d


def scaling():
    return '\n'.join(f'{z} {q} 1.0' for z in range(1,31) for q in range(z))


def dr():
    return ('DR (C)20230512\nZ N M W C1 C2 C3 C4 C5 C6 C7 C8 C9\n'
            '2 1 1 2 1.0D-3 -1.0D-5\n'
            'Z N M W E1 E2 E3 E4 E5 E6 E7 E8 E9\n'
            '2 1 1 2 100 200\n')


class TestStandaloneData(unittest.TestCase):
    def test_scaling_complete(self):
        a=d.read_scaling(scaling())
        self.assertEqual(a.shape,(30,30))
        np.testing.assert_array_equal(a,np.tri(30))
    def test_scaling_missing(self):
        with self.assertRaises(ValueError):d.read_scaling(scaling().rsplit('\n',1)[0])
    def test_scaling_duplicate(self):
        with self.assertRaises(ValueError):d.read_scaling(scaling()+'\n1 0 1')
    def test_scaling_invalid_charge(self):
        with self.assertRaises(ValueError):d.read_scaling(scaling().replace('1 0 1.0','1 1 1.0',1))
    def test_scaling_nonfinite(self):
        with self.assertRaises(ValueError):d.read_scaling(scaling().replace('1.0','nan',1))
    def test_dr_paired_signed(self):
        self.assertEqual(d.read_badnell_dr_2023(dr()),{(2,1,1,2):((.001,-.00001),(100.,200.))})
    def test_dr_missing_pair(self):
        with self.assertRaises(ValueError):d.read_badnell_dr_2023(dr().replace('2 1 1 2 100 200','3 1 1 2 100 200'))
    def test_dr_mismatched_terms(self):
        with self.assertRaises(ValueError):d.read_badnell_dr_2023(dr().replace('100 200','100'))
    def test_dr_duplicate(self):
        with self.assertRaises(ValueError):d.read_badnell_dr_2023(dr()+'2 1 1 2 100 200\n')
    def test_dr_bad_energy(self):
        with self.assertRaises(ValueError):d.read_badnell_dr_2023(dr().replace('100 200','-100 200'))
    def test_dr_version(self):
        with self.assertRaises(ValueError):d.read_badnell_dr_2023(dr().replace('20230512','20230511'))
    def test_explicit_private_optin(self):
        with self.assertRaisesRegex(ValueError,'opt-in'):d.load('/nonexistent')
    def test_manifest_corruption(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/d.MANIFEST_PATH;p.parent.mkdir()
            p.write_text('{}')
            with self.assertRaisesRegex(ValueError,'manifest identity'):d.load(tmp,confirm_private_approximate=True)
