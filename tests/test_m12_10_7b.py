"""Architecture/ABI checks only; numerical tests remain M12.10.7/a."""
import ctypes
import os
from pathlib import Path
import unittest

CPP=Path(__file__).resolve().parents[1]/'src/chianti_tools/cpp'
LIB=Path(os.environ.get('CHIANTI_M12107_LIBRARY',CPP/'libctrt.so'))
AMR_SYMBOLS=(
    'ct_rt_amr_version','ct_rt_amr_threads','ct_rt_amr_count','ct_rt_amr_fill',
    'ct_rt_amr_columns','ct_rt_amr_tau','ct_rt_fused_version','ct_rt_fused_transport',
    'ct_rt_pie_residual','ct_rt_prepared_balance','ct_rt_formal_path','ct_rt_voigt_args',
    'ct_rt_voigt_scale','ct_rt_emergent_march','ct_rt_bvh_paths','ct_rt_scatter_sweep')
RETIRED=('ct_rt_amr_transport','ct_rt_amr_pie','ct_rt_rates','ct_rt_absorption','ct_rt_emergent')

class Architecture(unittest.TestCase):
    def test_radial_abi(self):
        if not LIB.is_file(): self.skipTest('build radial native library first')
        lib=ctypes.CDLL(str(LIB))
        for name in AMR_SYMBOLS:
            self.assertTrue(hasattr(lib,name),name)
        for name in ('ct_rt_abi_version','ct_rt_amr_version','ct_rt_fused_version','ct_rt_equilibrium_version'):
            f=getattr(lib,name);f.argtypes=[];f.restype=ctypes.c_int
            self.assertEqual(f(),1,name)
    def test_sources_and_header(self):
        for stem in RETIRED:
            self.assertFalse((CPP/(stem+'.cpp')).exists(),f'retired source {stem}')
        for stem in ('ct_rt_amr','ct_rt_amr_geometry','ct_rt_equilibrium','ct_rt_transfer','ct_rt_scattering'):
            self.assertTrue((CPP/(stem+'.cpp')).is_file())
        header=(CPP/'ct_rt_amr.hpp').read_text()
        for symbol in AMR_SYMBOLS:self.assertEqual(header.count(symbol+'('),1,symbol)
        recipe=(CPP/'Makefile.radial').read_text()
        for stem in RETIRED:self.assertNotIn(stem+'.cpp',recipe)

if __name__=='__main__':unittest.main()
