import sys,json,math,unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'qualification/rt'))
from qualify_m12_8e2 import translated_xstar_parameters,native_energy_grid
from chianti_tools.rt.reference_models import ReferenceCase
from chianti_tools.rt.xstar_onezone import shape,MOMENT_RTOL,input_audit
from qualify_m12_8e1 import translated_cloudy_deck

class TestXstarNormalization(unittest.TestCase):
    def setUp(self):
        self.c=ReferenceCase.from_descriptor(json.loads((ROOT/'qualification/private/m12_8e/diagnostic/canonical-inner.json').read_text()))
        self.r=json.loads((ROOT/'qualification/private/m12_8e1/diagnostic/receipt.json').read_text())
    def test_native_grid_against_archived_samples(self):
        g=native_energy_grid(19999)
        self.assertEqual(len(g),19999)
        for k,v in self.r['sampled_native_grid'].items():
            self.assertLess(abs(g[int(k)]/v-1),1e-5)
    def test_independent_normalization_and_geometry(self):
        p0=self.r['original_parameters'];sp,_=shape(self.c)
        p,info=translated_xstar_parameters(self.c,sp,p0)
        self.assertEqual(set(k for k in p if p[k]!=p0[k]),{'rlrad38','rlogxi'})
        self.assertAlmostEqual(info['input_factor'],self.r['predicted_normalization_factor'],places=12)
        self.assertAlmostEqual(p['rlrad38']/p0['rlrad38'],10**(p['rlogxi']-p0['rlogxi']),places=13)
        self.assertAlmostEqual(info['first_interval_eV'][0],13.593000616725183,places=8)
        self.assertAlmostEqual(info['first_interval_eV'][1],13.603548007359713,places=8)
    def test_audit_unchanged_and_cloudy_translation_retained(self):
        self.assertEqual(MOMENT_RTOL,.001)
        p,info=translated_xstar_parameters(self.c,shape(self.c)[0],self.r['original_parameters'])
        self.assertLess(abs(self.r['observed_actual_Fion_over_canonical']*info['input_factor']-1),3e-5)
        self.assertAlmostEqual(translated_cloudy_deck(self.c,self.c.column_cm2,.1)[3]['input_factor'],1.0012939731206985,places=12)
        self.assertEqual(input_audit.__module__,'chianti_tools.rt.xstar_onezone')
if __name__=='__main__':unittest.main()
