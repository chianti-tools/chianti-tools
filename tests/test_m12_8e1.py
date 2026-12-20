import json
import math
import sys
import unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'qualification/rt'))
from qualify_m12_8e1 import translated_cloudy_deck,H_I_EDGE_EV
from chianti_tools.rt.cloudy_onezone import deck, MOMENT_RTOL
from chianti_tools.rt.reference_models import ReferenceCase,planned_cases,moments
from chianti_tools.rt.sed import RYD_EV

class TestEdgeTranslation(unittest.TestCase):
    def setUp(self):
        self.case=ReferenceCase.from_descriptor(json.loads((ROOT/'qualification/private/m12_8e/diagnostic/canonical-inner.json').read_text()))
    def test_native_deck_only_normalization_changes(self):
        for col,res in ((self.case.column_cm2,.1),(self.case.column_cm2/10,.05)):
            old,shape0,loss0=deck(self.case,col,res)
            new,shape1,loss1,info=translated_cloudy_deck(self.case,col,res)
            change=[(a,b) for a,b in zip(old.splitlines(),new.splitlines()) if a!=b]
            self.assertEqual(len(old.splitlines()),len(new.splitlines()))
            self.assertEqual(len(change),1)
            self.assertTrue(all(s.startswith('ionization parameter ') for s in change[0]))
            self.assertEqual(shape0,shape1)
            self.assertEqual(loss0,loss1)
            self.assertEqual(info['canonical_case_sha256'],self.case.identity)
            self.assertAlmostEqual(info['input_factor'],1.0012939731206985,places=12)
            self.assertAlmostEqual(info['translated_log_U_H'],2.6584613746825436,places=12)
    def test_no_photons_between_edges(self):
        c=planned_cases()[0]
        self.assertGreaterEqual(c.spectrum.energy_eV[0],RYD_EV)
        old,shape,loss=deck(c,c.column_cm2,.1)
        new,shape1,loss1,info=translated_cloudy_deck(c,c.column_cm2,.1)
        self.assertEqual(info['input_factor'],1.)
        self.assertEqual(old,new)
    def test_normalization_not_output_fit(self):
        c=self.case
        info=translated_cloudy_deck(c,c.column_cm2,.1)[3]
        expected=c.spectrum.photon_rate(H_I_EDGE_EV)/c.spectrum.photon_rate(RYD_EV)
        self.assertAlmostEqual(info['input_factor'],expected,places=14)
        self.assertEqual(MOMENT_RTOL,.001)
        receipt=json.loads((ROOT/'qualification/private/m12_8e/diagnostic/receipt.json').read_text())
        self.assertGreater(abs(1-receipt['observed_actual_over_target']),MOMENT_RTOL)
        self.assertLess(abs(1-receipt['observed_actual_over_target']*expected),2e-5)
if __name__=='__main__':unittest.main()
