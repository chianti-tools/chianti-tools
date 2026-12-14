"""Focused new actual-profile adapter and source-policy regression."""
import tempfile
import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.superwind_rt import (archived_sed,shell_grid,grid_for_source,prepare_direct,native_replay,normalized_error,SOURCE_MEMBER,deposition_mask,_TailGuard)
from chianti_tools.rt.sed import SED
from chianti_tools.rt.state import IonLayout,PlasmaState
from chianti_tools.rt.radial_native import native_radial_status
from chianti_tools.rt.superwind_audit import PC
ROOT=Path(__file__).resolve().parents[1]
def config():
    return {'sed':{'enabled':'true','sed_filename':'./'+SOURCE_MEMBER,'sed_format':'starburst','sed_component':'stellar','sed_time_evolution':'false','energy_min_ev':'1','energy_max_ev':'1e5'},'radiation_transfer':{'enabled':'true'}}
class TestSourceAndGeometry(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.p=Path(self.tmp.name)/'source'
        self.p.write_text('1000000 91 30 29 20\n1000000 1000 32 31 20\n1000000 10000 33 32 20\n')
    def tearDown(self):self.tmp.cleanup()
    def test_sed_stellar(self):
        s=archived_sed(config(),self.p)
        self.assertGreater(s.photon_rate(1,1e5),0);self.assertEqual(s.evaluate(1e5),0)
        np.testing.assert_array_equal(s.energy_eV,SED.from_starburst99(self.p,component='stellar').energy_eV)
    def test_sed_time(self):
        c=config();c['sed']['sed_time_evolution']='true'
        with self.assertRaises(ValueError):archived_sed(c,self.p)
    def test_sed_override(self):
        c=config();c['sed']['sed_luminosity']='1e44'
        with self.assertRaises(ValueError):archived_sed(c,self.p)
    def test_sed_local_block(self):
        c=config();c['radiation_transfer']['use_global_sed']='false'
        with self.assertRaises(ValueError):archived_sed(c,self.p)
    def test_sed_wrong_band(self):
        c=config();c['sed']['energy_min_ev']='2'
        with self.assertRaises(ValueError):archived_sed(c,self.p)
    def test_sed_wrong_file(self):
        c=config();c['sed']['sed_filename']='other'
        with self.assertRaises(ValueError):archived_sed(c,self.p)
    def test_support_edges(self):
        s=archived_sed(config(),self.p);g=grid_for_source(s,30)
        self.assertIn(s.energy_eV[-1],g.edges_eV)
        b=g.bin(s);self.assertTrue(np.all(b.photon_rate_s[g.edges_eV[:-1]>=s.energy_eV[-1]]==0))
        self.assertAlmostEqual(b.luminosity_erg_s.sum()/s.ionizing_luminosity(1,1e5),1,places=13)
    def test_exact_faces(self):
        g=shell_grid([1.,1.25],[1.25,2.]);np.testing.assert_array_equal(g.faces_cm,np.array([1,1.25,2])*PC)
    def test_gap(self):
        with self.assertRaises(ValueError):shell_grid([1,1.3],[1.25,2])
    def test_overlap(self):
        with self.assertRaises(ValueError):shell_grid([1,1.2],[1.25,2])
    def test_bad_error(self):
        with self.assertRaises(ValueError):normalized_error([1,2],[1],[1])
    def test_deposition_tail_only(self):
        from chianti_tools.rt.state import RadiationField
        f=RadiationField([1.,2.,3.],[[1e-210,1e10]],[[2e-222,4e-2]])
        m=deposition_mask(f.photon_intensity_cm2_s,f.energy_intensity_erg_cm2_s)
        np.testing.assert_array_equal(m,[[True,False]])
        g=_TailGuard(None).field(f)
        np.testing.assert_array_equal(g.photon_intensity_cm2_s,[[0,1e10]])
        np.testing.assert_array_equal(g.energy_intensity_erg_cm2_s,[[0,4e-2]])
    def test_empty_scale(self):
        self.assertEqual(normalized_error([0,1],[0,1],[0,1]),0)
@unittest.skipUnless(native_radial_status()['available'],'native radial library required')
class TestReplay(unittest.TestCase):
    def test_vacuum_and_absorber(self):
        layout=IonLayout((1,));sed=SED([1.,13.6,20.,100.],[1e30]*4)
        p,src=prepare_direct(ROOT/'atomic',layout,sed,nominal=30)
        grid=shell_grid([1,2],[2,3])
        for nh in (0,10):
            state=PlasmaState(layout,[1e4,1e4],[nh,nh],[1],[[1,0],[1,0]])
            before=state.fractions.copy();row,arr=native_replay(p,src,grid,state,1)
            np.testing.assert_array_equal(state.fractions,before)
            self.assertLessEqual(max(row['errors'].values()),2e-12)
            self.assertEqual(arr['band_face_Q'].shape,(3,8))
            if nh==0:self.assertAlmostEqual(row['ionizing_escape_fraction'],1)
            else:self.assertLess(row['ionizing_escape_fraction'],1)
