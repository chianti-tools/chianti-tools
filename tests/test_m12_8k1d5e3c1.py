import unittest
from types import SimpleNamespace as N
from pathlib import Path
import sys
import numpy as np
from chianti_tools.rt import hydrogenic_born as b
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
import qualify_m12_8k1d5e3c1 as q

class TestHydrogenicBorn(unittest.TestCase):
    def test_terms(self):
        self.assertEqual(len(b.TERMS)*len(b.Z_LIST),140)
        for n,l in b.TERMS:
            self.assertAlmostEqual(float(b.radial_form(n,l,0)),0,places=14)
    def test_independent_radial(self):
        for n,l in b.TERMS:
            self.assertAlmostEqual(float(b.radial_form(n,l,.8)),b.radial_reference(n,l,.8),places=9)
    def test_1s2p_dipole_limit(self):
        # Exact f=8192/19683; GOS at q->0, f = 2*dE*(2l+1)*I²/q².
        # I includes spherical Bessel j1~qr/3.
        x=1e-5;v=float(b.radial_form(2,1,x));f=2*.375*3*v*v/x**2
        self.assertAlmostEqual(f,8192/19683,places=8)
    def test_threshold_and_no_extrapolation(self):
        for z in b.Z_LIST:
            d=b.threshold_ev(z,2)
            a=b.cross_section(z,2,1,np.array([0,d*.9,d,d*1.01]))
            self.assertTrue(np.all(a[:3]==0) and a[3]>0)
        for e in (-1,np.inf,b.E_LIMIT_EV+1):
            with self.assertRaises(ValueError):b.cross_section(1,2,1,e)
        with self.assertRaises(ValueError):b.cross_section(3,2,1,100.)
    def test_similarity_and_adaptive(self):
        z=26;e=12000.
        a=float(b.cross_section(z,2,1,e))
        self.assertLess(q.rel(a,float(b.cross_section(1,2,1,e/z**2))/z**4),1e-10)
        self.assertLess(q.rel(a,b.sigma_reference(z,2,1,e)),1e-9)
    def test_partial_not_complete(self):
        a=b.partial_mb_rate(26,2,1,1e9,upper_ev=15000.)
        c=b.partial_mb_rate(26,2,1,1e9)
        self.assertGreater(c,a);self.assertGreater(a,0.)
        self.assertLess(q.rel(c,b.rate_reference(26,2,1,1e9)),1e-7)
        with self.assertRaises(ValueError):b.partial_mb_rate(26,2,1,1e9,upper_ev=b.E_LIMIT_EV+1)
    def test_published_H_BE(self):
        self.assertLess(q.published()['max_relative'],.015)
    def test_ground_mapping_and_missing(self):
        lv=[N(level=1,configuration='1s',term='2S',j=.5,g=2),
            N(level=2,configuration='2p',term='2P',j=.5,g=2),
            N(level=3,configuration='2p',term='2P',j=1.5,g=4)]
        rows=[N(lower=1,upper=2),N(lower=1,upper=3)]
        a=q.map_terms(lv,rows)
        self.assertTrue(a[1]['complete']);self.assertFalse(a[0]['complete'])
        self.assertFalse(q.map_terms(lv,rows[:1])[1]['complete'])
        with self.assertRaises(ValueError):q.map_terms(lv,rows+[rows[0]])
    def test_unverified_domains_held(self):
        self.assertEqual(set(q.BOUNDS),{1,10,14,26})
        self.assertTrue(all(0<lo<hi for lo,hi in q.BOUNDS.values()))
    def test_live_capture_missing_fine_components_and_strict_hold(self):
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        with TemporaryDirectory() as folder:
            root=Path(folder);(root/'VERSION').write_text('11.0.2\n')
            ions=[]
            for z in b.Z_LIST:
                files=[]
                for ext in ('.elvlc','.scups'):
                    p=root/(str(z)+ext);p.write_text('manufactured')
                    files.append(dict(path=p.name,status='present',sha256=q.digest(p)))
                ions.append(dict(Z=z,family='hydrogenic',files=files,levels=1,collision_rows=0))
            rep={'live_atomic_inventory':{'version_sha256':q.digest(root/'VERSION'),'stages':ions}}
            lv=[N(level=1,configuration='1s',term='2S',j=.5,g=2)]
            def reader(p):
                if p.name=='26.scups':raise ValueError('manufactured invalid row')
                return []
            with patch.object(q,'_modern_levels',return_value=lv),patch.object(q,'_diagnostic_scups',side_effect=reader):
                a=q.live(root,rep)
                self.assertEqual(len(a),10)
                self.assertEqual(a[-1]['status'],'held_strict_reader_or_mapping')
                self.assertTrue(all(not r['complete'] for r in a[0]['terms']))
                (root/'1.scups').write_text('changed')
                with self.assertRaises(ValueError):q.live(root,rep)
