import unittest
from types import SimpleNamespace as N
from pathlib import Path
import sys
import numpy as np
from chianti_tools.rt import heliumlike_born as b, hydrogenic_born as h
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
import qualify_m12_8k1d5e3c2 as q

class TestHeliumLikeBorn(unittest.TestCase):
    def test_sequence(self):
        self.assertEqual(len(b.Z_LIST)*len(b.TERMS),126)
        self.assertNotIn(1,b.Z_LIST)
        with self.assertRaises(ValueError):b.charge(1)
    def test_variational_screening(self):
        for z in b.Z_LIST:
            a=b.charge(z);E=lambda v:v*v-2*z*v+5*v/8
            self.assertLess(E(a),E(a-.01));self.assertLess(E(a),E(a+.01))
    def test_spin_factor_and_orthogonality(self):
        # Explicit normalized two-electron spatial basis; antisymmetric target
        # has zero DIRECT matrix element, but exchange physics is not included.
        v=.35;coupling=np.array([v,v])
        self.assertAlmostEqual(np.dot(coupling,[1/np.sqrt(2)]*2)**2,2*v*v)
        self.assertAlmostEqual(np.dot(coupling,[1/np.sqrt(2),-1/np.sqrt(2)]),0.)
        E=500.
        self.assertAlmostEqual(float(b.cross_section(2,2,1,E,screening=0.)/h.cross_section(2,2,1,E)),2.)
    def test_explicit_threshold_and_limit(self):
        d=21.218
        self.assertTrue(np.all(b.cross_section(2,2,1,[0,d,d+1],threshold=d)[:2]==0))
        self.assertGreater(float(b.cross_section(2,2,1,d+1,threshold=d)),0)
        for e in (-1,np.nan,b.E_LIMIT_EV+1):
            with self.assertRaises(ValueError):b.cross_section(2,2,1,e)
    def test_adaptive(self):
        for z in (2,26):
            for n,l in ((2,0),(2,1),(5,4)):
                e=b.threshold_ev(z,n)*1.1
                self.assertLess(q.prior.rel(float(b.cross_section(z,n,l,e)),b.sigma_reference(z,n,l,e)),1e-7)
    def test_partial(self):
        v=b.partial_mb_rate(26,2,1,1e9)
        self.assertGreater(v,b.partial_mb_rate(26,2,1,1e9,upper=15000))
        self.assertLess(q.prior.rel(v,b.rate_reference(26,2,1,1e9)),1e-7)
    def test_dipole(self):
        self.assertAlmostEqual(b.dipole_f(2,2,b.threshold_ev(2,2)),2*8192/19683,places=12)
    def test_published(self):
        r=q.published();self.assertEqual(len(r['comparisons']),28);self.assertFalse(r['physical_gate'])
        self.assertTrue(all(v['oscillator_anchored_BEf_A2']>0 for v in r['comparisons']))
    def test_mapping_and_triplet_missing(self):
        lv=[N(level=1,configuration='1s2',term='1S',j=0,g=1),N(level=2,configuration='1s.2p',term='1P',j=1,g=3)]
        lv.extend(N(level=i+3,configuration='1s 2p',term='3P',j=i,g=2*i+1) for i in range(3))
        rows=[N(lower=1,upper=i) for i in range(2,6)]
        t=q.map_terms(lv,rows)
        self.assertTrue(t[2]['complete']);self.assertTrue(t[3]['complete'])
        self.assertFalse(q.map_terms(lv,rows[:-1])[3]['complete'])
        with self.assertRaises(ValueError):q.map_terms(lv,rows+[rows[0]])
    def test_bounds(self):
        for s,expected in [('collision strengths provided in the range   1.25e+05 to   1.25e+09 K',(1.25e5,1.25e9)),('comment: effective collision strengths were used in the temperature range 3.0 < Log T < 5.75',(1e3,10**5.75))]:
            self.assertEqual(q.bounds({'files':[{'path':'a.scups','references':[s]}]})[0],expected)
        self.assertIsNone(q.bounds({'files':[]})[0])
    def test_live_hold_and_identity(self):
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        with TemporaryDirectory() as folder:
            root=Path(folder);(root/'VERSION').write_text('11.0.2\n');ions=[]
            for z in b.Z_LIST:
                files=[]
                for ext in ('.elvlc','.scups'):
                    p=root/(str(z)+ext);p.write_text('manufactured')
                    files.append(dict(path=p.name,status='present',sha256=q.digest(p)))
                ions.append(dict(Z=z,family='helium_like',files=files,levels=1,collision_rows=0))
            rep={'live_atomic_inventory':{'version_sha256':q.digest(root/'VERSION'),'stages':ions}}
            lv=[N(level=1,configuration='1s2',term='1S',j=0,g=1)]
            def read(p):
                if p.name=='26.scups':raise ValueError('manufactured strict failure')
                return []
            with patch.object(q,'_modern_levels',return_value=lv),patch.object(q,'_diagnostic_scups',side_effect=read):
                out=q.live(root,rep);self.assertEqual(len(out),9)
                self.assertEqual(out[-1]['status'],'held_strict_reader_or_mapping')
                self.assertTrue(all(not t['complete'] for t in out[0]['terms']))
                (root/'2.scups').write_text('changed')
                with self.assertRaises(ValueError):q.live(root,rep)

    def test_live_actual_comparison_path(self):
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        with TemporaryDirectory() as folder:
            root=Path(folder);(root/'VERSION').write_text('11.0.2\n');ions=[]
            for z in b.Z_LIST:
                fs=[]
                for ext in ('.elvlc','.scups'):
                    p=root/(str(z)+ext);p.write_text('manufactured')
                    fs.append(dict(path=p.name,status='present',sha256=q.digest(p),references=['collision strengths provided in the range 1.0e+06 to 1.0e+08 K']))
                ions.append(dict(Z=z,family='helium_like',files=fs,levels=3,collision_rows=2))
            lv=[N(level=1,configuration='1s2',term='1S',j=0,g=1),N(level=2,configuration='1s.2p',term='1P',j=1,g=3),N(level=3,configuration='1s.2s',term='3S',j=1,g=3)]
            rows=[N(lower=1,upper=i,delta_e_ryd=2.) for i in (2,3)]
            rep={'live_atomic_inventory':{'version_sha256':q.digest(root/'VERSION'),'stages':ions}}
            with patch.object(q,'_modern_levels',return_value=lv),patch.object(q,'_diagnostic_scups',return_value=rows),patch.object(q.x,'effective_strength',return_value=1.):
                out=q.live(root,rep)
            self.assertTrue(all(p['PWB_partial_rate_cm3_s']>0 for r in out for p in r['terms'][2]['comparison_points']))
            self.assertTrue(all(p['PWB_partial_rate_cm3_s'] is None and p['SCUPS_ground_term_rate_cm3_s']>0 for r in out for p in r['terms'][1]['comparison_points']))
